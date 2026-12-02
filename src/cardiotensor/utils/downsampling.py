import math
import multiprocessing
from multiprocessing.pool import ThreadPool
from pathlib import Path

import numpy as np
import zarr
from alive_progress import alive_bar
from skimage.measure import block_reduce

from cardiotensor.utils.DataReader import DataReader
from cardiotensor.utils.image_io import (
    ZarrVectorFieldStore,
    initialize_zarr_vector_store,
    read_image_file,
    vector_field_path,
    write_image,
    write_ome_multiscales,
)
from cardiotensor.utils.utils import convert_to_8bit, get_available_cpu_count


def _binned_orientation_tensors(vectors: np.ndarray, bin_factor: int) -> np.ndarray:
    """Sum v @ v.T over each (Z, bin, bin) block of a (3, Z, Y, X) array.

    Returns an array of shape (out_y, out_x, 3, 3). The sums are additive, so
    tensors from consecutive Z slices can simply be added together.
    """
    vectors = np.asarray(vectors, dtype=np.float32)
    # Copying a full slice is costly, so only replace NaNs when there are some.
    if np.isnan(vectors).any():
        vectors = np.nan_to_num(vectors)

    _, depth, height, width = vectors.shape
    out_h = math.ceil(height / bin_factor)
    out_w = math.ceil(width / bin_factor)
    pad_h = out_h * bin_factor - height
    pad_w = out_w * bin_factor - width
    if pad_h or pad_w:
        vectors = np.pad(vectors, ((0, 0), (0, 0), (0, pad_h), (0, pad_w)))

    # Axes: component, z, block row, row in block, block column, column in block.
    blocks = vectors.reshape(3, depth, out_h, bin_factor, out_w, bin_factor)
    tensors = np.empty((out_h, out_w, 3, 3), dtype=np.float32)
    for i in range(3):
        for j in range(i, 3):
            # Multiply and sum in one pass, without a temporary product array.
            block_sum = np.einsum("zaibj,zaibj->ab", blocks[i], blocks[j])
            tensors[..., i, j] = tensors[..., j, i] = block_sum
    return tensors


def _principal_axes(tensors: np.ndarray) -> np.ndarray:
    """Principal eigenvector of each tensor, as a (3, out_y, out_x) array.

    Using the tensor makes the result invariant to the sign of input vectors,
    so equivalent v / -v axes do not cancel out.
    """
    eigenvalues, eigenvectors = np.linalg.eigh(tensors)
    axes = eigenvectors[..., -1].astype(np.float32)

    # Choose a deterministic polarity for storage: z > 0, then y > 0, then x > 0.
    eps = np.finfo(np.float32).eps
    z_zero = np.abs(axes[..., 2]) <= eps
    y_zero = np.abs(axes[..., 1]) <= eps
    flip = axes[..., 2] < -eps
    flip |= z_zero & (axes[..., 1] < -eps)
    flip |= z_zero & y_zero & (axes[..., 0] < 0)
    axes[flip] *= -1

    # Empty blocks have a zero tensor and no orientation.
    axes[eigenvalues[..., -1] <= eps] = 0
    return np.moveaxis(axes, -1, 0)


def _downsample_vector_axes(vector_block: np.ndarray, bin_factor: int) -> np.ndarray:
    """Downsample unoriented vectors (3, Z, Y, X) to one axis per XY block."""
    if vector_block.ndim != 4 or vector_block.shape[0] != 3:
        raise ValueError("vector_block must have shape (3, Z, Y, X)")
    if bin_factor <= 0:
        raise ValueError("bin_factor must be > 0")
    return _principal_axes(_binned_orientation_tensors(vector_block, bin_factor))


def _process_vector_range(
    vector_reader: DataReader,
    start_index: int,
    end_index: int,
    bin_factor: int,
    output_store: ZarrVectorFieldStore,
    output_index: int,
    mask_reader: DataReader | None = None,
    mask_y_indices: np.ndarray | None = None,
    mask_x_indices: np.ndarray | None = None,
) -> None:
    """Bin one Z range of vectors and write it as one slice of output_store."""
    output_shape = (3, *output_store.vectors.shape[2:])

    mask = None
    if mask_reader is not None:
        vector_depth = vector_reader.shape[1]
        mask_depth = mask_reader.shape[0]
        mask_z_indices = (
            np.arange(start_index, end_index, dtype=np.int64)
            * mask_depth
            // vector_depth
        )
        mask_start = int(mask_z_indices[0])
        mask = mask_reader.load_volume(
            mask_start,
            int(mask_z_indices[-1]) + 1,
            show_progress=False,
        )
        mask = np.take(mask, mask_y_indices, axis=1)
        mask = np.take(mask, mask_x_indices, axis=2)
        mask = mask[mask_z_indices - mask_start]
        expected_shape = (
            end_index - start_index,
            vector_reader.shape[2],
            vector_reader.shape[3],
        )
        if mask.shape != expected_shape:
            raise ValueError(
                f"Mask block shape {mask.shape} does not match vector block "
                f"shape {expected_shape}"
            )
        if not np.any(mask):
            output_store.write_slice(
                np.zeros(output_shape, dtype=np.float32), output_index
            )
            return

    # Read one slice at a time and add up its tensors. A whole Z block of a
    # large volume can need tens of GB, and several blocks run in parallel.
    tensors = 0
    for offset, z in enumerate(range(start_index, end_index)):
        if mask is not None and not np.any(mask[offset]):
            continue
        vector_slice = vector_reader.load_volume(z, z + 1, show_progress=False)
        if mask is not None:
            vector_slice[:, mask[offset : offset + 1] <= 0] = 0
        tensors = tensors + _binned_orientation_tensors(vector_slice, bin_factor)
    output_store.write_slice(_principal_axes(tensors), output_index)


def _open_mask(mask_path: Path | None, vector_shape: tuple[int, ...]):
    """Open a mask and map each vector row / column to its mask index."""
    if mask_path is None:
        return None, None, None
    mask_reader = DataReader(mask_path)
    if len(mask_reader.shape) != 3:
        raise ValueError(f"Expected a 3D mask, got shape {mask_reader.shape}")
    _, vector_height, vector_width = vector_shape[1:]
    _, mask_height, mask_width = mask_reader.shape
    mask_y_indices = (
        np.arange(vector_height, dtype=np.int64) * mask_height // vector_height
    )
    mask_x_indices = (
        np.arange(vector_width, dtype=np.int64) * mask_width // vector_width
    )
    return mask_reader, mask_y_indices, mask_x_indices


# Readers and output store of one binning worker process.
_binning_worker: dict = {}


def _init_binning_worker(
    vector_path: Path, mask_path: Path | None, store_path: Path, bin_factor: int
) -> None:
    """Open the inputs and the output store once per worker process."""
    reader = DataReader(vector_path)
    group = zarr.open_group(store=str(store_path), mode="r+")
    mask_reader, mask_y_indices, mask_x_indices = _open_mask(mask_path, reader.shape)
    _binning_worker.update(
        reader=reader,
        store=ZarrVectorFieldStore(store_path, group["vectors"], group["completed"]),
        mask_reader=mask_reader,
        mask_y_indices=mask_y_indices,
        mask_x_indices=mask_x_indices,
        bin_factor=bin_factor,
    )


def _bin_one_slice(index: int) -> None:
    """Bin the Z block that becomes output slice `index`."""
    worker = _binning_worker
    bin_factor = worker["bin_factor"]
    start = index * bin_factor
    end = min(start + bin_factor, worker["reader"].shape[1])
    _process_vector_range(
        worker["reader"],
        start,
        end,
        bin_factor,
        worker["store"],
        index,
        worker["mask_reader"],
        worker["mask_y_indices"],
        worker["mask_x_indices"],
    )


def downsample_vector_volume(
    input_npy: Path,
    bin_factor: int,
    output_dir: Path,
    mask_path: str | Path | None = None,
    voxel_size_um: float | None = None,
) -> Path:
    """
    Bin a vector field and store it as a Zarr vector store.

    A Zarr input gets its binned copy inside the same store, at
    eigen_vec.ome.zarr/bin{N}. A folder of .npy slices gets
    output_dir/bin{N}/eigen_vec.ome.zarr.

    The store records which slices are done, so an interrupted run resumes
    where it stopped. Changing the mask recomputes every slice.

    Args:
        input_npy (Path): Vector field (eigen_vec.ome.zarr or .npy slice folder).
        bin_factor (int): Binning factor for downsampling.
        output_dir (Path): Path to the output directory.
        mask_path: Optional mask applied before vector downsampling.
        voxel_size_um: Input voxel size, for OME-Zarr scales in micrometers.

    Returns:
        Path to the binned Zarr vector store.
    """
    input_npy = Path(input_npy)
    mask_path = None if mask_path is None else Path(mask_path)
    reader = DataReader(input_npy)
    if len(reader.shape) != 4 or reader.shape[0] != 3:
        raise ValueError(
            f"Expected vector field shape (3, Z, Y, X), got {reader.shape}"
        )
    mask_reader, _, _ = _open_mask(mask_path, reader.shape)
    if mask_reader is not None:
        print(
            f"Applying mask shape {mask_reader.shape} to vector field "
            f"shape {reader.shape[1:]} before binning"
        )

    # Keep the binned copy inside the source Zarr store (eigen_vec.ome.zarr/bin8).
    # A folder of .npy slices has no store, so its copy goes to output_dir.
    binned_shape = tuple(math.ceil(size / bin_factor) for size in reader.shape[1:])
    if reader.volume_info["type"] == "zarr":
        binned_path = input_npy / f"bin{bin_factor}"
    else:
        binned_path = vector_field_path(output_dir / f"bin{bin_factor}", "zarr")
    store = initialize_zarr_vector_store(binned_path, binned_shape)

    # Do not reuse slices produced with a different mask.
    mask_source = "none" if mask_path is None else str(mask_path.resolve())
    attrs = zarr.open_group(store=str(store.path), mode="a").attrs
    if attrs.get("mask_source") != mask_source:
        store.completed[:] = False
        attrs["mask_source"] = mask_source

    completed = np.asarray(store.completed[:], dtype=bool)
    todo = [index for index in range(binned_shape[0]) if not completed[index]]
    if not todo:
        print(f"✅ Binned vectors already exist in {store.path}. Skipping.")
        if reader.volume_info["type"] == "zarr":
            write_ome_multiscales(input_npy, voxel_size_um)
        return store.path

    already_done = binned_shape[0] - len(todo)
    if already_done:
        print(
            f"Resuming: {already_done}/{binned_shape[0]} binned slices already "
            f"done in {store.path}"
        )

    # Use processes, not threads: zarr runs all reads of one process through a
    # single event-loop thread, which caps a thread pool at a few cores.
    # "spawn" avoids forking a process whose zarr thread is already running.
    workers = min(get_available_cpu_count(), 32, len(todo))
    context = multiprocessing.get_context("spawn")
    init_args = (input_npy, mask_path, store.path, bin_factor)
    with context.Pool(workers, _init_binning_worker, init_args) as pool:
        with alive_bar(binned_shape[0], title="Downsampling vector volumes") as bar:
            # Count finished slices as skipped so the speed and ETA stay right.
            if already_done:
                bar(already_done, skipped=True)
            for _ in pool.imap_unordered(_bin_one_slice, todo):
                bar()

    # List the finished level in the source store's OME-Zarr metadata.
    if reader.volume_info["type"] == "zarr":
        write_ome_multiscales(input_npy, voxel_size_um)
    return store.path


def process_image_block(
    file_list, block_idx, bin_factor, h, w, out_file, min_value, max_value
):
    """
    Process a Z-block of images by averaging along the Z axis,
    downsampling in XY, converting to 8-bit, and writing to disk.

    Args:
        file_list (list): List of file paths (entire volume stack).
        bin_factor (int): Binning factor for XY downsampling.
        h (int): Input image height.
        w (int): Input image width.
        out_file (Path): Output file path for the downsampled image.
        min_value (float): Minimum intensity for 8-bit scaling.
        max_value (float): Maximum intensity for 8-bit scaling.
    """
    block = file_list[block_idx * bin_factor : (block_idx + 1) * bin_factor]
    array = np.full((len(block), h, w), np.nan, dtype=np.float32)

    for i, p in enumerate(block):
        img = read_image_file(p)
        if img is None or img.size == 0:
            print(f"⚠️ Warning: Failed to read image {p}, filling with NaNs")
            continue
        array[i] = img

    # Compute mean ignoring NaNs
    mean_z = np.nanmean(array, axis=0)

    # Optional: if all slices were NaN, handle gracefully
    if np.isnan(mean_z).all():
        raise ValueError("❌ All slices in this block are empty or unreadable")

    downsampled = block_reduce(
        mean_z, block_size=(bin_factor, bin_factor), func=np.mean
    )
    downsampled_8bit = convert_to_8bit(
        downsampled, min_value=min_value, max_value=max_value
    )
    write_image(out_file, downsampled_8bit)
    return True


def downsample_volume(
    input_path: Path,
    bin_factor: int,
    output_dir: Path,
    subfolder: str = "HA",
    out_ext: str = "tif",
    min_value: float = 0,
    max_value: float = 255,
) -> None:
    """
    Downsamples a 3D image volume along the Z and XY axes and saves as 8-bit images.

    This function reads a volumetric image dataset (e.g. TIFF stack) using DataReader,
    performs block averaging along the Z-axis and spatial downsampling in XY, then saves
    each resulting slice in a specified output directory as 8-bit images.

    Args:
        input_path (Path): Path to the directory containing the image stack.
        bin_factor (int): Factor to downsample in XY and the number of Z-slices to average per output slice.
        output_dir (Path): Path to the output root directory.
        subfolder (str): Subdirectory name under `binX/` to place results (default: "HA").
        out_ext (str): Output image format extension (e.g., 'tif', 'png').
        min_value (float): Minimum value for intensity normalization to 8-bit.
        max_value (float): Maximum value for intensity normalization to 8-bit.

    Returns:
        None
    """

    reader = DataReader(input_path)
    Z, H, W = reader.shape
    file_list = reader.volume_info["file_list"]

    num_blocks = math.ceil(Z / bin_factor)
    bin_dir = output_dir / f"bin{bin_factor}"
    out_dir = bin_dir / subfolder
    out_dir.mkdir(parents=True, exist_ok=True)

    cache_key = f"scalar-v2:{Path(input_path).resolve()}:{reader.shape}:bin{bin_factor}"
    cache_marker = out_dir / ".source_complete"
    cache_matches = (
        cache_marker.exists() and cache_marker.read_text().strip() == cache_key
    )
    expected_files = [
        out_dir / f"{subfolder}_{i:06d}.{out_ext}" for i in range(num_blocks)
    ]
    if cache_matches and all(f.exists() for f in expected_files):
        print(f"✅ Downsampled images for '{subfolder}' already exist. Skipping.")
        return

    sample = reader._custom_image_reader(file_list[0])
    if sample.ndim == 3 and sample.shape[2] == 1:
        sample = sample[:, :, 0]
    if sample.ndim != 2:
        raise ValueError(
            f"Expected 2D image slices for downsampling, got {sample.shape}"
        )
    H, W = sample.shape

    tasks = []
    for block_idx in range(num_blocks):
        out_file = out_dir / f"{subfolder}_{block_idx:06d}.{out_ext}"
        if not cache_matches or not out_file.exists():
            tasks.append(
                (file_list, block_idx, bin_factor, H, W, out_file, min_value, max_value)
            )

    if not tasks:
        print(f"✔️ All downsampled blocks already exist for '{subfolder}'. Skipping.")
        return

    cpu_count = min(get_available_cpu_count(), 32)

    with ThreadPool(processes=cpu_count) as pool:
        with alive_bar(len(tasks), title=f"Downsampling '{subfolder}' volume") as bar:
            results = [
                pool.apply_async(
                    process_image_block, args=task, callback=lambda _: bar()
                )
                for task in tasks
            ]
            for r in results:
                r.get()
    cache_marker.write_text(cache_key + "\n")
