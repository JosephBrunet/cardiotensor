#!/usr/bin/env python3
"""Compare conduction-system HA with the HA of nearby working myocardium."""
from __future__ import annotations

import argparse
import csv
import json
import os
from collections.abc import Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import TypeVar

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi
from scipy import signal

T = TypeVar("T")


def _status(message: str) -> None:
    """Print a stage update immediately, including when output is redirected."""
    print(f"[conduction-ha] {message}", flush=True)


def _progress(items: Iterable[T], *, total: int, description: str) -> Iterator[T]:
    """Use tqdm when available, otherwise iterate without an extra dependency."""
    try:
        from tqdm import tqdm
    except ImportError:
        _status(f"{description}: processing {total:,} items")
        yield from items
        return
    yield from tqdm(items, total=total, desc=description, unit="item")


def axial_difference_degrees(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Smallest difference between unoriented axes, in [0, 90] degrees."""
    return np.abs((a - b + 90.0) % 180.0 - 90.0)


def ellipsoid_kernel(
    radius_um: float,
    spacing_um: tuple[float, float, float],
    inner_radius_um: float = 0.0,
) -> np.ndarray:
    """Return a physical spherical-shell kernel in array (z, y, x) order."""
    if radius_um <= 0 or any(value <= 0 for value in spacing_um):
        raise ValueError("Radius and voxel spacing must be positive")
    widths = np.ceil(radius_um / np.asarray(spacing_um)).astype(int)
    zz, yy, xx = np.ogrid[
        -widths[0] : widths[0] + 1,
        -widths[1] : widths[1] + 1,
        -widths[2] : widths[2] + 1,
    ]
    distance2 = sum(
        (grid * spacing) ** 2
        for grid, spacing in zip((zz, yy, xx), spacing_um, strict=True)
    )
    if inner_radius_um < 0 or inner_radius_um >= radius_um:
        raise ValueError("Inner radius must be non-negative and smaller than radius")
    return (
        (distance2 <= radius_um**2) & (distance2 > inner_radius_um**2)
    ).astype(np.float32)


def compare_conduction_to_myocardium(
    ha_degrees: np.ndarray,
    conduction_mask: np.ndarray,
    myocardium_mask: np.ndarray,
    radius_um: float,
    spacing_um: tuple[float, float, float],
    min_neighbors: int = 10,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return local myocardial mean HA, delta HA, and neighbor-count volumes."""
    if not (ha_degrees.shape == conduction_mask.shape == myocardium_mask.shape):
        raise ValueError("HA and mask shapes must match")
    conduction = conduction_mask.astype(bool)
    working = myocardium_mask.astype(bool) & ~conduction & np.isfinite(ha_degrees)
    _status(f"Building a {radius_um:g} µm physical neighborhood kernel")
    kernel = ellipsoid_kernel(radius_um, spacing_um)
    _status(f"Kernel contains {int(kernel.sum()):,} voxels; preparing axial angles")
    theta2 = np.deg2rad(2.0 * ha_degrees)
    _status("Convolution 1/3: counting nearby myocardial voxels (this may take time)")
    counts = ndi.convolve(working.astype(np.float32), kernel, mode="constant")
    _status("Convolution 2/3: accumulating cosine components")
    cos_sum = ndi.convolve(np.where(working, np.cos(theta2), 0.0), kernel, mode="constant")
    _status("Convolution 3/3: accumulating sine components")
    sin_sum = ndi.convolve(np.where(working, np.sin(theta2), 0.0), kernel, mode="constant")
    _status("Calculating local axial means and angular differences")
    local = 0.5 * np.rad2deg(np.arctan2(sin_sum, cos_sum))
    valid = conduction & np.isfinite(ha_degrees) & (counts >= min_neighbors)
    mean_out = np.full(ha_degrees.shape, np.nan, dtype=np.float32)
    delta = np.full(ha_degrees.shape, np.nan, dtype=np.float32)
    mean_out[valid] = local[valid]
    delta[valid] = axial_difference_degrees(ha_degrees[valid], local[valid])
    return mean_out, delta, counts.astype(np.int32)


def _load(path: Path, label: str = "volume", workers: int | None = None) -> np.ndarray:
    """Load a TIFF/JP2 volume or a directory containing 2D slices."""
    def read_tiff(file: Path) -> np.ndarray:
        try:
            import tifffile
        except ImportError as error:
            raise ImportError(
                "TIFF input requires tifffile; install it with: pip install tifffile"
            ) from error
        return tifffile.imread(file)

    def read_jp2(file: Path) -> np.ndarray:
        try:
            import glymur
        except ImportError as error:
            raise ImportError(
                "JP2 input requires glymur; install it with: pip install glymur"
            ) from error
        return np.asarray(glymur.Jp2k(str(file))[:])

    def read_image(file: Path) -> np.ndarray:
        suffix = file.suffix.lower()
        if suffix in {".tif", ".tiff"}:
            return read_tiff(file)
        if suffix == ".jp2":
            return read_jp2(file)
        raise ValueError(f"Unsupported image type: {file}")

    if not path.exists():
        raise FileNotFoundError(path)
    if path.is_dir():
        files = sorted(
            file
            for file in path.iterdir()
            if file.suffix.lower() in {".tif", ".tiff", ".jp2"}
        )
        if not files:
            raise ValueError(f"No .tif/.tiff/.jp2 slices found in {path}")
        worker_count = workers if workers is not None else min(8, os.cpu_count() or 1)
        if worker_count < 1:
            raise ValueError("Number of loading workers must be at least 1")

        def read_slice(file: Path) -> np.ndarray:
            return read_image(file)

        _status(
            f"Loading {label} from {len(files):,} slices in {path} "
            f"using {worker_count} worker(s)"
        )
        if worker_count == 1:
            loaded = map(read_slice, files)
            slices = list(
                _progress(loaded, total=len(files), description=f"Loading {label}")
            )
        else:
            with ThreadPoolExecutor(max_workers=worker_count) as executor:
                loaded = executor.map(read_slice, files)
                slices = list(
                    _progress(loaded, total=len(files), description=f"Loading {label}")
                )
        if any(image.ndim != 2 for image in slices):
            raise ValueError(f"Directory inputs must contain one 2D image per file: {path}")
        data = np.stack(slices)
    elif path.suffix.lower() in {".tif", ".tiff", ".jp2"}:
        _status(f"Loading {label}: {path}")
        data = read_image(path)
        if data.ndim == 2:
            data = data[None, ...]
    else:
        raise ValueError(f"Unsupported input type: {path}")
    if data.ndim != 3:
        raise ValueError(f"Expected a 3D volume at {path}, got {data.shape}")
    data = np.asarray(data)
    _status(f"Loaded {label}: shape={data.shape}, dtype={data.dtype}")
    return data


def _ha_to_degrees(ha: np.ndarray, encoding: str) -> np.ndarray:
    encoded = encoding == "uint8" or (
        encoding == "auto" and np.issubdtype(ha.dtype, np.integer)
        and ha.min() >= 0 and ha.max() <= 255
    )
    return ha.astype(np.float32) * (180.0 / 255.0) - 90.0 if encoded else ha.astype(np.float32)


def _fa_to_unit_interval(fa: np.ndarray, encoding: str) -> np.ndarray:
    """Decode FA to floating point values in [0, 1]."""
    encoded = encoding == "uint8" or (
        encoding == "auto"
        and np.issubdtype(fa.dtype, np.integer)
        and fa.min() >= 0
        and fa.max() <= 255
    )
    values = fa.astype(np.float32) / 255.0 if encoded else fa.astype(np.float32)
    return values


def _apply_reliability_exclusions(
    ha: np.ndarray,
    fa: np.ndarray,
    min_fa: float,
    global_origin_zyx: tuple[int, int, int],
    target_shape: tuple[int, int, int],
    crop_border_voxels: int,
) -> np.ndarray:
    """Invalidate low-FA and physical crop-border HA voxels."""
    if ha.shape != fa.shape:
        raise ValueError(f"HA and FA block shapes must match: HA={ha.shape}, FA={fa.shape}")
    if not 0.0 <= min_fa <= 1.0:
        raise ValueError("Minimum FA must be in [0, 1]")
    if crop_border_voxels < 0:
        raise ValueError("Crop-border exclusion must be non-negative")

    excluded = ~np.isfinite(fa) | (fa < min_fa)
    if crop_border_voxels:
        coordinates = tuple(
            origin + np.arange(length)
            for origin, length in zip(global_origin_zyx, ha.shape, strict=True)
        )
        border_axes = tuple(
            (coordinate < crop_border_voxels)
            | (coordinate >= extent - crop_border_voxels)
            for coordinate, extent in zip(coordinates, target_shape, strict=True)
        )
        excluded |= (
            border_axes[0][:, None, None]
            | border_axes[1][None, :, None]
            | border_axes[2][None, None, :]
        )
    reliable = np.array(ha, dtype=np.float32, copy=True)
    reliable[excluded] = np.nan
    return reliable


def _reconcile_shapes(
    ha: np.ndarray, conduction: np.ndarray, myocardium: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Crop small trailing-edge discrepancies to the common volume extent."""
    shapes = (ha.shape, conduction.shape, myocardium.shape)
    if len(set(shapes)) == 1:
        return ha, conduction, myocardium
    common = tuple(min(shape[axis] for shape in shapes) for axis in range(3))
    differences = [
        tuple(shape[axis] - common[axis] for axis in range(3)) for shape in shapes
    ]
    if any(value > 1 for difference in differences for value in difference):
        raise ValueError(
            "Input shapes differ by more than one voxel on an axis and cannot be "
            f"aligned safely: HA={shapes[0]}, conduction={shapes[1]}, "
            f"myocardium={shapes[2]}"
        )
    _status(
        "Input shapes differ: "
        f"HA={shapes[0]}, conduction={shapes[1]}, myocardium={shapes[2]}"
    )
    _status(f"Cropping trailing edges to common shape {common}")
    region = tuple(slice(0, length) for length in common)
    return ha[region], conduction[region], myocardium[region]


def _isotropic_spacing(values: list[float]) -> float:
    """Accept one value or three equal values for backward compatibility."""
    if len(values) == 1:
        spacing = values[0]
    elif len(values) == 3 and np.allclose(values, values[0]):
        spacing = values[0]
        _status("Three equal spacing values supplied; treating spacing as isotropic")
    else:
        raise ValueError("--spacing-um requires one value, or three identical values")
    if spacing <= 0:
        raise ValueError("--spacing-um must be positive")
    return spacing


def _slice_files(path: Path) -> list[Path]:
    """Return sorted TIFF/JP2 slices from a directory."""
    if not path.is_dir():
        raise ValueError(f"Block processing requires a slice directory: {path}")
    files = sorted(
        file for file in path.iterdir()
        if file.suffix.lower() in {".tif", ".tiff", ".jp2"}
    )
    if not files:
        raise ValueError(f"No TIFF/JP2 slices found in {path}")
    return files


def _read_image(file: Path) -> np.ndarray:
    if file.suffix.lower() in {".tif", ".tiff"}:
        try:
            import tifffile
        except ImportError as error:
            raise ImportError("TIFF input requires: pip install tifffile") from error
        image = tifffile.imread(file)
    elif file.suffix.lower() == ".jp2":
        try:
            import glymur
        except ImportError as error:
            raise ImportError("JP2 input requires: pip install glymur") from error
        image = np.asarray(glymur.Jp2k(str(file))[:])
    else:
        raise ValueError(f"Unsupported image type: {file}")
    if image.ndim != 2:
        raise ValueError(f"Expected a 2D slice at {file}, got {image.shape}")
    return image


def _load_file_block(
    files: list[Path], start: int, stop: int, workers: int,
    crop_yx: tuple[slice, slice] | None = None,
) -> np.ndarray:
    def read(file: Path) -> np.ndarray:
        image = _read_image(file)
        return image if crop_yx is None else image[crop_yx]
    selected = files[start:stop]
    if workers == 1:
        images = list(map(read, selected))
    else:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            images = list(executor.map(read, selected))
    return np.stack(images)


def _infer_mask_factors(
    mask_shape: tuple[int, int, int],
    target_shape: tuple[int, int, int],
    label: str,
) -> tuple[int, int, int]:
    """Infer integer nearest-neighbor upsampling factors for a cropped mask."""
    factors = tuple(
        max(1, int(round(target / source)))
        for source, target in zip(mask_shape, target_shape, strict=True)
    )
    discrepancies = tuple(
        target - source * factor
        for source, target, factor in zip(
            mask_shape, target_shape, factors, strict=True
        )
    )
    tolerances = tuple(max(1, factor - 1) for factor in factors)
    if any(
        abs(difference) > tolerance
        for difference, tolerance in zip(discrepancies, tolerances, strict=True)
    ):
        raise ValueError(
            f"Cannot infer integer alignment for {label}: mask={mask_shape}, "
            f"target={target_shape}, inferred factors={factors}, "
            f"edge discrepancies={discrepancies}"
        )
    _status(
        f"{label}: shape={mask_shape}, nearest-neighbor factors={factors}, "
        f"trailing-edge adjustment={discrepancies}"
    )
    return factors


def _load_resampled_mask_block(
    files: list[Path],
    start: int,
    stop: int,
    workers: int,
    target_shape: tuple[int, int, int],
    factors: tuple[int, int, int],
    crop_yx: tuple[slice, slice] | None = None,
) -> np.ndarray:
    """Load a coarse binary mask block on the target grid without interpolation."""
    fz, fy, fx = factors
    target_depth, target_height, target_width = target_shape
    if not 0 <= start < stop <= target_depth:
        raise ValueError(f"Invalid target Z interval [{start}, {stop})")
    if crop_yx is None:
        target_y = slice(0, target_height)
        target_x = slice(0, target_width)
    else:
        target_y, target_x = crop_yx
    y0, y1 = target_y.start or 0, target_y.stop or target_height
    x0, x1 = target_x.start or 0, target_x.stop or target_width

    source_z0 = start // fz
    source_z1 = min(len(files), (stop + fz - 1) // fz)
    source_y0, source_y1 = y0 // fy, (y1 + fy - 1) // fy
    source_x0, source_x1 = x0 // fx, (x1 + fx - 1) // fx
    output = np.zeros((stop - start, y1 - y0, x1 - x0), dtype=bool)
    if source_z0 >= source_z1:
        return output

    coarse = (
        _load_file_block(
            files,
            source_z0,
            source_z1,
            workers,
            (slice(source_y0, source_y1), slice(source_x0, source_x1)),
        )
        > 0
    )
    expanded = np.repeat(coarse, fz, axis=0)
    expanded = np.repeat(expanded, fy, axis=1)
    expanded = np.repeat(expanded, fx, axis=2)
    local_z0 = start - source_z0 * fz
    local_y0 = y0 - source_y0 * fy
    local_x0 = x0 - source_x0 * fx
    selected = expanded[
        local_z0 : local_z0 + output.shape[0],
        local_y0 : local_y0 + output.shape[1],
        local_x0 : local_x0 + output.shape[2],
    ]
    output[: selected.shape[0], : selected.shape[1], : selected.shape[2]] = selected
    return output


def _block_comparison(
    ha: np.ndarray,
    conduction: np.ndarray,
    myocardium: np.ndarray,
    kernel: np.ndarray,
    core_z: slice,
    min_neighbors: int,
    surface_only: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]:
    """Return coordinates and HA comparisons for one haloed block crop."""
    working = myocardium & ~conduction & np.isfinite(ha)
    theta2 = np.deg2rad(2.0 * ha)
    _status("  overlap-add convolution 1/3: neighbor counts")
    counts = signal.oaconvolve(working.astype(np.float32), kernel, mode="same")
    _status("  overlap-add convolution 2/3: cosine components")
    cos_sum = signal.oaconvolve(
        np.where(working, np.cos(theta2), 0.0).astype(np.float32),
        kernel,
        mode="same",
    )
    _status("  overlap-add convolution 3/3: sine components")
    sin_sum = signal.oaconvolve(
        np.where(working, np.sin(theta2), 0.0).astype(np.float32),
        kernel,
        mode="same",
    )
    local = 0.5 * np.rad2deg(np.arctan2(sin_sum, cos_sum))
    core_counts = counts[core_z]
    selected_conduction = conduction[core_z]
    if surface_only:
        structure = ndi.generate_binary_structure(rank=3, connectivity=1)
        eroded = ndi.binary_erosion(
            conduction,
            structure=structure,
            border_value=0,
        )
        selected_conduction = conduction[core_z] & ~eroded[core_z]
    selected_count = int(selected_conduction.sum())
    valid = (
        selected_conduction
        & np.isfinite(ha[core_z])
        & (core_counts >= min_neighbors)
    )
    conduction_ha = ha[core_z][valid]
    myocardial_ha = local[core_z][valid]
    return (
        np.argwhere(valid),
        conduction_ha,
        myocardial_ha,
        axial_difference_degrees(conduction_ha, myocardial_ha),
        core_counts[valid],
        selected_count,
    )


def _save_projection_figure(
    data: np.ndarray,
    output_path: Path,
    title: str,
    xlabel: str,
    ylabel: str,
) -> None:
    """Save one spatial maximum-ΔHA projection with missing tissue masked."""
    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("black")
    masked = np.ma.masked_less(np.asarray(data), 0.0)
    fig, ax = plt.subplots(figsize=(10, 8))
    image = ax.imshow(
        masked,
        origin="lower",
        cmap=cmap,
        vmin=0.0,
        vmax=90.0,
        interpolation="nearest",
        aspect="equal",
    )
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    colorbar = fig.colorbar(image, ax=ax, shrink=0.85)
    colorbar.set_label(r"Maximum $\Delta$HA (degrees)")
    fig.tight_layout()
    fig.savefig(output_path, dpi=250)
    plt.close(fig)


def _summary(values: np.ndarray, total: int) -> dict[str, float | int]:
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    return {
        "conduction_voxels": total,
        "analyzed_voxels": int(values.size),
        "analyzed_percent": 100.0 * values.size / total,
        "median_delta_ha_deg": float(median),
        "q1_delta_ha_deg": float(q1),
        "q3_delta_ha_deg": float(q3),
        "percent_above_30_deg": float(100.0 * np.mean(values > 30.0)),
        "percent_above_45_deg": float(100.0 * np.mean(values > 45.0)),
    }


def script() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ha", type=Path, required=True, help="HA volume (TIFF/JP2 slice directory)"
    )
    parser.add_argument(
        "--fa",
        type=Path,
        default=None,
        help="FA slice directory (default: sibling FA directory next to HA)",
    )
    parser.add_argument("--conduction-mask", type=Path, required=True)
    parser.add_argument("--myocardium-mask", type=Path, required=True)
    parser.add_argument(
        "--spacing-um",
        type=float,
        nargs="+",
        required=True,
        help="isotropic voxel spacing in µm (one value; three equal values also accepted)",
    )
    parser.add_argument("--radius-um", type=float, default=100.0)
    parser.add_argument(
        "--surface-gap-voxels",
        type=int,
        default=0,
        help=(
            "exclude myocardial voxels within this many HA-grid voxels of each "
            "analyzed conduction voxel (default: 0)"
        ),
    )
    parser.add_argument("--min-neighbors", type=int, default=10)
    parser.add_argument(
        "--surface-only",
        action="store_true",
        help="analyze only 6-connected surface voxels of the conduction mask",
    )
    parser.add_argument(
        "--slices-per-block",
        type=int,
        default=16,
        help="number of non-overlapping core Z slices per block (default: 16)",
    )
    parser.add_argument(
        "--start-slice",
        type=int,
        default=0,
        help="first HA-grid Z slice to analyze, inclusive (default: 0)",
    )
    parser.add_argument(
        "--end-slice",
        type=int,
        default=None,
        help="last HA-grid Z boundary, exclusive (default: end of volume)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="parallel workers for slice directories (default: up to 8)",
    )
    parser.add_argument(
        "--ha-encoding", choices=("auto", "degrees", "uint8"), default="auto"
    )
    parser.add_argument(
        "--fa-encoding", choices=("auto", "unit", "uint8"), default="auto"
    )
    parser.add_argument(
        "--min-fa",
        type=float,
        default=0.3,
        help="exclude HA voxels with FA below this threshold (default: 0.3)",
    )
    parser.add_argument(
        "--crop-border-voxels",
        type=int,
        default=1,
        help="exclude this many voxels along every physical crop face (default: 1)",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("conduction_ha_analysis"))
    args = parser.parse_args()

    _status("Starting analysis")
    spacing_um = _isotropic_spacing(args.spacing_um)
    if args.slices_per_block < 1:
        raise ValueError("--slices-per-block must be at least 1")
    if args.surface_gap_voxels < 0:
        raise ValueError("--surface-gap-voxels must be non-negative")
    if args.workers < 1:
        raise ValueError("--workers must be at least 1")
    if not 0.0 <= args.min_fa <= 1.0:
        raise ValueError("--min-fa must be in [0, 1]")
    if args.crop_border_voxels < 0:
        raise ValueError("--crop-border-voxels must be non-negative")

    fa_path = args.fa if args.fa is not None else args.ha.parent / "FA"
    if args.fa is None:
        _status(f"Using automatically discovered FA directory: {fa_path}")
    ha_files = _slice_files(args.ha)
    fa_files = _slice_files(fa_path)
    if len(fa_files) != len(ha_files):
        raise ValueError(
            f"HA and FA slice counts must match: HA={len(ha_files)}, "
            f"FA={len(fa_files)}"
        )
    conduction_files = _slice_files(args.conduction_mask)
    myocardium_files = _slice_files(args.myocardium_mask)
    ha_slice_shape = _read_image(ha_files[0]).shape
    fa_slice_shape = _read_image(fa_files[0]).shape
    if fa_slice_shape != ha_slice_shape:
        raise ValueError(
            f"HA and FA slice dimensions must match: HA={ha_slice_shape}, "
            f"FA={fa_slice_shape}"
        )
    mask_slice_shapes = tuple(
        _read_image(files[0]).shape
        for files in (conduction_files, myocardium_files)
    )
    target_shape = (len(ha_files), *ha_slice_shape)
    conduction_shape = (len(conduction_files), *mask_slice_shapes[0])
    myocardium_shape = (len(myocardium_files), *mask_slice_shapes[1])
    conduction_factors = _infer_mask_factors(
        conduction_shape, target_shape, "Conduction mask"
    )
    myocardium_factors = _infer_mask_factors(
        myocardium_shape, target_shape, "Myocardium mask"
    )
    n_slices, height, width = target_shape
    start_slice = args.start_slice
    end_slice = n_slices if args.end_slice is None else args.end_slice
    if not 0 <= start_slice < end_slice <= n_slices:
        raise ValueError(
            "Slice range must satisfy 0 <= --start-slice < --end-slice <= "
            f"{n_slices}; received [{start_slice}, {end_slice})"
        )
    radius_voxels = int(np.ceil(args.radius_um / spacing_um))
    gap_um = args.surface_gap_voxels * spacing_um
    if gap_um >= args.radius_um:
        raise ValueError(
            "--surface-gap-voxels times --spacing-um must be smaller than "
            "--radius-um"
        )
    kernel = ellipsoid_kernel(args.radius_um, (spacing_um,) * 3, gap_um)
    block_starts = list(range(start_slice, end_slice, args.slices_per_block))
    _status(
        f"Processing HA-grid Z range [{start_slice}, {end_slice}) "
        f"({end_slice - start_slice:,} slices) as {len(block_starts):,} blocks; "
        f"core={args.slices_per_block} slices, halo={radius_voxels} slices"
    )
    _status(
        f"Spherical-shell kernel contains {int(kernel.sum()):,} voxels; "
        f"inner gap={args.surface_gap_voxels} voxels ({gap_um:g} µm)"
    )

    _status(f"Writing incremental results to {args.output_dir}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    block_dir = args.output_dir / "blocks"
    block_dir.mkdir(exist_ok=True)
    projection_dir = args.output_dir / "spatial_maps"
    projection_dir.mkdir(exist_ok=True)
    _status("Creating disk-backed XY, XZ, and YZ spatial maps")
    projection_xy = np.lib.format.open_memmap(
        projection_dir / "max_delta_ha_xy.npy",
        mode="w+",
        dtype=np.float32,
        shape=(height, width),
    )
    projection_xz = np.lib.format.open_memmap(
        projection_dir / "max_delta_ha_xz.npy",
        mode="w+",
        dtype=np.float32,
        shape=(n_slices, width),
    )
    projection_yz = np.lib.format.open_memmap(
        projection_dir / "max_delta_ha_yz.npy",
        mode="w+",
        dtype=np.float32,
        shape=(n_slices, height),
    )
    projection_xy[:] = -1.0
    projection_xz[:] = -1.0
    projection_yz[:] = -1.0
    all_deltas: list[np.ndarray] = []
    total_conduction = 0
    with (args.output_dir / "per_voxel.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["z", "y", "x", "conduction_ha_deg", "myocardium_ha_deg", "delta_ha_deg", "n_neighbors"])
        for block_number, start in enumerate(
            _progress(block_starts, total=len(block_starts), description="Blocks")
        ):
            stop = min(start + args.slices_per_block, end_slice)
            _status(f"Block {block_number + 1}/{len(block_starts)}: core Z [{start}, {stop})")
            core_conduction = _load_resampled_mask_block(
                conduction_files,
                start,
                stop,
                args.workers,
                target_shape,
                conduction_factors,
            )
            block_conduction_count = int(core_conduction.sum())
            if block_conduction_count == 0:
                _status("  no conduction voxels; skipping")
                continue

            occupied_yx = np.any(core_conduction, axis=0)
            ys, xs = np.where(occupied_yx)
            y0 = max(0, int(ys.min()) - radius_voxels)
            y1 = min(height, int(ys.max()) + radius_voxels + 1)
            x0 = max(0, int(xs.min()) - radius_voxels)
            x1 = min(width, int(xs.max()) + radius_voxels + 1)
            halo_start = max(0, start - radius_voxels)
            halo_stop = min(n_slices, stop + radius_voxels)
            crop_yx = (slice(y0, y1), slice(x0, x1))
            _status(
                f"  {block_conduction_count:,} conduction voxels; loading halo "
                f"Z [{halo_start}, {halo_stop}), Y [{y0}, {y1}), X [{x0}, {x1})"
            )

            ha = _ha_to_degrees(
                _load_file_block(ha_files, halo_start, halo_stop, args.workers, crop_yx),
                args.ha_encoding,
            )
            fa = _fa_to_unit_interval(
                _load_file_block(fa_files, halo_start, halo_stop, args.workers, crop_yx),
                args.fa_encoding,
            )
            ha = _apply_reliability_exclusions(
                ha,
                fa,
                args.min_fa,
                (halo_start, y0, x0),
                target_shape,
                args.crop_border_voxels,
            )
            conduction = _load_resampled_mask_block(
                conduction_files,
                halo_start,
                halo_stop,
                args.workers,
                target_shape,
                conduction_factors,
                crop_yx,
            )
            myocardium = _load_resampled_mask_block(
                myocardium_files,
                halo_start,
                halo_stop,
                args.workers,
                target_shape,
                myocardium_factors,
                crop_yx,
            )
            core_z = slice(start - halo_start, stop - halo_start)
            (
                positions,
                conduction_ha,
                myocardial_ha,
                delta,
                counts,
                selected_count,
            ) = _block_comparison(
                ha,
                conduction,
                myocardium,
                kernel,
                core_z,
                args.min_neighbors,
                args.surface_only,
            )
            total_conduction += selected_count
            if args.surface_only:
                _status(f"  selected {selected_count:,} surface voxels")
            if not delta.size:
                _status("  no conduction voxels had enough myocardial neighbors")
                continue

            global_positions = positions.copy()
            global_positions[:, 0] += start
            global_positions[:, 1] += y0
            global_positions[:, 2] += x0
            all_deltas.append(delta.astype(np.float32))
            np.maximum.at(
                projection_xy,
                (global_positions[:, 1], global_positions[:, 2]),
                delta,
            )
            np.maximum.at(
                projection_xz,
                (global_positions[:, 0], global_positions[:, 2]),
                delta,
            )
            np.maximum.at(
                projection_yz,
                (global_positions[:, 0], global_positions[:, 1]),
                delta,
            )
            np.savez_compressed(
                block_dir / f"block_{block_number:05d}.npz",
                coordinates_zyx=global_positions,
                conduction_ha_degrees=conduction_ha,
                local_myocardium_ha_degrees=myocardial_ha,
                delta_ha_degrees=delta,
                neighbor_count=np.rint(counts).astype(np.int32),
            )
            writer.writerows(
                (
                    int(position[0]), int(position[1]), int(position[2]),
                    float(c_ha), float(m_ha), float(d_ha), int(round(count)),
                )
                for position, c_ha, m_ha, d_ha, count in zip(
                    global_positions, conduction_ha, myocardial_ha, delta, counts,
                    strict=True,
                )
            )
            handle.flush()
            _status(f"  wrote {delta.size:,} comparisons")

    if total_conduction == 0:
        raise ValueError(
            f"The conduction mask is empty in selected Z range "
            f"[{start_slice}, {end_slice})"
        )
    if not all_deltas:
        raise ValueError("No conduction voxels had enough surrounding myocardial neighbors")
    values = np.concatenate(all_deltas)
    summary = _summary(values, total_conduction) | {
        "radius_um": args.radius_um,
        "surface_gap_voxels": args.surface_gap_voxels,
        "surface_gap_um": gap_um,
        "spacing_um": spacing_um,
        "min_neighbors": args.min_neighbors,
        "slices_per_block": args.slices_per_block,
        "start_slice": start_slice,
        "end_slice_exclusive": end_slice,
        "processed_blocks": len(block_starts),
        "selection": "surface_voxels" if args.surface_only else "all_voxels",
        "min_fa": args.min_fa,
        "crop_border_voxels": args.crop_border_voxels,
        "fa_path": str(fa_path),
    }
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    _status("Saving spatial ΔHA projection maps")
    projection_xy.flush()
    projection_xz.flush()
    projection_yz.flush()
    _save_projection_figure(
        projection_xy,
        projection_dir / "max_delta_ha_xy.png",
        "Conduction system: maximum ΔHA projected along Z",
        "X voxel",
        "Y voxel",
    )
    _save_projection_figure(
        projection_xz,
        projection_dir / "max_delta_ha_xz.png",
        "Conduction system: maximum ΔHA projected along Y",
        "X voxel",
        "Z voxel",
    )
    _save_projection_figure(
        projection_yz,
        projection_dir / "max_delta_ha_yz.png",
        "Conduction system: maximum ΔHA projected along X",
        "Y voxel",
        "Z voxel",
    )

    _status("Creating ΔHA histogram")
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(values, bins=np.arange(0, 92, 2), color="#3b82b6")
    ax.axvline(summary["median_delta_ha_deg"], color="black", linestyle="--", label="median")
    ax.set(xlabel=r"$\Delta$HA (degrees)", ylabel="Conduction voxels", xlim=(0, 90))
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(args.output_dir / "delta_ha_histogram.png", dpi=200)
    plt.close(fig)
    _status("Analysis complete")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    script()
