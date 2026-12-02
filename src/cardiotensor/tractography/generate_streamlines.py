import math
from pathlib import Path

import nibabel as nib
import numba
import numpy as np
from alive_progress import alive_bar
from dipy.io.stateful_tractogram import Origin, Space, StatefulTractogram
from dipy.io.streamline import save_trk
from numba import njit, prange

from cardiotensor.utils.am_utils import write_spatialgraph_am
from cardiotensor.utils.DataReader import DataReader
from cardiotensor.utils.downsampling import downsample_vector_volume, downsample_volume
from cardiotensor.utils.image_io import open_zarr_vector_field
from cardiotensor.utils.utils import get_available_cpu_count


def _fa_to_unit_interval(volume: np.ndarray) -> np.ndarray:
    """Return FA as float32 in [0, 1] from scientific or integer image data."""
    source = np.asarray(volume)
    fa = source.astype(np.float32, copy=False)

    if np.issubdtype(source.dtype, np.integer):
        fa = fa / float(np.iinfo(source.dtype).max)
    elif fa.size and np.nanmax(fa) > 1.0:
        # Legacy float arrays may contain the pipeline's 0..255 image encoding.
        fa = fa / 255.0

    return np.clip(fa, 0.0, 1.0)


def _select_seed_points(
    seed_mask: np.ndarray, num_seeds: int, random_seed: int
) -> np.ndarray:
    """Select reproducible seed coordinates without storing all 3D coordinates."""
    if num_seeds <= 0:
        raise ValueError("num_seeds must be > 0")
    valid_flat = np.flatnonzero(np.asarray(seed_mask).ravel())
    if valid_flat.size == 0:
        raise RuntimeError("No voxels above FA seed threshold")
    if valid_flat.size > num_seeds:
        rng = np.random.default_rng(random_seed)
        valid_flat = rng.choice(valid_flat, size=num_seeds, replace=False)
    return np.column_stack(np.unravel_index(valid_flat, seed_mask.shape))


@njit(cache=True)
def _trilinear_interpolate_vector_numba(
    vector_field: np.ndarray,
    zf: float,
    yf: float,
    xf: float,
    reference_x: float,
    reference_y: float,
    reference_z: float,
    use_reference: bool,
) -> np.ndarray:
    """Fast vector interpolation kernel. Coordinates are z/y/x; components are x/y/z."""
    _, Z, Y, X = vector_field.shape

    # Find the voxel cube that contains the fractional point. For each axis,
    # index 0 is the lower corner and index 1 is the upper corner.
    z0 = int(np.floor(zf))
    y0 = int(np.floor(yf))
    x0 = int(np.floor(xf))

    if z0 < 0:
        z0 = 0
    if y0 < 0:
        y0 = 0
    if x0 < 0:
        x0 = 0
    if z0 > Z - 1:
        z0 = Z - 1
    if y0 > Y - 1:
        y0 = Y - 1
    if x0 > X - 1:
        x0 = X - 1

    z1 = min(z0 + 1, Z - 1)
    y1 = min(y0 + 1, Y - 1)
    x1 = min(x0 + 1, X - 1)

    # Fractional distance from the lower corner to the upper corner.
    # Example: dx=0.25 means the point is 25% of the way from x0 to x1.
    dz = zf - z0
    dy = yf - y0
    dx = xf - x0

    out = np.zeros(3, dtype=np.float64)

    # Add one weighted corner vector to the output. When a reference vector is
    # available, opposite-sign eigenvectors are flipped before averaging because
    # v and -v describe the same structure-tensor orientation.
    for z, y, x, weight in (
        (z0, y0, x0, (1.0 - dz) * (1.0 - dy) * (1.0 - dx)),
        (z0, y0, x1, (1.0 - dz) * (1.0 - dy) * dx),
        (z0, y1, x0, (1.0 - dz) * dy * (1.0 - dx)),
        (z0, y1, x1, (1.0 - dz) * dy * dx),
        (z1, y0, x0, dz * (1.0 - dy) * (1.0 - dx)),
        (z1, y0, x1, dz * (1.0 - dy) * dx),
        (z1, y1, x0, dz * dy * (1.0 - dx)),
        (z1, y1, x1, dz * dy * dx),
    ):
        vx = vector_field[0, z, y, x]
        vy = vector_field[1, z, y, x]
        vz = vector_field[2, z, y, x]

        if use_reference and (
            vx * reference_x + vy * reference_y + vz * reference_z < 0.0
        ):
            vx = -vx
            vy = -vy
            vz = -vz

        out[0] += weight * vx
        out[1] += weight * vy
        out[2] += weight * vz

    # Weighted average of the eight corner vectors, returned as (x, y, z).
    return out


def trilinear_interpolate_vector(
    vector_field: np.ndarray,
    pt: tuple[float, float, float],
    reference_vector: np.ndarray | None = None,
) -> np.ndarray:
    """
    Given a fractional (z,y,x), returns the trilinearly‐interpolated 3‐vector
    from `vector_field` (shape = (3, Z, Y, X)). Clamps to nearest voxel if out‐of‐bounds.

    Spatial indexing is (z, y, x), but vector components are stored as
    (x, y, z): ``vector_field[0]`` is the x component, ``vector_field[1]`` is y,
    and ``vector_field[2]`` is z.

    If `reference_vector` is provided, the eight corner vectors are first
    flipped so they point into the same half-space as the reference. This treats
    structure-tensor eigenvectors as unoriented axes and avoids cancellation
    when neighboring voxels store equivalent vectors with opposite signs.
    """
    # Keep this public wrapper readable; the actual weighted average is compiled
    # in _trilinear_interpolate_vector_numba for speed.
    if reference_vector is None:
        return _trilinear_interpolate_vector_numba(
            vector_field, pt[0], pt[1], pt[2], 0.0, 0.0, 0.0, False
        )

    # reference_vector is expected in component order (x, y, z).
    return _trilinear_interpolate_vector_numba(
        vector_field,
        pt[0],
        pt[1],
        pt[2],
        reference_vector[0],
        reference_vector[1],
        reference_vector[2],
        True,
    )


@njit(cache=True)
def trilinear_interpolate_scalar(
    volume: np.ndarray, zf: float, yf: float, xf: float
) -> float:
    """
    Trilinearly interpolate a scalar volume at fractional point (z, y, x).
    Clamps to valid range.
    """
    Z, Y, X = volume.shape

    z0 = int(np.floor(zf))
    y0 = int(np.floor(yf))
    x0 = int(np.floor(xf))

    if z0 < 0:
        z0 = 0
    if y0 < 0:
        y0 = 0
    if x0 < 0:
        x0 = 0
    if z0 > Z - 1:
        z0 = Z - 1
    if y0 > Y - 1:
        y0 = Y - 1
    if x0 > X - 1:
        x0 = X - 1

    z1 = min(z0 + 1, Z - 1)
    y1 = min(y0 + 1, Y - 1)
    x1 = min(x0 + 1, X - 1)

    dz = zf - z0
    dy = yf - y0
    dx = xf - x0

    c000 = volume[z0, y0, x0]
    c001 = volume[z0, y0, x1]
    c010 = volume[z0, y1, x0]
    c011 = volume[z0, y1, x1]
    c100 = volume[z1, y0, x0]
    c101 = volume[z1, y0, x1]
    c110 = volume[z1, y1, x0]
    c111 = volume[z1, y1, x1]

    c00 = c000 * (1 - dx) + c001 * dx
    c01 = c010 * (1 - dx) + c011 * dx
    c10 = c100 * (1 - dx) + c101 * dx
    c11 = c110 * (1 - dx) + c111 * dx

    c0 = c00 * (1 - dy) + c01 * dy
    c1 = c10 * (1 - dy) + c11 * dy

    c = c0 * (1 - dz) + c1 * dz
    return float(c)


def save_trk_dipy_from_vox_zyx(
    streamlines_zyx: list[list[tuple[float, float, float]]],
    out_path: str | Path,
    vol_shape_zyx: tuple[int, int, int],
    voxel_sizes_zyx: tuple[float, float, float] = (1.0, 1.0, 1.0),
    data_values: list[np.ndarray] | None = None,
    data_name: str | None = None,
):
    """
    Save streamlines given in voxel indices (z,y,x) as TrackVis .trk using DIPY.
    Optionally attach one per-point scalar list under `data_name`.
    """
    Z, Y, X = vol_shape_zyx
    vz, vy, vx = voxel_sizes_zyx

    affine = np.array(
        [[vx, 0, 0, 0], [0, vy, 0, 0], [0, 0, vz, 0], [0, 0, 0, 1]], dtype=np.float32
    )

    # DIPY expects NIfTI with shape (X, Y, Z)
    ref_img = nib.Nifti1Image(np.zeros((X, Y, Z), dtype=np.uint8), affine)

    # reorder each streamline from (z,y,x) to (x,y,z)
    sl_xyz_vox = [
        np.stack(
            [np.asarray(sl)[:, 2], np.asarray(sl)[:, 1], np.asarray(sl)[:, 0]], axis=1
        ).astype(np.float32)
        for sl in streamlines_zyx
    ]

    # Tracked points are voxel centres (integer = centre), which is DIPY's
    # NIFTI origin. TRACKVIS would shift them by half a voxel.
    sft = StatefulTractogram(sl_xyz_vox, ref_img, Space.VOX, origin=Origin.NIFTI)

    if data_values is not None and data_name:
        if len(data_values) != len(sl_xyz_vox):
            raise ValueError("data_values length must equal number of streamlines")
        from nibabel.streamlines.array_sequence import ArraySequence

        sft.data_per_point = {
            data_name: ArraySequence(
                [np.asarray(v, dtype=np.float32).reshape(-1, 1) for v in data_values]
            )
        }

    save_trk(sft, str(out_path), bbox_valid_check=False)


# ---------- tracing ----------
# Memory for the per-batch streamline buffers. Seeds are traced in batches so
# this stays bounded however many seeds there are.
TRACE_BUFFER_BYTES = 2 * 1024**3


def default_max_steps(volume_shape: tuple[int, ...], step_length: float) -> int:
    """Step cap when none is given: 10 times the largest dimension.

    Real fibres stop much earlier (FA, angle, boundary and loop checks), but
    the compiled tracer needs a cap to size its buffers.
    """
    return int(math.ceil(10 * max(volume_shape) / step_length))


@njit(cache=True)
def _unit_direction(vector_field, point, reference, use_reference, direction, eps):
    """Interpolated unit direction at `point`, in (z, y, x) order.

    Returns an empty array when the vector is NaN (masked) or zero. With a
    reference direction, the axis is flipped to point the same way.
    """
    # Vectors are stored as (x, y, z); points and directions are (z, y, x).
    vec = _trilinear_interpolate_vector_numba(
        vector_field,
        point[0],
        point[1],
        point[2],
        reference[2],
        reference[1],
        reference[0],
        use_reference,
    )
    if np.isnan(vec[0]) or np.isnan(vec[1]) or np.isnan(vec[2]):
        return np.empty(0)
    norm = np.sqrt(vec[0] ** 2 + vec[1] ** 2 + vec[2] ** 2)
    if norm < eps:
        return np.empty(0)
    unit = np.array([vec[2], vec[1], vec[0]]) / norm
    if not use_reference:
        return unit * direction
    if np.dot(unit, reference) < 0:
        unit = -unit
    return unit


@njit(cache=True)
def _angle_deg(a, b):
    return np.degrees(np.arccos(min(max(np.dot(a, b), -1.0), 1.0)))


@njit(cache=True)
def _trace_one(
    start,
    direction,
    vector_field,
    fa_volume,
    use_fa,
    fa_threshold,
    step_length,
    angle_threshold,
    out,
):
    """Trace one direction from `start` with RK4; return the number of points.

    Points (z, y, x) are written to `out`, whose length caps the steps. The
    trace stops at low FA, a masked or zero vector, a turn sharper than
    angle_threshold, the volume boundary, or a loop back onto itself.
    """
    eps = 1e-10
    Z, Y, X = vector_field.shape[1:]
    max_points = out.shape[0]

    current = start.copy()
    out[0] = current
    n_points = 1
    previous = np.zeros(3)
    has_previous = False

    # Loop detection: positions rounded to half a step that were visited.
    loop_resolution = max(step_length * 0.5, eps)
    visited = set()
    visited.add(
        (
            int(np.rint(current[0] / loop_resolution)),
            int(np.rint(current[1] / loop_resolution)),
            int(np.rint(current[2] / loop_resolution)),
        )
    )

    step_count = 0
    while n_points < max_points:
        step_count += 1
        if use_fa and (
            trilinear_interpolate_scalar(fa_volume, current[0], current[1], current[2])
            < fa_threshold
        ):
            break

        k1 = _unit_direction(
            vector_field, current, previous, has_previous, direction, eps
        )
        if k1.size == 0:
            break
        if has_previous and _angle_deg(previous, k1) > angle_threshold:
            break
        k2 = _unit_direction(
            vector_field, current + 0.5 * step_length * k1, k1, True, direction, eps
        )
        if k2.size == 0:
            break
        k3 = _unit_direction(
            vector_field, current + 0.5 * step_length * k2, k2, True, direction, eps
        )
        if k3.size == 0:
            break
        k4 = _unit_direction(
            vector_field, current + step_length * k3, k3, True, direction, eps
        )
        if k4.size == 0:
            break
        if _angle_deg(k1, k4) > angle_threshold:
            break

        following = current + (step_length / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        zn, yn, xn = following
        if not (0 <= zn < Z and 0 <= yn < Y and 0 <= xn < X):
            break

        key = (
            int(np.rint(zn / loop_resolution)),
            int(np.rint(yn / loop_resolution)),
            int(np.rint(xn / loop_resolution)),
        )
        if step_count > 8 and key in visited:
            break
        visited.add(key)

        step = following - current
        step_norm = np.sqrt(np.dot(step, step))
        previous = step / step_norm if step_norm >= eps else k4
        has_previous = True
        out[n_points] = following
        n_points += 1
        current = following

    return n_points


@njit(cache=True, parallel=True)
def _trace_batch(
    seeds,
    vector_field,
    fa_volume,
    use_fa,
    fa_threshold,
    step_length,
    angle_threshold,
    bidirectional,
    forward,
    backward,
):
    """Trace every seed of a batch in parallel; return the point counts.

    Threads share the volumes (read only); seed i writes only to forward[i]
    and backward[i].
    """
    n_seeds = seeds.shape[0]
    n_forward = np.zeros(n_seeds, dtype=np.int64)
    n_backward = np.zeros(n_seeds, dtype=np.int64)
    for i in prange(n_seeds):
        n_forward[i] = _trace_one(
            seeds[i],
            1.0,
            vector_field,
            fa_volume,
            use_fa,
            fa_threshold,
            step_length,
            angle_threshold,
            forward[i],
        )
        if bidirectional:
            n_backward[i] = _trace_one(
                seeds[i],
                -1.0,
                vector_field,
                fa_volume,
                use_fa,
                fa_threshold,
                step_length,
                angle_threshold,
                backward[i],
            )
    return n_forward, n_backward


def _fa_argument(fa_volume: np.ndarray | None) -> tuple[np.ndarray, bool]:
    """Numba needs an array either way; use a dummy when there is no FA."""
    if fa_volume is None:
        return np.zeros((1, 1, 1), dtype=np.float32), False
    return fa_volume, True


def trace_streamline(
    start_pt: tuple[float, float, float],
    vector_field: np.ndarray,
    fa_volume: np.ndarray | None = None,
    fa_threshold: float = 0.1,
    step_length: float = 0.5,
    max_steps: int | None = None,
    angle_threshold: float = 60.0,
    direction: int = 1,
) -> np.ndarray:
    """Trace one direction from start_pt (z, y, x); return points as (N, 3)."""
    if max_steps is None:
        max_steps = default_max_steps(vector_field.shape[1:], step_length)
    fa, use_fa = _fa_argument(fa_volume)
    out = np.empty((max_steps + 1, 3))
    n_points = _trace_one(
        np.asarray(start_pt, dtype=np.float64),
        float(direction),
        vector_field,
        fa,
        use_fa,
        fa_threshold,
        step_length,
        angle_threshold,
        out,
    )
    return out[:n_points].copy()


def generate_streamlines_from_vector_field(
    vector_field: np.ndarray,
    seed_points: np.ndarray,
    fa_volume: np.ndarray | None = None,
    fa_threshold: float = 0.1,
    step_length: float = 0.5,
    max_steps: int | None = None,
    angle_threshold: float = 60.0,
    min_length_pts: int = 10,
    bidirectional: bool = True,
) -> list[np.ndarray]:
    """Trace a streamline from every seed, in parallel on all available CPUs.

    Returns streamlines as (N, 3) arrays of (z, y, x) voxel coordinates.
    The volumes are shared by the threads, never copied.
    """
    if min_length_pts < 2:
        print(
            f"Minimum streamline length raised from {min_length_pts} to 2 points "
            "because exported streamlines must contain an edge."
        )
        min_length_pts = 2
    if max_steps is None:
        max_steps = default_max_steps(vector_field.shape[1:], step_length)

    numba.set_num_threads(
        min(get_available_cpu_count(), numba.config.NUMBA_NUM_THREADS)
    )
    fa, use_fa = _fa_argument(fa_volume)
    seeds = np.asarray(seed_points, dtype=np.float64).reshape(-1, 3)

    # Each seed needs a forward and a backward buffer of max_steps + 1 points.
    bytes_per_seed = 2 * (max_steps + 1) * 3 * 8
    batch_size = max(1, TRACE_BUFFER_BYTES // bytes_per_seed)

    streamlines: list[np.ndarray] = []
    with alive_bar(len(seeds), title="Tracing Streamlines") as bar:
        for batch_start in range(0, len(seeds), batch_size):
            batch = seeds[batch_start : batch_start + batch_size]
            forward = np.empty((len(batch), max_steps + 1, 3))
            backward = np.empty((len(batch), max_steps + 1, 3))
            n_forward, n_backward = _trace_batch(
                batch,
                vector_field,
                fa,
                use_fa,
                fa_threshold,
                step_length,
                angle_threshold,
                bidirectional,
                forward,
                backward,
            )
            for i in range(len(batch)):
                points = forward[i, : n_forward[i]]
                if bidirectional:
                    # Backward half, reversed, without its copy of the seed.
                    before = backward[i, : n_backward[i]][::-1][:-1]
                    points = np.concatenate((before, points))
                if len(points) >= min_length_pts:
                    streamlines.append(points.copy())
            bar(len(batch))
    return streamlines


@njit(cache=True, parallel=True)
def _sample_points(volume, points):
    """Trilinear sample of `volume` at every (z, y, x) point, clamped inside."""
    Z, Y, X = volume.shape
    values = np.empty(points.shape[0], dtype=np.float32)
    for i in prange(points.shape[0]):
        z = min(max(points[i, 0], 0.0), Z - 1.0)
        y = min(max(points[i, 1], 0.0), Y - 1.0)
        x = min(max(points[i, 2], 0.0), X - 1.0)
        values[i] = trilinear_interpolate_scalar(volume, z, y, x)
    return values


def sample_along_streamlines(
    volume: np.ndarray, streamlines: list[np.ndarray]
) -> list[np.ndarray]:
    """Sample a scalar volume at every point of every streamline."""
    if not streamlines:
        return []
    values = _sample_points(volume, np.concatenate(streamlines))
    ends = np.cumsum([len(sl) for sl in streamlines])[:-1]
    return np.split(values, ends)


# ---------- TRK writer, generalized data name ----------


def save_trk_dipy_from_vox_zyx_multi(
    streamlines_zyx: list[list[tuple[float, float, float]]],
    out_path: str | Path,
    vol_shape_zyx: tuple[int, int, int],
    voxel_sizes_zyx: tuple[float, float, float] = (1.0, 1.0, 1.0),
    data_per_point: dict[str, list[np.ndarray]] | None = None,
) -> None:
    """
    Save streamlines in voxel indices (z,y,x) as TrackVis .trk using DIPY.
    Accepts multiple per-point scalar lists via `data_per_point` dict,
    with keys like "HA", "IA", "AZ", "EL". Each list must align with streamlines.
    """
    Z, Y, X = vol_shape_zyx
    vz, vy, vx = voxel_sizes_zyx

    # Voxel-index -> RAS mm affine (X,Y,Z order for NIfTI reference)
    affine = np.array(
        [
            [vx, 0, 0, 0],
            [0, vy, 0, 0],
            [0, 0, vz, 0],
            [0, 0, 0, 1],
        ],
        dtype=np.float32,
    )

    # NIfTI reference has data shape (X, Y, Z)
    ref_img = nib.Nifti1Image(np.zeros((X, Y, Z), dtype=np.uint8), affine)

    # Convert each streamline from (z,y,x) to (x,y,z)
    sl_xyz_vox = [
        np.stack(
            [np.asarray(sl)[:, 2], np.asarray(sl)[:, 1], np.asarray(sl)[:, 0]], axis=1
        ).astype(np.float32)
        for sl in streamlines_zyx
    ]

    # Tracked points are voxel centres (integer = centre), which is DIPY's
    # NIFTI origin. TRACKVIS would shift them by half a voxel.
    sft = StatefulTractogram(sl_xyz_vox, ref_img, Space.VOX, origin=Origin.NIFTI)

    if data_per_point:
        n = len(sl_xyz_vox)
        from nibabel.streamlines.array_sequence import ArraySequence

        sft.data_per_point = {}
        for name, lists in data_per_point.items():
            if len(lists) != n:
                raise ValueError(
                    f"data_per_point['{name}'] length {len(lists)} != number of streamlines {n}"
                )
            sft.data_per_point[name] = ArraySequence(
                [np.asarray(v, dtype=np.float32).reshape(-1, 1) for v in lists]
            )

    from dipy.io.streamline import save_trk

    save_trk(sft, str(out_path), bbox_valid_check=False)


# ---------- top-level generator, angle-agnostic ----------


def generate_streamlines_from_params(
    vector_field_dir: str | Path,
    output_dir: str | Path,
    fa_dir: str | Path,
    angle_dir: str | Path,  # single angle folder or parent of HA IA AZ EL
    mask_path: str | Path | None = None,
    start_xyz: tuple[int, int, int] = (0, 0, 0),
    end_xyz: tuple[int | None, int | None, int | None] = (None, None, None),
    bin_factor: int = 1,
    num_seeds: int = 20000,
    fa_seed_min: float = 0.4,
    fa_threshold: float = 0.1,
    step_length: float = 0.5,
    max_steps: int | None = 1000,
    angle_threshold: float = 60.0,
    min_length_pts: int = 10,
    bidirectional: bool = True,
    voxel_sizes_zyx: tuple[float, float, float] = (1.0, 1.0, 1.0),
    voxel_size_um: float | None = None,
    save_trk_file: bool = True,
    angle_mode: str = "ha_ia",
    random_seed: int = 0,
) -> None:
    """
    Generate streamlines from the eigenvector field, then export:
      - .trk with all discovered per-point angle fields
      - .am with all per-edge mean angle scalars

    Angle discovery follows ``angle_mode``:
      - "ha_ia" includes HA and IA only.
      - "az_el" includes AZ and EL only.
      If `angle_dir` is one of the selected angle folders, discover selected
      siblings next to it. If `angle_dir` is a parent, include selected
      subfolders below it.
      If none are found, treat `angle_dir` as a single custom angle and include it.

    voxel_size_um is the configured VOXEL_SIZE. When set, the binned vectors'
    OME-Zarr metadata is written in micrometers; otherwise in voxels.
    """
    vector_field_dir = Path(vector_field_dir)
    fa_dir = Path(fa_dir)
    angle_dir = Path(angle_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Discover only the angle folders requested by ANGLE_MODE.
    mode = angle_mode.lower().strip()
    if mode == "ha_ia":
        selected_angles = ("HA", "IA")
    elif mode == "az_el":
        selected_angles = ("AZ", "EL")
    else:
        raise ValueError("angle_mode must be 'ha_ia' or 'az_el'")

    angle_ranges = {
        "HA": (-90.0, 90.0),
        "IA": (-90.0, 90.0),
        "AZ": (-180.0, 180.0),
        "EL": (0.0, 90.0),
    }

    discovered: dict[str, Path] = {}

    if angle_dir.name.upper() in selected_angles:
        parent = angle_dir.parent
        for name in selected_angles:
            p = parent / name
            if p.exists():
                discovered[name] = p
    else:
        for name in selected_angles:
            p = angle_dir / name
            if p.exists():
                discovered[name] = p

    if not discovered:
        lbl = angle_dir.name.upper()
        discovered[lbl] = angle_dir
        print(
            f"Warning: no standard angle subfolders found, using single angle '{lbl}'"
        )

    print(f"Angles selected: {sorted(discovered.keys())}")

    # ROI and shape
    start_z, start_y, start_x = start_xyz
    end_z, end_y, end_x = end_xyz
    vec_probe = DataReader(vector_field_dir)
    full_shape = vec_probe.shape  # (3, Z, Y, X)
    end_z = full_shape[1] if end_z is None else end_z
    end_y = full_shape[2] if end_y is None else end_y
    end_x = full_shape[3] if end_x is None else end_x

    incomplete = []
    if getattr(vec_probe, "volume_info", {}).get("type") == "zarr":
        vector_store = open_zarr_vector_field(vector_field_dir.parent)
        completed = np.asarray(vector_store.completed[:], dtype=bool)
        completed_count = int(completed.sum())
        if completed_count != full_shape[1]:
            incomplete.append(
                f"vectors: {completed_count}/{full_shape[1]} completed slices"
            )

    scalar_paths = {"FA": fa_dir, **discovered}
    for name, path in scalar_paths.items():
        scalar_depth = DataReader(path).shape[0]
        if scalar_depth != full_shape[1]:
            incomplete.append(f"{name}: {scalar_depth}/{full_shape[1]} output slices")

    if incomplete:
        details = "\n  - ".join(incomplete)
        raise RuntimeError(
            "Orientation outputs are incomplete. Wait for all cardio-tensor/SLURM "
            f"jobs to finish before generating streamlines:\n  - {details}"
        )

    # Binning
    if bin_factor > 1:
        vec_load_dir = downsample_vector_volume(
            vector_field_dir,
            bin_factor,
            output_dir,
            mask_path=mask_path,
            voxel_size_um=voxel_size_um,
        )

        downsample_volume(fa_dir, bin_factor, output_dir, subfolder="FA", out_ext="tif")
        fa_load_dir = output_dir / f"bin{bin_factor}" / "FA"

        angle_load_dirs: dict[str, Path] = {}
        for name, p in discovered.items():
            downsample_volume(p, bin_factor, output_dir, subfolder=name, out_ext="tif")
            angle_load_dirs[name] = output_dir / f"bin{bin_factor}" / name

        start_z_b = start_z // bin_factor
        end_z_b = math.ceil(end_z / bin_factor)
        start_y_b = start_y // bin_factor
        end_y_b = math.ceil(end_y / bin_factor)
        start_x_b = start_x // bin_factor
        end_x_b = math.ceil(end_x / bin_factor)
    else:
        vec_load_dir = vector_field_dir
        fa_load_dir = fa_dir
        angle_load_dirs = {name: p for name, p in discovered.items()}
        start_z_b, end_z_b = start_z, end_z
        start_y_b, end_y_b = start_y, end_y
        start_x_b, end_x_b = start_x, end_x

    # Load vector field
    print("Loading vector field")
    vec_reader = DataReader(vec_load_dir)
    vector_field = vec_reader.load_region(
        start_index=start_z_b,
        end_index=end_z_b,
        start_y=start_y_b,
        end_y=end_y_b,
        start_x=start_x_b,
        end_x=end_x_b,
    )
    if vector_field.ndim == 4 and vector_field.shape[-1] == 3:
        print("Reordering vector field axes")
        vector_field = np.moveaxis(vector_field, -1, 0)

    # Mask
    mask = None
    if mask_path:
        print("Loading mask")
        mask_reader = DataReader(mask_path)
        mask = mask_reader.load_volume(
            start_index=start_z_b,
            end_index=end_z_b,
            unbinned_shape=vec_reader.shape[1:],
        )
        mask = mask[:, start_y_b:end_y_b, start_x_b:end_x_b]
        mask = (mask > 0).astype(np.uint8)
        vector_field[:, mask == 0] = np.nan

    # FA
    print("Loading FA")
    fa_volume = DataReader(fa_load_dir).load_volume(
        start_index=start_z_b, end_index=end_z_b
    )
    fa_volume = fa_volume[:, start_y_b:end_y_b, start_x_b:end_x_b]
    fa_volume = _fa_to_unit_interval(fa_volume)

    # Seeds
    print("Selecting seeds")
    seed_mask = fa_volume > fa_seed_min
    if mask is not None:
        seed_mask &= mask > 0
    chosen = _select_seed_points(seed_mask, num_seeds, random_seed)

    # Streamlines
    streamlines = generate_streamlines_from_vector_field(
        vector_field=vector_field,
        seed_points=chosen,
        fa_volume=fa_volume,
        fa_threshold=fa_threshold,
        step_length=step_length,
        max_steps=max_steps,
        angle_threshold=angle_threshold,
        min_length_pts=min_length_pts,
        bidirectional=bidirectional,
    )

    # Sample all discovered angles per point
    print("Sampling angles along streamlines")

    def load_crop(vol_dir: Path) -> np.ndarray:
        v = DataReader(vol_dir).load_volume(start_index=start_z_b, end_index=end_z_b)
        return v[:, start_y_b:end_y_b, start_x_b:end_x_b]

    def decode_angle_volume(name: str, volume: np.ndarray) -> np.ndarray:
        """
        Convert saved 8-bit angle images back to physical degrees.

        The orientation pipeline writes angle images as 0..255 for visualization.
        Streamline scalar fields should store degrees, not raw image intensity.
        """
        name = name.upper()
        if name not in angle_ranges:
            return volume.astype(np.float32, copy=False)

        angle_min, angle_max = angle_ranges[name]
        volume = volume.astype(np.float32, copy=False)

        if np.nanmin(volume) >= angle_min and np.nanmax(volume) <= angle_max:
            return volume

        return angle_min + (volume / 255.0) * (angle_max - angle_min)

    cropped_angles = {
        name: decode_angle_volume(name, load_crop(path))
        for name, path in angle_load_dirs.items()
    }

    per_point_angles = {
        name: sample_along_streamlines(vol, streamlines)
        for name, vol in cropped_angles.items()
    }

    # Unbin coordinates if needed
    if bin_factor > 1:
        streamlines = [sl * bin_factor for sl in streamlines]

    # TRK with all per-point fields
    if save_trk_file:
        Zc = end_z_b - start_z_b
        Yc = end_y_b - start_y_b
        Xc = end_x_b - start_x_b
        out_trk = output_dir / "streamlines.trk"
        save_trk_dipy_from_vox_zyx_multi(
            streamlines_zyx=streamlines,
            out_path=out_trk,
            vol_shape_zyx=(Zc, Yc, Xc),
            voxel_sizes_zyx=voxel_sizes_zyx,
            data_per_point=per_point_angles,
        )
        print(f"Saved TRK with fields {sorted(per_point_angles.keys())} to {out_trk}")

    # Amira SpatialGraph with per-edge means for every angle
    streamlines_xyz = [
        np.stack([sl[:, 2], sl[:, 1], sl[:, 0]], axis=1)
        for sl in map(np.asarray, streamlines)
    ]
    edge_scalar_dict = {
        name: np.array([float(np.nanmean(vals)) for vals in lists], dtype=float)
        for name, lists in per_point_angles.items()
    }
    write_spatialgraph_am(
        out_path=output_dir / "streamlines_spatialgraph.am",
        streamlines_xyz=streamlines_xyz,
        point_thickness=None,
        edge_scalar=edge_scalar_dict,  # multiple EDGE fields
        edge_scalar_name=None,
    )
    print(
        f"Wrote Amira SpatialGraph with fields {sorted(edge_scalar_dict.keys())} to {output_dir / 'streamlines_spatialgraph.am'}"
    )
