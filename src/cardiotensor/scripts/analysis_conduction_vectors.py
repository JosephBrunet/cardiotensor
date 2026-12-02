#!/usr/bin/env python3
"""Compare conduction vectors with the local 3D myocardial orientation axis."""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi
from scipy import signal

from cardiotensor.scripts.analysis_conduction_ha import (
    _fa_to_unit_interval,
    _infer_mask_factors,
    _load_file_block,
    _load_resampled_mask_block,
    _progress,
    _slice_files,
    _status,
    ellipsoid_kernel,
)


class VectorReader:
    """Read block crops from CardioTensor Zarr or per-slice NPY vectors."""

    def __init__(self, path: Path):
        candidate = path
        for name in ("eigen_vec.ome.zarr", "eigen_vec.zarr"):
            if (path / name).exists():
                candidate = path / name
                break
        self.path = candidate
        self.files: list[Path] | None = None
        self.array = None
        if candidate.suffix == ".zarr" or (candidate / "zarr.json").exists():
            import zarr

            group = zarr.open_group(store=str(candidate), mode="r")
            if "vectors" not in group:
                raise ValueError(f"No 'vectors' array in {candidate}")
            self.array = group["vectors"]
            if len(self.array.shape) != 4 or self.array.shape[0] != 3:
                raise ValueError(f"Expected vector shape (3,Z,Y,X), got {self.array.shape}")
            self.shape = tuple(int(v) for v in self.array.shape[1:])
        elif candidate.is_dir():
            self.files = sorted(candidate.glob("*.npy"))
            if not self.files:
                raise ValueError(f"No .npy vector slices found in {candidate}")
            sample = np.load(self.files[0], mmap_mode="r")
            if sample.ndim != 3 or sample.shape[0] != 3:
                raise ValueError(f"Expected NPY slice shape (3,Y,X), got {sample.shape}")
            self.shape = (len(self.files), int(sample.shape[1]), int(sample.shape[2]))
        else:
            raise FileNotFoundError(candidate)

    def load(self, start: int, stop: int, crop_yx: tuple[slice, slice]) -> np.ndarray:
        ys, xs = crop_yx
        if self.array is not None:
            return np.asarray(self.array[:, start:stop, ys, xs], dtype=np.float32)
        slices = [np.asarray(np.load(p, mmap_mode="r")[:, ys, xs]) for p in self.files[start:stop]]
        return np.stack(slices, axis=1).astype(np.float32, copy=False)


def unsigned_vector_angle_degrees(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return the axial 3D angle between normalized vectors in [0, 90]."""
    if a.ndim != 2 or b.ndim != 2 or a.shape != b.shape or a.shape[1] != 3:
        raise ValueError(f"Expected matching (N,3) vectors, got {a.shape} and {b.shape}")
    dots = np.abs(np.einsum("ij,ij->i", a, b))
    return np.rad2deg(np.arccos(np.clip(dots, 0.0, 1.0)))


def _surface_selection(conduction: np.ndarray, core_z: slice) -> np.ndarray:
    structure = ndi.generate_binary_structure(rank=3, connectivity=1)
    eroded = ndi.binary_erosion(conduction, structure=structure, border_value=0)
    return conduction[core_z] & ~eroded[core_z]


def _compare_block(
    vectors: np.ndarray,
    conduction: np.ndarray,
    myocardium: np.ndarray,
    reliable: np.ndarray,
    kernel: np.ndarray,
    core_z: slice,
    min_neighbors: int,
    surface_only: bool,
    min_coherence: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]:
    norms = np.linalg.norm(vectors, axis=0)
    finite = np.all(np.isfinite(vectors), axis=0) & np.isfinite(norms) & (norms > 0)
    unit = np.zeros_like(vectors, dtype=np.float32)
    np.divide(vectors, norms[None], out=unit, where=finite[None])
    working = myocardium & ~conduction & finite & reliable
    kernel_sum = float(kernel.sum())
    _status("  convolution 1/7: myocardial neighbor counts")
    counts = signal.oaconvolve(working.astype(np.float32), kernel, mode="same")

    components = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
    sums: list[np.ndarray] = []
    for number, (i, j) in enumerate(components, start=2):
        _status(f"  convolution {number}/7: orientation tensor {i}{j}")
        field = np.where(working, unit[i] * unit[j], 0.0).astype(np.float32)
        sums.append(signal.oaconvolve(field, kernel, mode="same"))

    selected = _surface_selection(conduction, core_z) if surface_only else conduction[core_z]
    selected_count = int(selected.sum())
    valid = selected & finite[core_z] & reliable[core_z] & (counts[core_z] >= min_neighbors)
    positions = np.argwhere(valid)
    if positions.size == 0:
        empty_f = np.empty(0, dtype=np.float32)
        return positions, np.empty((0, 3), np.float32), np.empty((0, 3), np.float32), empty_f, empty_f, empty_f, selected_count

    z, y, x = positions.T
    matrices = np.empty((len(positions), 3, 3), dtype=np.float32)
    values = [component[core_z][z, y, x] for component in sums]
    matrices[:, 0, 0], matrices[:, 0, 1], matrices[:, 0, 2] = values[:3]
    matrices[:, 1, 0] = matrices[:, 0, 1]
    matrices[:, 2, 0] = matrices[:, 0, 2]
    matrices[:, 1, 1], matrices[:, 1, 2], matrices[:, 2, 2] = values[3:]
    matrices[:, 2, 1] = matrices[:, 1, 2]
    eigenvalues, eigenvectors = np.linalg.eigh(matrices)
    myocardial_axis = eigenvectors[:, :, 2]
    coherence = np.divide(
        eigenvalues[:, 2] - eigenvalues[:, 1],
        eigenvalues[:, 2],
        out=np.zeros(len(positions), dtype=np.float32),
        where=eigenvalues[:, 2] > np.finfo(np.float32).eps * kernel_sum,
    )
    conduction_vectors = np.moveaxis(unit[:, core_z], 0, -1)[z, y, x]
    delta = unsigned_vector_angle_degrees(conduction_vectors, myocardial_axis).astype(np.float32)
    keep = coherence >= min_coherence
    return (
        positions[keep], conduction_vectors[keep], myocardial_axis[keep], delta[keep],
        counts[core_z][z, y, x][keep], coherence[keep], selected_count,
    )


def _summary(values: np.ndarray, total: int) -> dict[str, float | int]:
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    return {
        "selected_conduction_voxels": total,
        "analyzed_voxels": int(values.size),
        "analyzed_percent": float(100 * values.size / total),
        "mean_delta_3d_deg": float(np.mean(values, dtype=np.float64)),
        "median_delta_3d_deg": float(median),
        "q1_delta_3d_deg": float(q1),
        "q3_delta_3d_deg": float(q3),
        "percent_above_30_deg": float(100 * np.mean(values > 30)),
        "percent_above_45_deg": float(100 * np.mean(values > 45)),
    }


def _save_projection(data: np.ndarray, path: Path, title: str, xlabel: str, ylabel: str) -> None:
    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("black")
    fig, ax = plt.subplots(figsize=(10, 8))
    image = ax.imshow(
        np.ma.masked_less(data, 0), origin="lower", cmap=cmap,
        vmin=0, vmax=90, interpolation="nearest", aspect="equal",
    )
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    fig.colorbar(image, ax=ax, shrink=0.85, label="Maximum Δ3D (degrees)")
    fig.tight_layout()
    fig.savefig(path, dpi=250)
    plt.close(fig)


def script() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vectors", type=Path, required=True, help="eigen_vec.ome.zarr, its output parent, or NPY slice directory")
    parser.add_argument("--conduction-mask", type=Path, required=True)
    parser.add_argument("--myocardium-mask", type=Path, required=True)
    parser.add_argument("--fa", type=Path, default=None, help="optional FA TIFF/JP2 directory")
    parser.add_argument("--fa-encoding", choices=("auto", "unit", "uint8"), default="auto")
    parser.add_argument("--min-fa", type=float, default=0.3)
    parser.add_argument("--spacing-um", type=float, required=True)
    parser.add_argument("--radius-um", type=float, default=200.0)
    parser.add_argument("--surface-gap-voxels", type=int, default=0)
    parser.add_argument("--min-neighbors", type=int, default=100)
    parser.add_argument("--min-coherence", type=float, default=0.1)
    parser.add_argument("--surface-only", action="store_true")
    parser.add_argument("--slices-per-block", type=int, default=16)
    parser.add_argument("--start-slice", type=int, default=0)
    parser.add_argument("--end-slice", type=int, default=None)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--output-dir", type=Path, default=Path("conduction_vector_analysis"))
    args = parser.parse_args()

    if args.spacing_um <= 0 or args.radius_um <= 0:
        raise ValueError("Spacing and radius must be positive")
    if args.surface_gap_voxels < 0 or args.surface_gap_voxels * args.spacing_um >= args.radius_um:
        raise ValueError("The non-negative surface gap must be smaller than the radius")
    if not 0 <= args.min_fa <= 1 or not 0 <= args.min_coherence <= 1:
        raise ValueError("--min-fa and --min-coherence must be in [0,1]")

    reader = VectorReader(args.vectors)
    target_shape = reader.shape
    _status(f"Vector field: {reader.path}, shape={target_shape}")
    conduction_files = _slice_files(args.conduction_mask)
    myocardium_files = _slice_files(args.myocardium_mask)
    from cardiotensor.scripts.analysis_conduction_ha import _read_image
    conduction_shape = (len(conduction_files), *_read_image(conduction_files[0]).shape)
    myocardium_shape = (len(myocardium_files), *_read_image(myocardium_files[0]).shape)
    conduction_factors = _infer_mask_factors(conduction_shape, target_shape, "Conduction mask")
    myocardium_factors = _infer_mask_factors(myocardium_shape, target_shape, "Myocardium mask")

    fa_files = None
    fa_path = args.fa
    if fa_path is None:
        automatic_fa = reader.path.parent / "FA"
        if automatic_fa.exists():
            fa_path = automatic_fa
            _status(f"Automatically using FA directory: {fa_path}")
    if fa_path is not None:
        fa_files = _slice_files(fa_path)
        if len(fa_files) != target_shape[0]:
            raise ValueError("FA and vector slice counts must match")

    gap_um = args.surface_gap_voxels * args.spacing_um
    kernel = ellipsoid_kernel(args.radius_um, (args.spacing_um,) * 3, gap_um)
    halo = int(np.ceil(args.radius_um / args.spacing_um))
    start = args.start_slice
    end = target_shape[0] if args.end_slice is None else args.end_slice
    if not 0 <= start < end <= target_shape[0]:
        raise ValueError("Invalid slice range")
    block_starts = list(range(start, end, args.slices_per_block))
    _status(f"Kernel={int(kernel.sum()):,} voxels; halo={halo}; blocks={len(block_starts)}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    projection_dir = args.output_dir / "spatial_maps"
    projection_dir.mkdir(exist_ok=True)
    projection_xy = np.full(target_shape[1:], -1, dtype=np.float32)
    projection_xz = np.full((target_shape[0], target_shape[2]), -1, dtype=np.float32)
    projection_yz = np.full((target_shape[0], target_shape[1]), -1, dtype=np.float32)
    deltas: list[np.ndarray] = []
    coherences: list[np.ndarray] = []
    selected_total = 0
    csv_path = args.output_dir / "per_voxel.csv"
    with csv_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["z", "y", "x", "conduction_vx", "conduction_vy", "conduction_vz", "myocardium_vx", "myocardium_vy", "myocardium_vz", "delta_3d_deg", "n_neighbors", "myocardium_coherence"])
        for block_number, core_start in enumerate(_progress(block_starts, total=len(block_starts), description="Vector blocks"), 1):
            core_stop = min(core_start + args.slices_per_block, end)
            core_conduction = _load_resampled_mask_block(conduction_files, core_start, core_stop, args.workers, target_shape, conduction_factors)
            if not np.any(core_conduction):
                _status(f"Block {block_number}/{len(block_starts)}: no conduction voxels")
                continue
            ys, xs = np.where(np.any(core_conduction, axis=0))
            y0, y1 = max(0, int(ys.min()) - halo), min(target_shape[1], int(ys.max()) + halo + 1)
            x0, x1 = max(0, int(xs.min()) - halo), min(target_shape[2], int(xs.max()) + halo + 1)
            halo_start, halo_stop = max(0, core_start - halo), min(target_shape[0], core_stop + halo)
            crop = (slice(y0, y1), slice(x0, x1))
            _status(f"Block {block_number}/{len(block_starts)}: core [{core_start},{core_stop}), halo [{halo_start},{halo_stop})")
            vectors = reader.load(halo_start, halo_stop, crop)
            conduction = _load_resampled_mask_block(conduction_files, halo_start, halo_stop, args.workers, target_shape, conduction_factors, crop)
            myocardium = _load_resampled_mask_block(myocardium_files, halo_start, halo_stop, args.workers, target_shape, myocardium_factors, crop)
            reliable = np.ones(conduction.shape, dtype=bool)
            if fa_files is not None:
                fa = _fa_to_unit_interval(_load_file_block(fa_files, halo_start, halo_stop, args.workers, crop), args.fa_encoding)
                reliable = np.isfinite(fa) & (fa >= args.min_fa)
            result = _compare_block(vectors, conduction, myocardium, reliable, kernel, slice(core_start - halo_start, core_stop - halo_start), args.min_neighbors, args.surface_only, args.min_coherence)
            positions, conduction_v, myocardial_v, delta, counts, coherence, selected_count = result
            selected_total += selected_count
            if not delta.size:
                _status("  no vectors passed neighbor/coherence thresholds")
                continue
            positions[:, 0] += core_start
            positions[:, 1] += y0
            positions[:, 2] += x0
            deltas.append(delta)
            coherences.append(coherence)
            np.maximum.at(projection_xy, (positions[:, 1], positions[:, 2]), delta)
            np.maximum.at(projection_xz, (positions[:, 0], positions[:, 2]), delta)
            np.maximum.at(projection_yz, (positions[:, 0], positions[:, 1]), delta)
            writer.writerows((*map(int, p), *map(float, cv), *map(float, mv), float(d), int(round(n)), float(c)) for p, cv, mv, d, n, c in zip(positions, conduction_v, myocardial_v, delta, counts, coherence, strict=True))
            handle.flush()
            _status(f"  wrote {delta.size:,} vector comparisons")

    if not deltas:
        raise ValueError("No conduction vectors passed the analysis thresholds")
    values = np.concatenate(deltas)
    coherence_values = np.concatenate(coherences)
    summary = _summary(values, selected_total) | {
        "median_myocardium_coherence": float(np.median(coherence_values)),
        "radius_um": args.radius_um,
        "spacing_um": args.spacing_um,
        "surface_gap_voxels": args.surface_gap_voxels,
        "surface_gap_um": gap_um,
        "min_neighbors": args.min_neighbors,
        "min_coherence": args.min_coherence,
        "min_fa": args.min_fa if fa_files is not None else None,
        "fa_path": str(fa_path) if fa_path is not None else None,
        "selection": "surface_voxels" if args.surface_only else "all_voxels",
    }
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(values, bins=np.arange(0, 92, 2), color="#4477aa")
    ax.axvline(summary["median_delta_3d_deg"], color="black", linestyle="--", label="median")
    ax.set(xlabel="Unsigned 3D orientation difference (degrees)", ylabel="Conduction surface voxels", xlim=(0, 90))
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(args.output_dir / "delta_3d_histogram.png", dpi=250)
    plt.close(fig)
    _status("Saving maximum-Δ3D spatial projections")
    np.save(projection_dir / "max_delta_3d_xy.npy", projection_xy)
    np.save(projection_dir / "max_delta_3d_xz.npy", projection_xz)
    np.save(projection_dir / "max_delta_3d_yz.npy", projection_yz)
    _save_projection(projection_xy, projection_dir / "max_delta_3d_xy.png", "Maximum Δ3D projected along Z", "X voxel", "Y voxel")
    _save_projection(projection_xz, projection_dir / "max_delta_3d_xz.png", "Maximum Δ3D projected along Y", "X voxel", "Z voxel")
    _save_projection(projection_yz, projection_dir / "max_delta_3d_yz.png", "Maximum Δ3D projected along X", "Y voxel", "Z voxel")
    _status("3D vector analysis complete")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    script()
