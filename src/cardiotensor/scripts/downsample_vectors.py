#!/usr/bin/env python3
"""Downsample an axial 3D vector field without cancelling v and -v."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from cardiotensor.utils.downsampling import (
    downsample_vector_volume,
    downsample_volume,
)


def script() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--vectors",
        type=Path,
        required=True,
        help="CardioTensor eigen_vec.ome.zarr or per-slice eigen_vec NPY directory",
    )
    parser.add_argument("--bin-factor", type=int, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--mask",
        type=Path,
        default=None,
        help="optional mask applied before orientation-tensor averaging",
    )
    parser.add_argument(
        "--fa",
        type=Path,
        default=None,
        help="optional FA slice directory to downsample into the same bin folder",
    )
    parser.add_argument(
        "--input-spacing-um",
        type=float,
        default=None,
        help="optional isotropic input spacing, recorded in metadata and OME-Zarr",
    )
    args = parser.parse_args()

    if args.bin_factor < 1:
        raise ValueError("--bin-factor must be at least 1")
    if args.input_spacing_um is not None and args.input_spacing_um <= 0:
        raise ValueError("--input-spacing-um must be positive")

    print(
        "[vector-downsampling] Using sign-invariant orientation-tensor "
        "averaging",
        flush=True,
    )
    vector_output = downsample_vector_volume(
        args.vectors,
        args.bin_factor,
        args.output_dir,
        mask_path=args.mask,
        voxel_size_um=args.input_spacing_um,
    )
    if args.fa is not None:
        print("[vector-downsampling] Downsampling FA", flush=True)
        downsample_volume(
            args.fa,
            args.bin_factor,
            args.output_dir,
            subfolder="FA",
            out_ext="tif",
        )

    output_spacing = (
        None
        if args.input_spacing_um is None
        else args.input_spacing_um * args.bin_factor
    )
    metadata = {
        "method": "principal_eigenvector_of_sum_vvT",
        "axial_sign_invariant": True,
        "input_vectors": str(args.vectors.resolve()),
        "mask": None if args.mask is None else str(args.mask.resolve()),
        "bin_factor": args.bin_factor,
        "input_spacing_um": args.input_spacing_um,
        "output_spacing_um": output_spacing,
        "vector_output": str(vector_output.resolve()),
    }
    metadata_path = args.output_dir / f"bin{args.bin_factor}" / "vector_binning.json"
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"[vector-downsampling] Vector output: {vector_output}", flush=True)
    if output_spacing is not None:
        print(
            f"[vector-downsampling] Output spacing: {output_spacing:g} µm",
            flush=True,
        )
    print(f"[vector-downsampling] Metadata: {metadata_path}", flush=True)


if __name__ == "__main__":
    script()
