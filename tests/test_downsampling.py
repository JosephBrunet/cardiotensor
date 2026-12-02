from __future__ import annotations

import importlib
from pathlib import Path

import numpy as np
import pytest
import zarr

from cardiotensor.utils.downsampling import (
    _downsample_vector_axes,
    _process_vector_range,
    downsample_vector_volume,
    downsample_volume,
)
from cardiotensor.utils.image_io import initialize_zarr_vector_field

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _binned_slice(store_path: Path, index: int) -> np.ndarray:
    """Read one (3, Y, X) slice from a binned Zarr vector store."""
    return zarr.open_group(store=str(store_path), mode="r")["vectors"][:, index]


def test_downsample_vector_axes_does_not_cancel_opposite_signs():
    vectors = np.zeros((3, 2, 2, 2), dtype=np.float32)
    vectors[0, 0] = 1.0
    vectors[0, 1] = -1.0

    result = _downsample_vector_axes(vectors, bin_factor=2)

    assert result.shape == (3, 1, 1)
    np.testing.assert_allclose(result[:, 0, 0], [1.0, 0.0, 0.0], atol=1e-6)
    np.testing.assert_allclose(np.linalg.norm(result[:, 0, 0]), 1.0, atol=1e-6)


def test_downsample_vector_volume_reads_zarr(tmp_path: Path):
    store = initialize_zarr_vector_field(tmp_path / "source", (2, 4, 4))
    vector_slice = np.zeros((3, 4, 4), dtype=np.float32)
    vector_slice[0] = 1.0
    store.write_slice(vector_slice, 0)
    store.write_slice(-vector_slice, 1)

    output_path = downsample_vector_volume(
        store.path, bin_factor=2, output_dir=tmp_path / "downsampled"
    )

    # The binned copy lives inside the source store.
    assert output_path == store.path / "bin2"
    result = _binned_slice(output_path, 0)
    assert result.shape == (3, 2, 2)
    np.testing.assert_allclose(result[0], 1.0, atol=1e-6)
    np.testing.assert_allclose(result[1:], 0.0, atol=1e-6)


def test_downsample_vector_volume_applies_mask_before_binning(tmp_path: Path):
    store = initialize_zarr_vector_field(tmp_path / "source", (2, 4, 4))
    vector_slice = np.zeros((3, 4, 4), dtype=np.float32)
    vector_slice[1] = 1.0
    vector_slice[0, :2, :2] = 1.0
    vector_slice[1, :2, :2] = 0.0
    store.write_slice(vector_slice, 0)
    store.write_slice(vector_slice, 1)

    mask_dir = tmp_path / "myocardium_mask"
    mask_dir.mkdir()
    mask_slice = np.zeros((2, 2), dtype=np.uint8)
    mask_slice[0, 0] = 1
    np.save(mask_dir / "mask_000000.npy", mask_slice)

    output_dir = tmp_path / "downsampled"
    output_path = downsample_vector_volume(store.path, 2, output_dir)
    unmasked = _binned_slice(output_path, 0)
    np.testing.assert_allclose(unmasked[:, 1, 1], [0.0, 1.0, 0.0], atol=1e-6)

    output_path = downsample_vector_volume(
        store.path, 2, output_dir, mask_path=mask_dir
    )
    masked = _binned_slice(output_path, 0)
    np.testing.assert_allclose(masked[:, 0, 0], [1.0, 0.0, 0.0], atol=1e-6)
    np.testing.assert_allclose(masked[:, 1, 1], 0.0, atol=1e-6)


def test_empty_mask_block_skips_vector_read(tmp_path: Path):
    class VectorReader:
        shape = (3, 2, 4, 4)

        def load_volume(self, *args, **kwargs):
            raise AssertionError("empty mask block should not read vectors")

    class MaskReader:
        shape = (1, 2, 2)

        def load_volume(self, *args, **kwargs):
            return np.zeros((1, 2, 2), dtype=np.uint8)

    store = initialize_zarr_vector_field(tmp_path, (1, 2, 2))
    _process_vector_range(
        VectorReader(),
        start_index=0,
        end_index=2,
        bin_factor=2,
        output_store=store,
        output_index=0,
        mask_reader=MaskReader(),
        mask_y_indices=np.array([0, 0, 1, 1]),
        mask_x_indices=np.array([0, 0, 1, 1]),
    )

    np.testing.assert_array_equal(
        _binned_slice(store.path, 0), np.zeros((3, 2, 2), dtype=np.float32)
    )
    assert store.completed[0]


def test_downsample_vector_volume_resumes(tmp_path: Path):
    store = initialize_zarr_vector_field(tmp_path / "source", (4, 4, 4))
    vector_slice = np.zeros((3, 4, 4), dtype=np.float32)
    vector_slice[0] = 1.0
    for z in range(4):
        store.write_slice(vector_slice, z)
    output_dir = tmp_path / "out"
    output_path = downsample_vector_volume(store.path, 2, output_dir)
    expected = _binned_slice(output_path, 0)

    # Mark slice 0 as done but corrupt it; mark slice 1 as not done.
    binned = zarr.open_group(store=str(output_path), mode="a")
    binned["vectors"][:, 0] = 7.0
    binned["vectors"][:, 1] = 7.0
    binned["completed"][1] = False

    # Resuming recomputes only the unfinished slice.
    downsample_vector_volume(store.path, 2, output_dir)
    np.testing.assert_array_equal(_binned_slice(output_path, 0), 7.0)
    np.testing.assert_allclose(_binned_slice(output_path, 1), expected, atol=1e-6)


def test_streamline_seed_selection_uses_mask(tmp_path: Path, monkeypatch):
    tractography = importlib.import_module(
        "cardiotensor.tractography.generate_streamlines"
    )
    vector_path = tmp_path / "vectors"
    fa_path = tmp_path / "FA"
    angle_path = tmp_path / "HA"
    mask_path = tmp_path / "mask"
    for path in (vector_path, fa_path, angle_path, mask_path):
        path.mkdir()

    myocardium = np.zeros((2, 2, 2), dtype=np.uint8)
    myocardium[:, 0, 0] = 1

    class FakeReader:
        def __init__(self, path):
            self.path = Path(path)
            self.shape = (3, 2, 2, 2) if self.path == vector_path else (2, 2, 2)

        def load_region(self, **kwargs):
            return np.ones((3, 2, 2, 2), dtype=np.float32)

        def load_volume(self, **kwargs):
            if self.path == mask_path:
                return myocardium.copy()
            return np.ones((2, 2, 2), dtype=np.float32)

    captured = {}

    def capture_seed_mask(seed_mask, num_seeds, random_seed):
        captured["seed_mask"] = seed_mask.copy()
        raise RuntimeError("seed mask captured")

    monkeypatch.setattr(tractography, "DataReader", FakeReader)
    monkeypatch.setattr(tractography, "_select_seed_points", capture_seed_mask)

    with pytest.raises(RuntimeError, match="seed mask captured"):
        tractography.generate_streamlines_from_params(
            vector_field_dir=vector_path,
            output_dir=tmp_path / "output",
            fa_dir=fa_path,
            angle_dir=angle_path,
            mask_path=mask_path,
            fa_seed_min=0.5,
        )

    np.testing.assert_array_equal(captured["seed_mask"], myocardium.astype(bool))


def test_streamline_generation_rejects_incomplete_scalar_outputs(
    tmp_path: Path, monkeypatch
):
    tractography = importlib.import_module(
        "cardiotensor.tractography.generate_streamlines"
    )
    vector_path = tmp_path / "vectors"
    fa_path = tmp_path / "FA"
    angle_path = tmp_path / "HA"
    for path in (vector_path, fa_path, angle_path):
        path.mkdir()

    class FakeReader:
        def __init__(self, path):
            self.path = Path(path)
            self.volume_info = {"type": "npy"}
            self.shape = (3, 8, 4, 4) if self.path == vector_path else (7, 4, 4)

    monkeypatch.setattr(tractography, "DataReader", FakeReader)

    with pytest.raises(RuntimeError, match="Orientation outputs are incomplete"):
        tractography.generate_streamlines_from_params(
            vector_field_dir=vector_path,
            output_dir=tmp_path / "output",
            fa_dir=fa_path,
            angle_dir=angle_path,
        )


def test_scalar_downsampling_rebuilds_unmarked_cache(tmp_path: Path):
    source = tmp_path / "source"
    source.mkdir()
    for index in range(4):
        np.save(source / f"FA_{index:06d}.npy", np.full((4, 4), 255, np.uint8))

    stale_dir = tmp_path / "output" / "bin2" / "FA"
    stale_dir.mkdir(parents=True)
    stale_path = stale_dir / "FA_000000.tif"
    stale_path.write_bytes(b"stale")

    downsample_volume(source, 2, tmp_path / "output", subfolder="FA", out_ext="tif")

    assert stale_path.stat().st_size > len(b"stale")
    assert (stale_dir / "FA_000001.tif").exists()
    assert (stale_dir / ".source_complete").exists()


def test_vector_store_name_prefers_existing_legacy_store(tmp_path: Path):
    from cardiotensor.utils.image_io import vector_field_path

    assert vector_field_path(tmp_path, "zarr") == tmp_path / "eigen_vec.ome.zarr"
    (tmp_path / "eigen_vec.zarr").mkdir()
    assert vector_field_path(tmp_path, "zarr") == tmp_path / "eigen_vec.zarr"


def test_binned_levels_are_listed_in_ome_metadata(tmp_path: Path):
    store = initialize_zarr_vector_field(tmp_path / "source", (4, 4, 4))
    for z in range(4):
        store.write_slice(np.ones((3, 4, 4), dtype=np.float32), z)

    downsample_vector_volume(store.path, 2, tmp_path / "out", voxel_size_um=8.0)

    ome = zarr.open_group(store=str(store.path), mode="r").attrs["ome"]
    datasets = ome["multiscales"][0]["datasets"]
    assert [d["path"] for d in datasets] == ["vectors", "bin2/vectors"]
    scale, translation = datasets[1]["coordinateTransformations"]
    assert scale["scale"] == [1.0, 16.0, 16.0, 16.0]
    assert translation["translation"] == [0.0, 4.0, 4.0, 4.0]
