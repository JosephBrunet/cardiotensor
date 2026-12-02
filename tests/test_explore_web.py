"""Browser viewer geometry and bounded IO, without importing desktop backends."""

import importlib.util
import json
import sys
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pytest

_SCRIPT = Path(__file__).parents[1] / "src/cardiotensor/scripts/explore_web.py"
_SPEC = importlib.util.spec_from_file_location("_cardiotensor_web", _SCRIPT)
web = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = web
_SPEC.loader.exec_module(web)


@pytest.fixture
def image():
    return web.ImageInfo(
        "zarr://https://example.org/heart/",
        np.array([100, 200, 300]),
        np.array([8.01, 8.01, 8.01]),
        np.array([4.005, 4.005, 4.005]),
    )


def test_normalize_user_url():
    source, http = web.normalize_image_url(
        web.DEFAULT_IMAGE.replace(":", r"\:") + "&#x20;"
    )
    assert source == "zarr://" + http
    assert http.startswith("https://storage.googleapis.com/ucl-hip-ct-")
    assert http.endswith(".ome.zarr/")


def test_inspect_axis_order_and_affine(monkeypatch):
    metadata = {
        "axes": [{"name": n, "unit": "micrometer"} for n in ("z", "y", "x")],
        "datasets": [
            {
                "path": "0",
                "coordinateTransformations": [
                    {"type": "scale", "scale": [30, 20, 10]},
                    {"type": "translation", "translation": [3, 2, 1]},
                ],
            }
        ],
    }

    def read(url):
        if url.endswith("/0/zarr.json"):
            return {"shape": [300, 200, 100]}
        return {"attributes": {"ome": {"multiscales": [metadata]}}}

    monkeypatch.setattr(web, "read_json", read)
    info = web.inspect_image("https://example.org/heart")
    np.testing.assert_array_equal(info.shape_xyz, [100, 200, 300])
    np.testing.assert_array_equal(info.spacing, [10, 20, 30])
    np.testing.assert_array_equal(info.origin, [1, 2, 3])


def test_npy_global_slice_indices_and_physical_positions(tmp_path, image):
    field = np.zeros((3, 2, 4), dtype=np.float32)
    field[0] = 1
    np.save(tmp_path / "eigen_vec_000005.npy", field)
    source = web.VectorSource(tmp_path, image)
    np.testing.assert_array_equal(source.shape_zyx, [6, 2, 4])
    assert source.plane(0, slice(None), slice(None)) is None
    center = source.origin + np.array([1.5, 0.5, 5]) * source.spacing
    segments, colors, _ = web.sample_segments(source, center, 16, 1, 100, 20)
    assert len(segments) == 8
    np.testing.assert_allclose(segments.mean(axis=1)[:, 2], 4.005 + 5 * 8.01)
    np.testing.assert_allclose(segments[:, 1] - segments[:, 0], [[20, 0, 0]] * 8)
    np.testing.assert_allclose(colors, [[1, 0, 0]] * 8)


def test_candidate_limit_is_applied_before_reads():
    class Source:
        spacing, origin = np.ones(3), np.zeros(3)
        shape_zyx = np.array([1000, 1000, 1000])
        candidates = 0

        def plane(self, z, ys, xs):
            shape = (len(range(*ys.indices(1000))), len(range(*xs.indices(1000))))
            self.candidates += np.prod(shape)
            return np.ones((3, *shape))

    source = Source()
    segments, _, stride = web.sample_segments(source, [500] * 3, 500, 1, 100, 1)
    assert stride > 1
    assert len(segments) == source.candidates <= 100


@pytest.mark.parametrize("center", [[-1000] * 3, [1000] * 3])
def test_roi_outside_volume_does_not_read(center):
    class Source:
        spacing, origin = np.ones(3), np.zeros(3)
        shape_zyx = np.array([10, 10, 10])

        def plane(self, *args):
            pytest.fail("An out-of-bounds ROI must not read any chunks")

    segments, _, _ = web.sample_segments(Source(), center, 8, 1, 100, 1)
    assert segments.shape == (0, 2, 3)


def test_zero_nonfinite_and_axial_signs(tmp_path, image):
    field = np.array(
        [[[1, -1, 0, np.nan, np.inf]], [[0] * 5], [[0] * 5]], dtype=np.float32
    )
    np.save(tmp_path / "eigen_vec_000000.npy", field)
    source = web.VectorSource(tmp_path, image)
    segments, colors, _ = web.sample_segments(source, image.origin, 16, 1, 100, 10)
    assert len(segments) == 2
    np.testing.assert_array_equal(colors, [[1, 0, 0], [1, 0, 0]])
    np.testing.assert_allclose(
        np.linalg.norm(segments[:, 1] - segments[:, 0], axis=1), 10
    )


@pytest.mark.parametrize("physical_units", [True, False])
def test_binned_zarr_geometry_and_completion(tmp_path, image, physical_units):
    zarr = pytest.importorskip("zarr")
    root = zarr.open_group(str(tmp_path / "eigen_vec.ome.zarr"), mode="w")
    level = root.create_group("bin8")
    level.create_array("vectors", data=np.ones((3, 2, 2, 2), dtype=np.float32))
    level.create_array("completed", data=np.array([True, False]))
    axes = [{"name": "component", "type": "channel"}] + [
        {"name": n, "type": "space"} for n in ("z", "y", "x")
    ]
    if physical_units:
        for a in axes[1:]:
            a["unit"] = "micrometer"
    unit = 8.01 if physical_units else 1
    root.attrs["ome"] = {
        "version": "0.5",
        "multiscales": [
            {
                "axes": axes,
                "datasets": [
                    {
                        "path": "bin8/vectors",
                        "coordinateTransformations": [
                            {
                                "type": "scale",
                                "scale": [1, 8 * unit, 8 * unit, 8 * unit],
                            },
                            {
                                "type": "translation",
                                "translation": [0, 3.5 * unit, 3.5 * unit, 3.5 * unit],
                            },
                        ],
                    }
                ],
            }
        ],
    }
    source = web.VectorSource(tmp_path / "eigen_vec.ome.zarr/bin8", image)
    np.testing.assert_allclose(source.spacing, [64.08] * 3)
    np.testing.assert_allclose(source.origin, [32.04] * 3)
    center = source.origin + source.spacing / 2
    segments, _, _ = web.sample_segments(source, center, 8, 1, 100, 10)
    assert len(segments) == 4  # The second Z slice is unfinished.
    np.testing.assert_allclose(segments.mean(axis=1)[:, 2], 32.04)


def test_explicit_crop_geometry(tmp_path, image):
    np.save(tmp_path / "eigen_vec_000000.npy", np.ones((3, 1, 1)))
    source = web.VectorSource(tmp_path, image, [16, 24, 32], [100, 200, 300])
    segments, _, _ = web.sample_segments(source, [100, 200, 300], 2, 1, 10, 5)
    np.testing.assert_allclose(segments.mean(axis=1), [[100, 200, 300]])


@pytest.mark.parametrize(
    "argv",
    [
        ["--stride", "0"],
        ["--roi-size", "-1"],
        ["--max-vectors", "0"],
        ["--vector-spacing-um", "1", "nan", "1"],
        ["--vector-origin-um", "inf", "0", "0"],
        ["--port", "65536"],
    ],
)
def test_invalid_settings_fail_before_network(argv, monkeypatch):
    monkeypatch.setattr(
        web, "inspect_image", lambda _: pytest.fail("Unexpected network access")
    )
    with pytest.raises(SystemExit) as exc:
        web.script(argv)
    assert exc.value.code == 2


def test_live_viewer_annotations_and_saved_state(tmp_path, image):
    ng = pytest.importorskip("neuroglancer")
    np.save(tmp_path / "eigen_vec_000000.npy", np.ones((3, 4, 4), dtype=np.float32))
    source = web.VectorSource(tmp_path, image)
    args = web.parser().parse_args(
        ["--stride", "1", "--save-state", str(tmp_path / "view.json")]
    )
    ng.set_server_bind_address("127.0.0.1", 0)
    explorer = web.Explorer(ng, image, source, args)
    try:
        explorer.executor.submit(lambda: None).result(timeout=15)
        annotations = explorer.viewer.state.layers[
            "Vectors · RGB = |x y z|"
        ].annotations
        assert len(annotations) == 16
        center = (annotations[0].point_a + annotations[0].point_b) / 2
        np.testing.assert_allclose(center, [0.5, 0.5, 0.5], atol=1e-6)
        with urlopen(str(explorer.viewer), timeout=10) as response:
            assert response.status == 200
            assert b"<html" in response.read().lower()
        explorer.save(explorer.viewer.state)
        data = json.loads(args.save_state.read_text())
        assert data["layout"] == "4panel"
        assert data["layers"][1]["annotations"] == []
        assert data["layers"][1]["annotationProperties"][0]["id"] == "red"
        args.state_file = args.save_state
        restored = web.Explorer(ng, image, source, args)
        try:
            restored.executor.submit(lambda: None).result(timeout=15)
            assert (
                len(restored.viewer.state.layers["Vectors · RGB = |x y z|"].annotations)
                == 16
            )
        finally:
            restored.close()
    finally:
        explorer.close()
        ng.stop()
