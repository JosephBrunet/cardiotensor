import numpy as np
import pytest

from cardiotensor.visualization.fury_support import streamtube_batches


def test_ragged_colors_remain_aligned_across_gpu_batches():
    lengths = [3, 7, 2, 9, 4]
    lines = [np.zeros((n, 3), dtype=np.float32) for n in lengths]
    colors = [np.full((n, 4), i / 5, dtype=np.float32) for i, n in enumerate(lengths)]
    batches = list(streamtube_batches(lines, colors, 9, 7000))
    assert len(batches) > 1
    offset = 0
    for batch_lines, batch_colors in batches:
        for line, color in zip(batch_lines, batch_colors):
            assert line is lines[offset]
            assert color is colors[offset]
            offset += 1
        n = len(batch_lines)
        points = sum(map(len, batch_lines))
        longest = max(map(len, batch_lines))
        assert 64 * 9 * points + 104 * n + 24 * n * longest <= 7000
    assert offset == len(lines)


def test_equal_length_colors_are_sliced_too():
    lines = [np.zeros((4, 3)) for _ in range(5)]
    colors = [np.full((4, 4), i) for i in range(5)]
    batches = list(streamtube_batches(lines, colors, 9, 5100))
    assert [len(batch[0]) for batch in batches] == [2, 2, 1]
    assert batches[-1][1][0] is colors[-1]


def test_single_line_too_large_has_actionable_error():
    with pytest.raises(ValueError, match="Increase --downsample"):
        list(streamtube_batches([np.zeros((100, 3))], [np.zeros((100, 4))], 9, 1000))


def test_point_color_count_is_validated():
    with pytest.raises(ValueError, match="one color per point"):
        list(streamtube_batches([np.zeros((3, 3))], [np.zeros((2, 4))], 9, 10000))


def test_tube_estimate_includes_padding_and_all_batches():
    from cardiotensor.visualization.fury_support import tube_allocation_estimate

    lines = [np.zeros((3, 3)), np.zeros((7, 3)), np.zeros((4, 3))]
    colors = [np.zeros((len(line), 4)) for line in lines]
    batches = [(lines[:2], colors[:2]), (lines[2:], colors[2:])]
    expected = (64 * 6 * 10 + 104 * 2 + 24 * 2 * 7) + (64 * 6 * 4 + 104 + 24 * 4)
    assert tube_allocation_estimate(batches, 6) == expected
    assert tube_allocation_estimate([], 6) == 0


def test_large_gpu_does_not_create_gigabyte_compute_batches():
    from cardiotensor.visualization.fury_support import tube_batch_limit

    limits = {
        "max-storage-buffer-binding-size": 2 * 1024**3,
        "max-buffer-size": 4 * 1024**3,
    }
    assert tube_batch_limit(limits) == 64 * 1024**2
    assert tube_batch_limit(limits, 4096) == 4096
    limits["max-storage-buffer-binding-size"] = 32 * 1024**2
    assert tube_batch_limit(limits) == 32 * 1024**2


def test_cpu_tubes_keep_each_points_color_and_cap_colors(monkeypatch):
    from types import SimpleNamespace

    import pygfx as gfx
    from fury import actor
    from pygfx.renderers import wgpu

    from cardiotensor.visualization.fury_support import colored_streamtubes

    limits = {"max-storage-buffer-binding-size": 1024**2, "max-buffer-size": 1024**2}
    monkeypatch.setattr(
        wgpu,
        "get_shared",
        lambda: SimpleNamespace(
            device=SimpleNamespace(limits=limits), adapter=SimpleNamespace(info={})
        ),
    )
    calls = []

    def cpu_mesh(lines, **kwargs):
        assert kwargs["backend"] == "cpu"
        assert kwargs["end_caps"] is True
        count = sum(len(line) * kwargs["segments"] + 2 for line in lines)
        calls.append(len(lines))
        return gfx.Mesh(
            gfx.Geometry(positions=np.zeros((count, 3), dtype=np.float32)),
            gfx.MeshPhongMaterial(color_mode="vertex"),
        )

    monkeypatch.setattr(actor, "streamtube", cpu_mesh)
    lines = [np.zeros((3, 3)), np.zeros((5, 3))]
    colors = [
        np.arange(12, dtype=np.float32).reshape(3, 4) / 20,
        np.arange(20, dtype=np.float32).reshape(5, 4) / 20,
    ]
    group = colored_streamtubes(lines, colors, 0.1, 6, max_buffer_size=2500)
    assert calls == [1, 1]
    for child, color in zip(group.children, colors):
        np.testing.assert_array_equal(
            child.geometry.colors.data[:-2], np.repeat(color, 6, axis=0)
        )
        np.testing.assert_array_equal(child.geometry.colors.data[-2:], color[[0, -1]])
