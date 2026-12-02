import numpy as np
import pytest

from cardiotensor.visualization.fury_support import streamtube_batches


def test_batches_keep_lines_and_colors_together():
    lengths = [3, 7, 2, 9, 4]
    lines = [np.zeros((n, 3)) for n in lengths]
    colors = [np.full((n, 4), i) for i, n in enumerate(lengths)]

    batches = list(streamtube_batches(lines, colors, 9, 7000))

    assert len(batches) > 1
    for batch_lines, batch_colors in batches:
        assert [len(line) for line in batch_lines] == [len(c) for c in batch_colors]
    assert sum(len(batch[0]) for batch in batches) == len(lines)


def test_too_long_streamline_raises():
    with pytest.raises(ValueError, match="Increase --downsample"):
        list(streamtube_batches([np.zeros((100, 3))], [np.zeros((100, 4))], 9, 1000))
