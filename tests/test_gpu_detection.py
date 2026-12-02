from types import SimpleNamespace

import numpy as np

import cardiotensor.orientation.orientation_computation_functions as orientation_functions
from cardiotensor.orientation.orientation_computation_functions import (
    calculate_structure_tensor,
)
from cardiotensor.utils import utils


def test_gpu_count_runs_cupy_probe_in_subprocess(monkeypatch):
    monkeypatch.setenv("SLURM_JOB_ID", "123")
    monkeypatch.setenv("SLURM_JOB_GPUS", "0,1")
    calls = []

    def fake_run(command, **kwargs):
        calls.append((command, kwargs))
        return SimpleNamespace(stdout="2\n")

    monkeypatch.setattr(utils.subprocess, "run", fake_run)

    assert utils.get_gpu_count() == 2
    command, kwargs = calls[0]
    assert command[0] == utils.sys.executable
    assert command[1] == "-c"
    assert "import cupy as cp" in command[2]
    assert command[3] == "2"
    assert kwargs["check"] is True
    assert kwargs["timeout"] == 60


def test_gpu_count_returns_zero_when_cupy_probe_fails(monkeypatch):
    monkeypatch.setenv("SLURM_JOB_ID", "123")
    monkeypatch.setenv("SLURM_JOB_GPUS", "0")

    def fail_probe(*args, **kwargs):
        raise utils.subprocess.CalledProcessError(1, args[0])

    monkeypatch.setattr(utils.subprocess, "run", fail_probe)

    assert utils.get_gpu_count() == 0


def test_structure_tensor_uses_one_worker_per_gpu(monkeypatch):
    captured = {}

    def fake_parallel(volume, sigma, rho, **kwargs):
        captured.update(kwargs)
        shape = (3, *volume.shape)
        return (
            None,
            np.zeros(shape, dtype=np.float32),
            np.zeros(shape, dtype=np.float32),
        )

    monkeypatch.setattr(orientation_functions, "get_gpu_count", lambda: 2)
    monkeypatch.setattr(
        orientation_functions, "parallel_structure_tensor_analysis", fake_parallel
    )

    calculate_structure_tensor(
        np.ones((2, 3, 4), dtype=np.uint8),
        sigma=1.0,
        rho=1.0,
        use_gpu=True,
    )

    assert captured["devices"] == ["cuda:0", "cuda:1"]


def test_structure_tensor_supports_multiple_workers_per_gpu(monkeypatch):
    captured = {}

    def fake_parallel(volume, sigma, rho, **kwargs):
        captured.update(kwargs)
        shape = (3, *volume.shape)
        return (
            None,
            np.zeros(shape, dtype=np.float32),
            np.zeros(shape, dtype=np.float32),
        )

    monkeypatch.setattr(orientation_functions, "get_gpu_count", lambda: 2)
    monkeypatch.setattr(
        orientation_functions, "parallel_structure_tensor_analysis", fake_parallel
    )

    calculate_structure_tensor(
        np.ones((2, 3, 4), dtype=np.uint8),
        sigma=1.0,
        rho=1.0,
        use_gpu=True,
        gpu_workers_per_device=2,
    )

    assert captured["devices"] == ["cuda:0", "cuda:0", "cuda:1", "cuda:1"]
