from pathlib import Path
from time import perf_counter

from cardiotensor.tractography.generate_streamlines import (
    generate_streamlines_from_params,
)
from cardiotensor.utils.image_io import vector_field_path
from cardiotensor.utils.utils import read_conf_file

# Edit these values to test different workloads.
CONF_FILE = Path("parameters_example.conf")
ANGLE_MODE = "ha_ia"  # "ha_ia" uses HA/IA, "az_el" uses AZ/EL

START_Z = 0
END_Z = None
START_Y = 0
END_Y = None
START_X = 0
END_X = None

BIN_FACTOR = 1
NUM_SEEDS = 500
FA_SEED_MIN = 0.2
FA_THRESHOLD = 0.1
STEP_LENGTH = 0.5
MAX_STEPS = None
ANGLE_THRESHOLD = 60.0
MIN_LENGTH_PTS = 10
BIDIRECTIONAL = True
SAVE_TRK_FILE = True

RUN_SCALAR_INTERPOLATION_BENCHMARK = True
SCALAR_BENCHMARK_POINTS = 200_000


try:
    from numba import njit
except ImportError:
    njit = None


def script() -> None:
    # if RUN_SCALAR_INTERPOLATION_BENCHMARK:
    # run_scalar_interpolation_benchmark()

    # sys.exit()

    params = read_conf_file(CONF_FILE)
    output_dir = Path(params.get("OUTPUT_PATH", "./output"))
    angle_folder = "HA" if ANGLE_MODE == "ha_ia" else "AZ"

    print("Streamline speed test")
    print(f"Config:       {CONF_FILE}")
    print(f"Output dir:   {output_dir}")
    print(f"Angle mode:   {ANGLE_MODE}")
    print(f"Seeds:        {NUM_SEEDS}")
    print(f"Step length:  {STEP_LENGTH}")
    print(f"Max steps:    {MAX_STEPS}")
    print(f"Bidirectional:{BIDIRECTIONAL}")
    print()

    t0 = perf_counter()
    generate_streamlines_from_params(
        vector_field_dir=vector_field_path(
            output_dir, params.get("VECTOR_FORMAT", "zarr")
        ),
        output_dir=output_dir,
        fa_dir=output_dir / "FA",
        angle_dir=output_dir / angle_folder,
        mask_path=params.get("MASK_PATH", None),
        start_xyz=(START_Z, START_Y, START_X),
        end_xyz=(END_Z, END_Y, END_X),
        bin_factor=BIN_FACTOR,
        num_seeds=NUM_SEEDS,
        fa_seed_min=FA_SEED_MIN,
        fa_threshold=FA_THRESHOLD,
        step_length=STEP_LENGTH,
        max_steps=MAX_STEPS,
        angle_threshold=ANGLE_THRESHOLD,
        min_length_pts=MIN_LENGTH_PTS,
        bidirectional=BIDIRECTIONAL,
        save_trk_file=SAVE_TRK_FILE,
    )
    elapsed = perf_counter() - t0

    print()
    print(f"Total streamline pipeline time: {elapsed:.2f} s")
    print(f"Average per requested seed:     {elapsed / NUM_SEEDS:.6f} s")


if __name__ == "__main__":
    script()
