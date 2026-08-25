import sys
import argparse
from pathlib import Path

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.main.parameters import TIME_LIMIT, factor_atm_to_pa
from src.main.sim_amplitude import DEFAULT_R_0, solve_model
from src.utility.plot import plot_solution


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_cycle"
QUICK_OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_cycle_quick"

CYCLE_AMPLITUDES_ATM = (1.4, 1.0, 0.5)
CYCLE_FREQUENCIES = (30e3, 15e3, 20e3)


def cycle_acustic_pressure_args(amplitudes_atm=CYCLE_AMPLITUDES_ATM, frequencies=CYCLE_FREQUENCIES):

    return {
        "type": "cycle_sequence",
        "amplitudes": np.asarray(amplitudes_atm, dtype=float) * factor_atm_to_pa,
        "frequencies": np.asarray(frequencies, dtype=float),
    }


def cycle_period(frequencies=CYCLE_FREQUENCIES):

    return np.sum(1.0 / np.asarray(frequencies, dtype=float))


def run_cycle_simulation(time_limit=None, output_dir=OUTPUT_DIR):

    acustic_pressure_args = cycle_acustic_pressure_args()
    solution = solve_model(
        acustic_pressure_args,
        R_0=DEFAULT_R_0,
        time_limit=time_limit if time_limit is not None else TIME_LIMIT,
        rtol=1e-6,
        atol=1e-10,
    )
    output_path = plot_solution(
        solution,
        acustic_pressure_args,
        output_path=output_dir / "cycle_evolution.png",
    )

    return solution, output_path


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="Run one 3-cycle pressure period.")
    args = parser.parse_args()

    if args.quick:
        output_dir = QUICK_OUTPUT_DIR
        time_limit = cycle_period()
    else:
        output_dir = OUTPUT_DIR
        time_limit = None

    solution, output_path = run_cycle_simulation(
        time_limit=time_limit,
        output_dir=output_dir,
    )

    print(f"status: {solution.message}")
    print(f"min radius: {np.nanmin(solution.y[0]):.6e} m")
    print(f"max temperature: {solution.max_temperature:.6e} K")
    print(f"figure: {output_path}")


if __name__ == "__main__":
    main()
