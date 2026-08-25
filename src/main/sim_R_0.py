import sys
import argparse
import csv
from pathlib import Path

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.main.parameters import AMP_LIMITS, FREQ_LIMITS, TIME_LIMIT
from src.main.sim_amplitude import (
    MODE_NAMES,
    POST_TRANSIENT_TIME,
    mode_maximums_after_time,
    solve_model,
)
from src.utility.plot import plot_R_0_sweep, plot_solution


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_R_0"
QUICK_OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_R_0_quick"


def solve_R_0_sweep(
    R_0_values=None,
    output_dir=OUTPUT_DIR,
    plot_evolutions=True,
    time_limit=TIME_LIMIT,
):

    if R_0_values is None:
        R_0_values = np.arange(2.0, 10.0, 0.5) * 1e-6

    min_radius = np.zeros_like(R_0_values)
    max_temperature = np.zeros_like(R_0_values)
    max_mode_values = {
        mode_name: np.zeros_like(R_0_values)
        for mode_name in MODE_NAMES
    }

    acustic_pressure_args = (
        AMP_LIMITS[1],
        FREQ_LIMITS[0],
        0.0,
    )

    for i, R_0 in enumerate(R_0_values):
        solution = solve_model(
            acustic_pressure_args,
            R_0=R_0,
            time_limit=time_limit,
            rtol=1e-6,
            atol=1e-10,
        )

        min_radius[i] = np.nanmin(solution.y[0])
        max_temperature[i] = solution.max_temperature
        max_values = mode_maximums_after_time(solution, POST_TRANSIENT_TIME)

        for mode_name, max_value in zip(MODE_NAMES, max_values):
            max_mode_values[mode_name][i] = max_value

        if plot_evolutions:
            output_path = output_dir / "evolutions" / f"R_0_{R_0 * 1e6:.2f}_um.png"
            plot_solution(solution, acustic_pressure_args, output_path=output_path)

        print(
            f"sweep {i + 1}/{len(R_0_values)}: "
            f"R_0 = {R_0 * 1e6:.2f} um, "
            f"success = {solution.success}"
        )

    return R_0_values, min_radius, max_temperature, max_mode_values


def save_R_0_sweep_results(R_0_values, min_radius, max_temperature, max_mode_values, output_path):

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = [
        "R_0_um",
        "min_radius_um",
        "max_temperature_K",
        *max_mode_values.keys(),
    ]

    with output_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        for i, R_0 in enumerate(R_0_values):
            row = {
                "R_0_um": R_0 * 1e6,
                "min_radius_um": min_radius[i] * 1e6,
                "max_temperature_K": max_temperature[i],
            }

            for mode_name, mode_values in max_mode_values.items():
                row[mode_name] = mode_values[i]

            writer.writerow(row)

    return output_path


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="Run a small R_0 sweep.")
    args = parser.parse_args()

    if args.quick:
        output_dir = QUICK_OUTPUT_DIR
        R_0_values = np.arange(2.0, 5.0, 1.0) * 1e-6
        plot_evolutions = False
        time_limit = 150e-6
    else:
        output_dir = OUTPUT_DIR
        R_0_values = None
        plot_evolutions = True
        time_limit = TIME_LIMIT

    R_0_values, min_radius, max_temperature, max_mode_values = solve_R_0_sweep(
        R_0_values=R_0_values,
        output_dir=output_dir,
        plot_evolutions=plot_evolutions,
        time_limit=time_limit,
    )
    output_path = plot_R_0_sweep(
        R_0_values,
        min_radius,
        max_temperature,
        max_mode_values,
        output_path=output_dir / "R_0_sweep.png",
    )
    csv_path = save_R_0_sweep_results(
        R_0_values,
        min_radius,
        max_temperature,
        max_mode_values,
        output_path=output_dir / "R_0_sweep.csv",
    )

    print(f"sweep figure: {output_path}")
    print(f"sweep csv: {csv_path}")


if __name__ == "__main__":
    main()
