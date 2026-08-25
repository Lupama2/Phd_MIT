import re
import sys
from pathlib import Path

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.lib.fun_puente_instabilities import (
    MODE_NAMES,
    PUENTE_MODE_INDEXES,
    RT_MODE_INDEXES,
    SHAPE_MODE_INDEXES,
    build_solution_for_plot,
    read_puente_output,
    solve_puente_instabilities,
)
from src.main.sim_amplitude import POST_TRANSIENT_TIME
from src.main.parameters import FREQ_LIMITS
from src.utility.plot import plot_puente_energy_instability_limits, plot_puente_energy_sweep, plot_solution


INPUT_DIR = PROJECT_ROOT / "data" / "inputs" / "puente_energy"
OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_puente_energy"
EVOLUTION_OUTPUT_DIR = OUTPUT_DIR / "evolutions"

def energy_from_folder_name(folder_name):

    match = re.search(r"E_([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)", folder_name)

    if match is None:
        raise ValueError(f"Could not read energy from folder name: {folder_name}")

    return float(match.group(1))


def mode_maximums_after_time(data, solution, time_min):

    t_mask = solution.t >= time_min
    R = np.interp(solution.t, data["tiempo"], data["radio"])

    max_values = []
    for mode_index in PUENTE_MODE_INDEXES:
        if np.any(t_mask):
            mode_ratio = np.abs(solution.y[mode_index, t_mask] / R[t_mask])
            max_values.append(np.nanmax(mode_ratio))
        else:
            max_values.append(np.nan)

    return np.array(max_values)


def instability_limits(data, solution, mode_indexes):

    R = np.interp(solution.t, data["tiempo"], data["radio"])
    temperature = np.interp(solution.t, data["tiempo"], data["temperatura"])
    mode_ratios = np.array([
        np.abs(solution.y[mode_index] / R)
        for mode_index in mode_indexes
    ])

    unstable = np.any(mode_ratios > 1.0, axis=0)

    if np.any(unstable):
        instability_index = np.argmax(unstable)
    else:
        instability_index = len(solution.t) - 1

    previous_instability_slice = slice(0, instability_index + 1)

    return {
        "min_radius": np.nanmin(R[previous_instability_slice]),
        "max_temperature": np.nanmax(temperature[previous_instability_slice]),
        "time": solution.t[instability_index] if np.any(unstable) else np.nan,
    }


def process_energy_folder(folder_path, plot_evolution=True):

    input_path = folder_path / "res6.dat"

    if not input_path.exists():
        return None

    energy = energy_from_folder_name(folder_path.name)
    full_data = read_puente_output(input_path)
    data, M_g, solution = solve_puente_instabilities(input_path)

    result = {
        "energy": energy,
        "initial_radius": full_data["radio"][0],
        "max_radius": np.nanmax(full_data["radio"]),
        "min_radius": np.nanmin(full_data["radio"]),
        "max_temperature": np.nanmax(full_data["temperatura"]),
        "max_mode_values": mode_maximums_after_time(data, solution, POST_TRANSIENT_TIME),
        "shape_instability_limits": instability_limits(data, solution, SHAPE_MODE_INDEXES),
        "rt_instability_limits": instability_limits(data, solution, RT_MODE_INDEXES),
        "success": solution.success,
    }

    if plot_evolution:
        output_path = EVOLUTION_OUTPUT_DIR / f"E_{energy:.2f}_mJ.png"
        plot_solution_data = build_solution_for_plot(data, solution)
        plot_solution(
            plot_solution_data,
            (0.0, FREQ_LIMITS[0], 0.0),
            output_path=output_path,
        )

    return result


def solve_puente_energy_sweep():

    results = []
    skipped = 0

    for folder_path in sorted(INPUT_DIR.iterdir()):
        if not folder_path.is_dir():
            continue

        result = process_energy_folder(folder_path)

        if result is None:
            skipped += 1
            print(f"skip: {folder_path.name} has no res6.dat")
            continue

        results.append(result)
        print(
            f"energy = {result['energy']:.2f} mJ, "
            f"success = {result['success']}"
        )

    if len(results) == 0:
        raise ValueError("No puente energy simulations with res6.dat were found.")

    print(f"processed: {len(results)}")
    print(f"skipped: {skipped}")

    results = sorted(results, key=lambda result: result["energy"])

    return results


def plot_results(results):

    energies = np.array([result["energy"] for result in results])
    initial_radius = np.array([result["initial_radius"] for result in results])
    max_radius = np.array([result["max_radius"] for result in results])
    min_radius = np.array([result["min_radius"] for result in results])
    max_temperature = np.array([result["max_temperature"] for result in results])

    max_mode_values = {
        mode_name: np.array([
            result["max_mode_values"][mode_index]
            for result in results
        ])
        for mode_index, mode_name in enumerate(MODE_NAMES)
    }
    shape_instability_limits = {
        key: np.array([
            result["shape_instability_limits"][key]
            for result in results
        ])
        for key in ("min_radius", "max_temperature", "time")
    }
    rt_instability_limits = {
        key: np.array([
            result["rt_instability_limits"][key]
            for result in results
        ])
        for key in ("min_radius", "max_temperature", "time")
    }

    output_path = plot_puente_energy_sweep(
        energies,
        initial_radius,
        max_radius,
        min_radius,
        max_temperature,
        max_mode_values,
        output_path=OUTPUT_DIR / "puente_energy_sweep.png",
    )
    instability_limits_output_path = plot_puente_energy_instability_limits(
        energies,
        shape_instability_limits,
        rt_instability_limits,
        output_path=OUTPUT_DIR / "puente_energy_instability_limits.png",
    )

    return output_path, instability_limits_output_path


def main():

    results = solve_puente_energy_sweep()
    output_path, instability_limits_output_path = plot_results(results)

    print(f"sweep figure: {output_path}")
    print(f"instability limits figure: {instability_limits_output_path}")


if __name__ == "__main__":
    main()
