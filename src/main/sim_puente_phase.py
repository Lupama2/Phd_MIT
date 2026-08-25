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
    read_puente_output,
    solve_puente_instabilities,
)
from src.utility.plot import plot_puente_phase_instability_limits, plot_puente_phase_sweep


INPUT_DIR = PROJECT_ROOT / "data" / "inputs" / "puente_phase"
OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_puente_phase"
ACUSTIC_AMPLITUDES = (0.1, 1.0, 1.4)
POST_TRANSIENT_TIME = 100e-6

def acustic_amplitude_and_phase_from_folder_name(folder_name):

    match = re.search(
        r"A_([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)_phase_([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)pi",
        folder_name,
    )

    if match is None:
        raise ValueError(f"Could not read amplitude and phase from folder name: {folder_name}")

    return float(match.group(1)), float(match.group(2))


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


def process_phase_folder(folder_path):

    input_path = folder_path / "res6.dat"
    A_acustic_pressure, phase = acustic_amplitude_and_phase_from_folder_name(folder_path.name)

    if not input_path.exists():
        return None

    full_data = read_puente_output(input_path)
    data, M_g, solution = solve_puente_instabilities(input_path)

    return {
        "A_acustic_pressure": A_acustic_pressure,
        "phase": phase,
        "initial_radius": full_data["radio"][0],
        "max_radius": np.nanmax(full_data["radio"]),
        "min_radius": np.nanmin(full_data["radio"]),
        "max_temperature": np.nanmax(full_data["temperatura"]),
        "max_mode_values": mode_maximums_after_time(data, solution, POST_TRANSIENT_TIME),
        "shape_instability_limits": instability_limits(data, solution, SHAPE_MODE_INDEXES),
        "rt_instability_limits": instability_limits(data, solution, RT_MODE_INDEXES),
        "success": solution.success,
    }


def solve_puente_phase_sweep():

    results_by_amplitude = {
        A_acustic_pressure: []
        for A_acustic_pressure in ACUSTIC_AMPLITUDES
    }
    skipped = 0

    for folder_path in sorted(INPUT_DIR.iterdir()):
        if not folder_path.is_dir():
            continue

        A_acustic_pressure, phase = acustic_amplitude_and_phase_from_folder_name(folder_path.name)

        if not np.any(np.isclose(A_acustic_pressure, ACUSTIC_AMPLITUDES)):
            continue

        result = process_phase_folder(folder_path)

        if result is None:
            skipped += 1
            print(f"skip: {folder_path.name} has no res6.dat")
            continue

        matching_amplitude = ACUSTIC_AMPLITUDES[np.argmin(np.abs(np.array(ACUSTIC_AMPLITUDES) - A_acustic_pressure))]
        results_by_amplitude[matching_amplitude].append(result)
        print(
            f"A = {A_acustic_pressure:.2f} atm, "
            f"phase = {phase:.2f} pi, "
            f"success = {result['success']}"
        )

    print(f"skipped: {skipped}")

    for A_acustic_pressure in results_by_amplitude:
        results_by_amplitude[A_acustic_pressure] = sorted(
            results_by_amplitude[A_acustic_pressure],
            key=lambda result: result["phase"],
        )

    return results_by_amplitude


def plot_results_for_amplitude(A_acustic_pressure, results):

    if len(results) == 0:
        return None, None

    phases = np.array([result["phase"] for result in results])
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

    amplitude_name = f"{A_acustic_pressure:.1f}".replace(".", "p")
    sweep_output_path = plot_puente_phase_sweep(
        phases,
        initial_radius,
        max_radius,
        min_radius,
        max_temperature,
        max_mode_values,
        output_path=OUTPUT_DIR / f"puente_phase_A_{amplitude_name}_atm_sweep.png",
    )
    instability_limits_output_path = plot_puente_phase_instability_limits(
        phases,
        shape_instability_limits,
        rt_instability_limits,
        output_path=OUTPUT_DIR / f"puente_phase_A_{amplitude_name}_atm_instability_limits.png",
    )

    return sweep_output_path, instability_limits_output_path


def main():

    results_by_amplitude = solve_puente_phase_sweep()

    for A_acustic_pressure, results in results_by_amplitude.items():
        sweep_output_path, instability_limits_output_path = plot_results_for_amplitude(
            A_acustic_pressure,
            results,
        )
        print(f"A = {A_acustic_pressure:.2f} atm, processed = {len(results)}")
        print(f"sweep figure: {sweep_output_path}")
        print(f"instability limits figure: {instability_limits_output_path}")


if __name__ == "__main__":
    main()
