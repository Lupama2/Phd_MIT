import csv
import json
import sys
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from bayes_opt import BayesianOptimization


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.main.parameters import AMP_LIMITS, TIME_LIMIT, factor_atm_to_pa
from src.main.sim_amplitude import DEFAULT_R_0, q_mode_maximums_after_time, solve_model
from src.main.sim_cycle import cycle_acustic_pressure_args
from src.utility.plot import plot_solution


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "bo_cycle"
BEST_PARAMS_PATH = OUTPUT_DIR / "best_params.json"
QUICK_OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "bo_cycle_quick"
QUICK_BEST_PARAMS_PATH = QUICK_OUTPUT_DIR / "best_params.json"

INIT_POINTS = int(3**4)
N_ITER = int(3**4)
QUICK_INIT_POINTS = 2
QUICK_N_ITER = 3
QUICK_TIME_LIMIT = 150e-6
RANDOM_STATE = 1
TARGET_WORST = 0
STABILITY_LIMIT = 1.0
TEMPERATURE_NORMALIZATION = 1e4
KHZ_TO_HZ = 1e3
FREQ_LIMITS_KHZ = (30, 120)
FIXED_A_1_ATM = 1.4
FIXED_F_1_KHZ = 30.0
PARAMETER_NAMES = ("A_1", "A_2", "A_3", "f_1", "f_2", "f_3")
STABLE_SEED_PARAMS = {
    "A_2": 0.1,
    "A_3": 0.1,
    "f_2": FREQ_LIMITS_KHZ[0],
    "f_3": FREQ_LIMITS_KHZ[0],
}


def build_bounds():

    amp_limits_atm = (
        0.0,
        AMP_LIMITS[1] / factor_atm_to_pa,
    )
    return {
        "A_2": amp_limits_atm,
        "A_3": amp_limits_atm,
        "f_2": FREQ_LIMITS_KHZ,
        "f_3": FREQ_LIMITS_KHZ,
    }


def params_to_arrays(params):

    amplitudes_atm = np.array([
        params.get("A_1", FIXED_A_1_ATM),
        params["A_2"],
        params["A_3"],
    ])
    #BO works in kHz for better numerical scale. The ODE model uses Hz.
    frequencies_kHz = np.array([
        params.get("f_1", FIXED_F_1_KHZ),
        params["f_2"],
        params["f_3"],
    ])
    frequencies = frequencies_kHz * KHZ_TO_HZ

    return amplitudes_atm, frequencies, frequencies_kHz


def objective_target(max_temperature, max_rt_instability, physical, stable):

    if stable:
        return max_temperature

    return TARGET_WORST


def evaluate_params(
    params,
    time_limit=TIME_LIMIT,
    post_transient_time=0.0,
    normalization_temperature=TEMPERATURE_NORMALIZATION,
):

    amplitudes_atm, frequencies, frequencies_kHz = params_to_arrays(params)
    acustic_pressure_args = cycle_acustic_pressure_args(amplitudes_atm, frequencies)

    try:
        solution = solve_model(
            acustic_pressure_args,
            R_0=DEFAULT_R_0,
            time_limit=time_limit
        )
    except Exception as exc:
        return {
            "target": TARGET_WORST,
            "normalized_temperature": np.nan,
            "max_temperature": np.nan,
            "min_radius": np.nan,
            "max_rt_instability": np.nan,
            "success": False,
            "physical": False,
            "stable": False,
            "message": str(exc),
        }

    min_radius = np.nanmin(solution.y[0])
    max_temperature = solution.max_temperature
    max_mode_values = q_mode_maximums_after_time(solution, post_transient_time)
    finite_mode_values = max_mode_values[np.isfinite(max_mode_values)]

    if finite_mode_values.size > 0:
        max_rt_instability = np.nanmax(finite_mode_values)
    else:
        max_rt_instability = np.inf

    success = bool(solution.success)
    physical = (
        success
        and np.isfinite(min_radius)
        and min_radius > 0.0
        and np.isfinite(max_temperature)
    )
    stable = (
        physical
        and np.isfinite(max_rt_instability)
        and max_rt_instability < STABILITY_LIMIT
    )
    normalized_temperature = max_temperature / normalization_temperature
    target = objective_target(max_temperature, max_rt_instability, physical, stable)

    return {
        "target": target,
        "normalized_temperature": normalized_temperature,
        "max_temperature": max_temperature,
        "min_radius": min_radius,
        "max_rt_instability": max_rt_instability,
        "success": success,
        "physical": physical,
        "stable": stable,
        "message": solution.message,
    }


def save_history(history, bounds, output_dir):

    output_dir.mkdir(parents=True, exist_ok=True)

    trace_path = output_dir / "bo_cycle_trace.csv"
    fieldnames = list(PARAMETER_NAMES) + [
        "target",
        "normalized_temperature",
        "max_temperature",
        "min_radius",
        "max_rt_instability",
        "success",
        "physical",
        "stable",
        "message",
    ]

    with trace_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in history:
            writer.writerow({key: row.get(key, np.nan) for key in fieldnames})

    return trace_path


def best_valid_entry(history):

    best_entry = None

    for entry in history:
        if not entry["stable"]:
            continue
        if best_entry is None or entry["max_temperature"] > best_entry["max_temperature"]:
            best_entry = entry

    return best_entry


def save_progress_plot(history, output_dir, init_points):

    output_dir.mkdir(parents=True, exist_ok=True)

    iteration = np.arange(1, len(history) + 1)
    observed = np.array([
        entry["max_temperature"] if entry["stable"] else np.nan
        for entry in history
    ])
    best_so_far = []
    running_best = np.nan

    for entry in history:
        if entry["stable"]:
            if np.isnan(running_best):
                running_best = entry["max_temperature"]
            else:
                running_best = max(running_best, entry["max_temperature"])
        best_so_far.append(running_best)

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.scatter(iteration, observed, label="R-T stable candidates")
    ax.plot(iteration, best_so_far, color="red", linewidth=2, label="Best R-T stable")
    ax.axvline(init_points, color="gray", linestyle=":", linewidth=1.2)
    ax.set_xlabel("Iteration")
    ax.set_ylabel(r"$T_{max}$ [K]")
    ax.legend()
    ax.grid(True)

    output_path = output_dir / "bo_cycle_progress.png"
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def save_best_result(best_entry, output_dir, best_params_path, time_limit):

    if best_entry is None:
        output_dir.mkdir(parents=True, exist_ok=True)
        no_best_data = {
            "objective": "maximize max_temperature with max |q_i/R| < 1 over the analyzed time window",
            "R_0": DEFAULT_R_0,
            "fixed_parameters": {
                "A_1": FIXED_A_1_ATM,
                "f_1": FIXED_F_1_KHZ,
            },
            "stable": False,
            "message": "No R-T stable solution was found.",
        }

        with best_params_path.open("w") as f:
            json.dump(no_best_data, f, indent=4)

        return None, best_params_path

    amplitudes_atm, frequencies, frequencies_kHz = params_to_arrays(best_entry)
    acustic_pressure_args = cycle_acustic_pressure_args(amplitudes_atm, frequencies)
    solution = solve_model(
        acustic_pressure_args,
        R_0=DEFAULT_R_0,
        time_limit=time_limit,
        rtol=1e-6,
        atol=1e-10,
    )

    output_path = plot_solution(
        solution,
        acustic_pressure_args,
        output_path=output_dir / "bo_cycle_best.png",
    )

    best_data = {
        "objective": "maximize max_temperature with max |q_i/R| < 1 over the analyzed time window",
        "R_0": DEFAULT_R_0,
        "fixed_parameters": {
            "A_1": FIXED_A_1_ATM,
            "f_1": FIXED_F_1_KHZ,
        },
        "target": float(best_entry["target"]),
        "physical": bool(best_entry["physical"]),
        "stable": bool(best_entry["stable"]),
        "max_temperature": float(best_entry["max_temperature"]),
        "min_radius": float(best_entry["min_radius"]),
        "max_rt_instability": float(best_entry["max_rt_instability"]),
        "amplitudes_atm": amplitudes_atm.tolist(),
        "amplitudes_pa": (amplitudes_atm * factor_atm_to_pa).tolist(),
        "frequencies_kHz": frequencies_kHz.tolist(),
        "frequencies_hz": frequencies.tolist(),
    }

    with best_params_path.open("w") as f:
        json.dump(best_data, f, indent=4)

    return output_path, best_params_path


def run_optimization(
    init_points=INIT_POINTS,
    n_iter=N_ITER,
    time_limit=TIME_LIMIT,
    post_transient_time=0.0,
    output_dir=OUTPUT_DIR,
    best_params_path=BEST_PARAMS_PATH,
):

    bounds = build_bounds()
    history = []

    def objective(A_2, A_3, f_2, f_3):
        params = {
            "A_1": FIXED_A_1_ATM,
            "A_2": A_2,
            "A_3": A_3,
            "f_1": FIXED_F_1_KHZ,
            "f_2": f_2,
            "f_3": f_3,
        }
        time_3_repetitions = 3 * (1/(params["f_1"]*1e3) + 1/(params["f_2"]*1e3) + 1/(params["f_3"]*1e3))

        result = evaluate_params(
            params,
            time_limit=time_3_repetitions,
            post_transient_time=post_transient_time,
        )
        history.append({**params, **result})
        return result["target"]

    optimizer = BayesianOptimization(
        f=objective,
        pbounds=bounds,
        random_state=RANDOM_STATE,
        verbose=2,
    )

    optimizer.probe(params=STABLE_SEED_PARAMS, lazy=True)
    optimizer.maximize(init_points=init_points, n_iter=n_iter)

    trace_path = save_history(history, bounds, output_dir)
    progress_path = save_progress_plot(history, output_dir, init_points + 1)
    best_entry = best_valid_entry(history)
    best_plot_path, best_params_path = save_best_result(
        best_entry,
        output_dir,
        best_params_path,
        time_limit,
    )

    print(f"trace: {trace_path}")
    print(f"progress figure: {progress_path}")
    print("objective: maximize Tmax [K] among R-T stable simulations")

    if best_entry is None:
        print("No R-T stable solution was found.")
    else:
        amplitudes_atm, frequencies, frequencies_kHz = params_to_arrays(best_entry)
        print(f"best max temperature: {best_entry['max_temperature']:.6e} K")
        print(f"best target: {best_entry['target']:.6e}")
        print(f"best max R-T instability: {best_entry['max_rt_instability']:.6e}")
        print(f"best amplitudes [atm]: {amplitudes_atm}")
        print(f"best frequencies [kHz]: {frequencies_kHz}")
        print(f"best frequencies [Hz]: {frequencies}")
        print(f"best figure: {best_plot_path}")
        print(f"best params: {best_params_path}")


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="Run a small BO smoke test.")
    args = parser.parse_args()

    if args.quick:
        run_optimization(
            init_points=QUICK_INIT_POINTS,
            n_iter=QUICK_N_ITER,
            time_limit=QUICK_TIME_LIMIT,
            post_transient_time=0.0,
            output_dir=QUICK_OUTPUT_DIR,
            best_params_path=QUICK_BEST_PARAMS_PATH,
        )
    else:
        run_optimization()


if __name__ == "__main__":
    main()
