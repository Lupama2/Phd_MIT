import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from bayes_opt import BayesianOptimization


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.lib.fun_pressure import acustic_pressure_from_args
from src.main.parameters import AMP_LIMITS, FREQ_LIMITS, TIME_LIMIT, factor_atm_to_pa, factor_s_to_mus
from src.main.sim_amplitude import DEFAULT_R_0, q_mode_maximums_after_time, solve_model
from src.utility.plot import plot_solution


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_cycle_harmonics"
QUICK_OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_cycle_harmonics_quick"
BEST_HARMONICS_PATH = OUTPUT_DIR / "best_harmonics.json"
QUICK_BEST_HARMONICS_PATH = QUICK_OUTPUT_DIR / "best_harmonics.json"

N_HARMONICS = 3
FIRST_CYCLE_FREQUENCY = FREQ_LIMITS[0]
A_2_ATM = 0.1
F_2 = 30e3
A_3_ATM = 0.1
F_3 = 30e3

HARMONIC_COEFFICIENT_LIMIT_ATM = AMP_LIMITS[1] / factor_atm_to_pa
FIRST_CYCLE_PRESSURE_LIMIT_ATM = AMP_LIMITS[1] / factor_atm_to_pa
PRESSURE_LIMIT_TOLERANCE_ATM = 1e-6
PRESSURE_SAMPLES_PER_HARMONIC = 500
INIT_POINTS = 8
N_ITER = 25
QUICK_INIT_POINTS = 2
QUICK_N_ITER = 3
RANDOM_STATE = 2
TARGET_WORST = 0.0
STABILITY_LIMIT = 1.0
TEMPERATURE_NORMALIZATION = 1e4
POST_TRANSIENT_TIME = 0.0


def sinusoidal_cycle_parameters():

    return np.array([A_2_ATM, A_3_ATM]), np.array([F_2, F_3])


def pressure_period(first_cycle_frequency=FIRST_CYCLE_FREQUENCY, cycle_frequencies=None):

    if cycle_frequencies is None:
        _, cycle_frequencies = sinusoidal_cycle_parameters()

    return 1.0 / first_cycle_frequency + np.sum(1.0 / np.asarray(cycle_frequencies))


def harmonic_parameter_names(n_harmonics=N_HARMONICS):

    parameter_names = []

    for i in range(n_harmonics):
        parameter_names.extend((f"sin_{i + 1}", f"cos_{i + 1}"))

    return tuple(parameter_names)


def build_bounds(n_harmonics=N_HARMONICS):

    return {
        parameter_name: (-HARMONIC_COEFFICIENT_LIMIT_ATM, HARMONIC_COEFFICIENT_LIMIT_ATM)
        for parameter_name in harmonic_parameter_names(n_harmonics)
    }


def params_to_harmonics(params, n_harmonics=N_HARMONICS):

    harmonics_atm = np.zeros((n_harmonics, 2))

    for i in range(n_harmonics):
        harmonics_atm[i, 0] = params[f"sin_{i + 1}"]
        harmonics_atm[i, 1] = params[f"cos_{i + 1}"]

    harmonics = harmonics_atm * factor_atm_to_pa

    return harmonics, harmonics_atm


def harmonic_cycle_sequence_args(
    cycle_amplitudes_atm,
    cycle_frequencies,
    harmonics,
    first_cycle_frequency=FIRST_CYCLE_FREQUENCY,
):

    return {
        "type": "harmonic_cycle_sequence",
        "first_cycle_frequency": first_cycle_frequency,
        "cycle_amplitudes": np.asarray(cycle_amplitudes_atm, dtype=float) * factor_atm_to_pa,
        "cycle_frequencies": np.asarray(cycle_frequencies, dtype=float),
        "harmonics": harmonics,
    }


def first_cycle_pressure_stats(first_cycle_frequency, harmonics):

    n_pressure_samples = max(
        1000,
        PRESSURE_SAMPLES_PER_HARMONIC * max(1, harmonics.shape[0]),
    )
    acustic_pressure_args = harmonic_cycle_sequence_args(
        np.zeros(2),
        np.array([F_2, F_3]),
        harmonics,
        first_cycle_frequency=first_cycle_frequency,
    )
    first_cycle_time = np.linspace(0.0, 1.0 / first_cycle_frequency, n_pressure_samples)
    first_cycle_pressure = (
        acustic_pressure_from_args(first_cycle_time, acustic_pressure_args)
        / factor_atm_to_pa
    )
    max_abs_pressure = np.nanmax(np.abs(first_cycle_pressure))
    bounded = max_abs_pressure <= FIRST_CYCLE_PRESSURE_LIMIT_ATM + PRESSURE_LIMIT_TOLERANCE_ATM

    return {
        "max_first_cycle_pressure_atm": np.nanmax(first_cycle_pressure),
        "min_first_cycle_pressure_atm": np.nanmin(first_cycle_pressure),
        "max_abs_first_cycle_pressure_atm": max_abs_pressure,
        "bounded_first_cycle_pressure": bounded,
    }


def objective_target(max_temperature, max_rt_instability, physical, stable):

    if stable:
        return max_temperature

    return TARGET_WORST


def evaluate_harmonics(
    params,
    cycle_amplitudes_atm,
    cycle_frequencies,
    first_cycle_frequency=FIRST_CYCLE_FREQUENCY,
    n_harmonics=N_HARMONICS,
    time_limit=TIME_LIMIT,
    post_transient_time=POST_TRANSIENT_TIME,
    normalization_temperature=TEMPERATURE_NORMALIZATION,
):

    harmonics, _ = params_to_harmonics(params, n_harmonics=n_harmonics)
    pressure_stats = first_cycle_pressure_stats(first_cycle_frequency, harmonics)

    if not pressure_stats["bounded_first_cycle_pressure"]:
        return {
            "target": TARGET_WORST,
            "normalized_temperature": np.nan,
            "max_temperature": np.nan,
            "min_radius": np.nan,
            "max_rt_instability": np.nan,
            "success": False,
            "physical": False,
            "stable": False,
            "message": "First-cycle pressure exceeds the absolute pressure limit.",
            **pressure_stats,
        }

    acustic_pressure_args = harmonic_cycle_sequence_args(
        cycle_amplitudes_atm,
        cycle_frequencies,
        harmonics,
        first_cycle_frequency=first_cycle_frequency,
    )

    try:
        solution = solve_model(
            acustic_pressure_args,
            R_0=DEFAULT_R_0,
            time_limit=time_limit,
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
            **pressure_stats,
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
        pressure_stats["bounded_first_cycle_pressure"]
        and physical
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
        **pressure_stats,
    }


def save_history(history, parameter_names, output_dir):

    output_dir.mkdir(parents=True, exist_ok=True)

    trace_path = output_dir / "bo_harmonics_trace.csv"
    fieldnames = list(parameter_names) + [
        "target",
        "normalized_temperature",
        "max_temperature",
        "min_radius",
        "max_rt_instability",
        "max_first_cycle_pressure_atm",
        "min_first_cycle_pressure_atm",
        "max_abs_first_cycle_pressure_atm",
        "bounded_first_cycle_pressure",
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

    output_path = output_dir / "bo_harmonics_progress.png"
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def save_first_cycle_pressure_plot(first_cycle_frequency, harmonics, output_dir):

    output_dir.mkdir(parents=True, exist_ok=True)

    n_pressure_samples = max(
        1000,
        PRESSURE_SAMPLES_PER_HARMONIC * max(1, harmonics.shape[0]),
    )
    acustic_pressure_args = harmonic_cycle_sequence_args(
        np.zeros(2),
        np.array([F_2, F_3]),
        harmonics,
        first_cycle_frequency=first_cycle_frequency,
    )
    first_cycle_time = np.linspace(0.0, 1.0 / first_cycle_frequency, n_pressure_samples)
    first_cycle_pressure = (
        acustic_pressure_from_args(first_cycle_time, acustic_pressure_args)
        / factor_atm_to_pa
    )

    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(first_cycle_time * factor_s_to_mus, first_cycle_pressure)
    ax.axhline(FIRST_CYCLE_PRESSURE_LIMIT_ATM, color="red", linewidth=1, linestyle="--")
    ax.axhline(-FIRST_CYCLE_PRESSURE_LIMIT_ATM, color="red", linewidth=1, linestyle="--")
    ax.set_xlabel(r"Tiempo [$\mu$s]")
    ax.set_ylabel("Presion acustica [atm]")
    ax.grid(True)

    output_path = output_dir / "best_first_cycle_pressure.png"
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def fixed_pressure_data(cycle_amplitudes_atm, cycle_frequencies, first_cycle_frequency):

    return {
        "first_cycle_frequency_hz": float(first_cycle_frequency),
        "first_cycle_frequency_kHz": float(first_cycle_frequency / 1e3),
        "sinusoidal_cycle_amplitudes_atm": cycle_amplitudes_atm.tolist(),
        "sinusoidal_cycle_amplitudes_pa": (cycle_amplitudes_atm * factor_atm_to_pa).tolist(),
        "sinusoidal_cycle_frequencies_hz": cycle_frequencies.tolist(),
        "sinusoidal_cycle_frequencies_kHz": (cycle_frequencies / 1e3).tolist(),
    }


def save_no_best(
    best_harmonics_path,
    n_harmonics,
    cycle_amplitudes_atm,
    cycle_frequencies,
    first_cycle_frequency,
):

    best_harmonics_path.parent.mkdir(parents=True, exist_ok=True)
    no_best_data = {
        "objective": "maximize max_temperature with max |q_i/R| < 1 and |p_1(t)| <= 1.4 atm",
        "R_0": DEFAULT_R_0,
        "N_HARMONICS": n_harmonics,
        "harmonic_coefficient_limit_atm": HARMONIC_COEFFICIENT_LIMIT_ATM,
        "first_cycle_pressure_limit_atm": FIRST_CYCLE_PRESSURE_LIMIT_ATM,
        **fixed_pressure_data(cycle_amplitudes_atm, cycle_frequencies, first_cycle_frequency),
        "stable": False,
        "message": "No R-T stable bounded harmonic solution was found.",
    }

    with best_harmonics_path.open("w") as f:
        json.dump(no_best_data, f, indent=4)

    return best_harmonics_path


def save_best_result(
    best_entry,
    parameter_names,
    cycle_amplitudes_atm,
    cycle_frequencies,
    first_cycle_frequency,
    n_harmonics,
    output_dir,
    best_harmonics_path,
    time_limit,
):

    if best_entry is None:
        save_no_best(
            best_harmonics_path,
            n_harmonics,
            cycle_amplitudes_atm,
            cycle_frequencies,
            first_cycle_frequency,
        )
        return None, None, best_harmonics_path

    params = {parameter_name: best_entry[parameter_name] for parameter_name in parameter_names}
    harmonics, harmonics_atm = params_to_harmonics(params, n_harmonics=n_harmonics)
    acustic_pressure_args = harmonic_cycle_sequence_args(
        cycle_amplitudes_atm,
        cycle_frequencies,
        harmonics,
        first_cycle_frequency=first_cycle_frequency,
    )
    solution = solve_model(
        acustic_pressure_args,
        R_0=DEFAULT_R_0,
        time_limit=time_limit,
        rtol=1e-6,
        atol=1e-10,
    )

    evolution_path = plot_solution(
        solution,
        acustic_pressure_args,
        output_path=output_dir / "bo_harmonics_best.png",
    )
    pressure_path = save_first_cycle_pressure_plot(
        first_cycle_frequency,
        harmonics,
        output_dir,
    )
    best_data = {
        "objective": "maximize max_temperature with max |q_i/R| < 1 and |p_1(t)| <= 1.4 atm",
        "R_0": DEFAULT_R_0,
        "N_HARMONICS": n_harmonics,
        "harmonic_coefficient_limit_atm": HARMONIC_COEFFICIENT_LIMIT_ATM,
        "first_cycle_pressure_limit_atm": FIRST_CYCLE_PRESSURE_LIMIT_ATM,
        "target": float(best_entry["target"]),
        "normalized_temperature": float(best_entry["normalized_temperature"]),
        "physical": bool(best_entry["physical"]),
        "stable": bool(best_entry["stable"]),
        "max_temperature": float(best_entry["max_temperature"]),
        "min_radius": float(best_entry["min_radius"]),
        "max_rt_instability": float(best_entry["max_rt_instability"]),
        "max_first_cycle_pressure_atm": float(best_entry["max_first_cycle_pressure_atm"]),
        "min_first_cycle_pressure_atm": float(best_entry["min_first_cycle_pressure_atm"]),
        "max_abs_first_cycle_pressure_atm": float(best_entry["max_abs_first_cycle_pressure_atm"]),
        "bounded_first_cycle_pressure": bool(best_entry["bounded_first_cycle_pressure"]),
        **fixed_pressure_data(cycle_amplitudes_atm, cycle_frequencies, first_cycle_frequency),
        "harmonics_atm": harmonics_atm.tolist(),
        "harmonics_pa": harmonics.tolist(),
        "parameters": params,
    }

    with best_harmonics_path.open("w") as f:
        json.dump(best_data, f, indent=4)

    return evolution_path, pressure_path, best_harmonics_path


def run_optimization(
    cycle_amplitudes_atm,
    cycle_frequencies,
    first_cycle_frequency=FIRST_CYCLE_FREQUENCY,
    n_harmonics=N_HARMONICS,
    init_points=INIT_POINTS,
    n_iter=N_ITER,
    time_limit=TIME_LIMIT,
    post_transient_time=POST_TRANSIENT_TIME,
    output_dir=OUTPUT_DIR,
    best_harmonics_path=BEST_HARMONICS_PATH,
):

    parameter_names = harmonic_parameter_names(n_harmonics)
    bounds = build_bounds(n_harmonics)
    history = []

    def objective(**params):
        result = evaluate_harmonics(
            params,
            cycle_amplitudes_atm,
            cycle_frequencies,
            first_cycle_frequency=first_cycle_frequency,
            n_harmonics=n_harmonics,
            time_limit=time_limit,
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

    optimizer.probe(
        params={parameter_name: 0.0 for parameter_name in parameter_names},
        lazy=True,
    )
    optimizer.maximize(init_points=init_points, n_iter=n_iter)

    trace_path = save_history(history, parameter_names, output_dir)
    progress_path = save_progress_plot(history, output_dir, init_points + 1)
    best_entry = best_valid_entry(history)
    evolution_path, pressure_path, best_harmonics_path = save_best_result(
        best_entry,
        parameter_names,
        cycle_amplitudes_atm,
        cycle_frequencies,
        first_cycle_frequency,
        n_harmonics,
        output_dir,
        best_harmonics_path,
        time_limit,
    )

    print(f"trace: {trace_path}")
    print(f"progress figure: {progress_path}")
    print("objective: maximize Tmax [K] among R-T stable bounded harmonic first cycles")

    if best_entry is None:
        print("No R-T stable bounded harmonic solution was found.")
        print(f"best harmonics: {best_harmonics_path}")
    else:
        params = {parameter_name: best_entry[parameter_name] for parameter_name in parameter_names}
        _, harmonics_atm = params_to_harmonics(params, n_harmonics=n_harmonics)
        print(f"best max temperature: {best_entry['max_temperature']:.6e} K")
        print(f"best target: {best_entry['target']:.6e}")
        print(f"best max R-T instability: {best_entry['max_rt_instability']:.6e}")
        print(f"best max first-cycle |pressure|: {best_entry['max_abs_first_cycle_pressure_atm']:.6e} atm")
        print(f"best harmonics [atm]: {harmonics_atm}")
        print(f"best evolution figure: {evolution_path}")
        print(f"best first-cycle pressure figure: {pressure_path}")
        print(f"best harmonics: {best_harmonics_path}")


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="Run a small BO smoke test.")
    parser.add_argument(
        "--n-harmonics",
        type=int,
        default=N_HARMONICS,
        help="Number of sine/cosine harmonics to optimize.",
    )
    args = parser.parse_args()

    cycle_amplitudes_atm, cycle_frequencies = sinusoidal_cycle_parameters()

    if args.quick:
        output_dir = QUICK_OUTPUT_DIR
        best_harmonics_path = QUICK_BEST_HARMONICS_PATH
        init_points = QUICK_INIT_POINTS
        n_iter = QUICK_N_ITER
        time_limit = pressure_period(FIRST_CYCLE_FREQUENCY, cycle_frequencies)
    else:
        output_dir = OUTPUT_DIR
        best_harmonics_path = BEST_HARMONICS_PATH
        init_points = INIT_POINTS
        n_iter = N_ITER
        time_limit = TIME_LIMIT

    run_optimization(
        cycle_amplitudes_atm,
        cycle_frequencies,
        first_cycle_frequency=FIRST_CYCLE_FREQUENCY,
        n_harmonics=args.n_harmonics,
        init_points=init_points,
        n_iter=n_iter,
        time_limit=time_limit,
        output_dir=output_dir,
        best_harmonics_path=best_harmonics_path,
    )


if __name__ == "__main__":
    main()
