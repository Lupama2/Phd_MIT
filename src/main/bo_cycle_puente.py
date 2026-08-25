import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from bayes_opt import BayesianOptimization


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PUENTE_ROOT = PROJECT_ROOT / "Phd_BO_Puente"
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))
if str(PUENTE_ROOT) not in sys.path:
    sys.path.append(str(PUENTE_ROOT))


from lib_phd_bo_puente.functions.fun_instability import cargo_file, instability_ratio, puente_instabilities
from lib_phd_bo_puente.utility.fun_process import pablito_executable
from src.main.parameters import AMP_LIMITS, FREQ_LIMITS, PATM, RHO_AGUA, S_SUP, VISCOSIDAD_K, factor_s_to_mus


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "bo_cycle_puente"
QUICK_OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "bo_cycle_puente_quick"
BEST_PARAMS_PATH = OUTPUT_DIR / "best_params.json"
QUICK_BEST_PARAMS_PATH = QUICK_OUTPUT_DIR / "best_params.json"

DEFAULT_R_0 = 3.46e-6
TIME_LIMIT = 150e-6
QUICK_TIME_LIMIT = 40e-6
NSAL_INTERVAL = 8
QUICK_NSAL_INTERVAL = 10
INIT_POINTS = 6
N_ITER = 20
QUICK_INIT_POINTS = 0
QUICK_N_ITER = 1
RANDOM_STATE = 1
TARGET_WORST = 0.0
TEMPERATURE_NORMALIZATION = 1e4

REFERENCE_PARAMS = {
    "A_1": 1.4,
    "A_2": 1.0,
    "A_3": 0.5,
    "f_1": FREQ_LIMITS[0],
    "f_2": FREQ_LIMITS[0],
    "f_3": FREQ_LIMITS[0],
}
STABLE_SEED_PARAMS = {
    "A_1": 0.1,
    "A_2": 0.1,
    "A_3": 0.1,
    "f_1": FREQ_LIMITS[0],
    "f_2": FREQ_LIMITS[0],
    "f_3": FREQ_LIMITS[0],
}


def puente_build_dir():

    puente_original_dir = PUENTE_ROOT / "lib_phd_bo_puente" / "puente_original"

    for build_name in ("build_mit", "build"):
        build_dir = puente_original_dir / build_name
        if (build_dir / "pablito.exe").exists() or (build_dir / "pablito").exists():
            return build_dir

    raise FileNotFoundError("pablito executable was not found. Build the Puente C++ model first.")


def build_bounds():

    amp_limits_atm = (
        AMP_LIMITS[0] / PATM,
        AMP_LIMITS[1] / PATM,
    )

    return {
        "A_1": amp_limits_atm,
        "A_2": amp_limits_atm,
        "A_3": amp_limits_atm,
        "f_1": FREQ_LIMITS,
        "f_2": FREQ_LIMITS,
        "f_3": FREQ_LIMITS,
    }


def params_to_arrays(params):

    amplitudes_atm = np.array([
        params["A_1"],
        params["A_2"],
        params["A_3"],
    ])
    frequencies = np.array([
        params["f_1"],
        params["f_2"],
        params["f_3"],
    ])

    return amplitudes_atm, frequencies


def cycle_control_parameters(params, time_limit, nsal_interval):

    amplitudes_atm, frequencies = params_to_arrays(params)
    amplitudes = amplitudes_atm * PATM

    return {
        "Vi": 0.0,
        "Ri": DEFAULT_R_0,
        "Amp_1": float(amplitudes[0]),
        "f_1": float(frequencies[0]),
        "Amp_list": amplitudes.tolist(),
        "f_list": frequencies.tolist(),
        "nh2o0": 0.0,
        "nar0": 1e10,
        "nh20": 1.0,
        "no20": 1.0,
        "tfin": float(time_limit),
        "nsal_interval": nsal_interval,
    }


def save_control_parameters(control_parameters, output_dir):

    output_dir.mkdir(parents=True, exist_ok=True)
    parameters_file = output_dir / "puente_control_parameters.json"

    with parameters_file.open("w") as f:
        json.dump(control_parameters, f, indent=4)

    return parameters_file


def execute_puente(parameters_file, output_dir):

    exe_path = pablito_executable(str(puente_build_dir()))

    return subprocess.run(
        [exe_path, str(parameters_file), str(output_dir), ""],
        check=True,
        capture_output=True,
        text=True,
    )


def run_puente_simulation(params, output_dir, time_limit, nsal_interval):

    output_dir = Path(output_dir)
    control_parameters = cycle_control_parameters(
        params,
        time_limit=time_limit,
        nsal_interval=nsal_interval,
    )
    parameters_file = save_control_parameters(control_parameters, output_dir)
    process = execute_puente(parameters_file, output_dir)
    instability_result = puente_instabilities(
        str(output_dir),
        VISCOSIDAD_K,
        S_SUP,
        RHO_AGUA,
    )

    return process, instability_result


def result_from_output(output_dir):

    data = cargo_file(output_dir / "res6.dat")
    rt_data = cargo_file(output_dir / "res11.dat")
    rt_ratios = instability_ratio(data, rt_data)
    max_rt_instability = np.nanmax(rt_ratios)
    max_temperature = np.nanmax(data["temperatura"])
    min_radius = np.nanmin(data["radio"])
    physical = (
        np.isfinite(max_temperature)
        and np.isfinite(min_radius)
        and min_radius > 0.0
    )
    stable = (
        physical
        and np.isfinite(max_rt_instability)
        and max_rt_instability < 1.0
    )
    normalized_temperature = max_temperature / TEMPERATURE_NORMALIZATION

    return {
        "target": normalized_temperature if stable else TARGET_WORST,
        "normalized_temperature": normalized_temperature,
        "max_temperature": max_temperature,
        "min_radius": min_radius,
        "max_rt_instability": max_rt_instability,
        "success": True,
        "physical": physical,
        "stable": stable,
    }


def evaluate_params(params, sim_dir, time_limit, nsal_interval):

    try:
        run_puente_simulation(
            params,
            sim_dir,
            time_limit=time_limit,
            nsal_interval=nsal_interval,
        )
        result = result_from_output(sim_dir)
        result["message"] = "ok"
    except Exception as exc:
        result = {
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

    result["sim_dir"] = str(sim_dir)

    return result


def plot_puente_solution(sim_dir, output_path):

    sim_dir = Path(sim_dir)
    data = cargo_file(sim_dir / "res6.dat")
    data_pressure = cargo_file(sim_dir / "res9.dat")
    rt_data = cargo_file(sim_dir / "res11.dat")
    rt_ratio_keys = [key for key in rt_data.keys() if key.startswith("I_")]

    t = data["tiempo"] * factor_s_to_mus
    t_pressure = data_pressure["tiempo"] * factor_s_to_mus
    t_rt = rt_data["tiempo"] * factor_s_to_mus

    fig, ax = plt.subplots(4, 1, figsize=(10, 8), sharex=True)

    ax[0].plot(t, data["radio"] * 1e6)
    ax[0].set_ylabel(r"R [$\mu$m]")
    ax[0].grid(True)

    ax[1].plot(t, data["temperatura"])
    ax[1].set_ylabel(f"T [K]\nTmax = {np.nanmax(data['temperatura']):.3g} K")
    ax[1].grid(True)

    for key in rt_ratio_keys:
        ax[2].plot(t_rt, np.maximum(np.abs(rt_data[key]), np.finfo(float).tiny), label=key)
    ax[2].axhline(1.0, color="black", linestyle="--", linewidth=1)
    ax[2].set_ylabel("|q_n/R|")
    ax[2].set_yscale("log")
    ax[2].legend()
    ax[2].grid(True, which="both")

    ax[3].plot(t_pressure, data_pressure["p_s"] / PATM)
    ax[3].set_ylabel("Presion acustica [atm]")
    ax[3].set_xlabel(r"Tiempo [$\mu$s]")
    ax[3].grid(True)

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def save_history(history, bounds, output_dir):

    output_dir.mkdir(parents=True, exist_ok=True)

    trace_path = output_dir / "bo_cycle_puente_trace.csv"
    fieldnames = list(bounds.keys()) + [
        "target",
        "normalized_temperature",
        "max_temperature",
        "min_radius",
        "max_rt_instability",
        "success",
        "physical",
        "stable",
        "sim_dir",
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


def save_progress_plot(history, output_dir, n_probe):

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
    ax.axvline(n_probe, color="gray", linestyle=":", linewidth=1.2)
    ax.set_xlabel("Iteration")
    ax.set_ylabel(r"$T_{max}$ [K]")
    ax.legend()
    ax.grid(True)

    output_path = output_dir / "bo_cycle_puente_progress.png"
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def save_best_result(best_entry, output_dir, best_params_path):

    if best_entry is None:
        return None, None

    amplitudes_atm, frequencies = params_to_arrays(best_entry)
    best_plot_path = plot_puente_solution(
        best_entry["sim_dir"],
        output_dir / "bo_cycle_puente_best.png",
    )

    best_data = {
        "R_0": DEFAULT_R_0,
        "target": float(best_entry["target"]),
        "physical": bool(best_entry["physical"]),
        "stable": bool(best_entry["stable"]),
        "max_temperature": float(best_entry["max_temperature"]),
        "min_radius": float(best_entry["min_radius"]),
        "max_rt_instability": float(best_entry["max_rt_instability"]),
        "amplitudes_atm": amplitudes_atm.tolist(),
        "amplitudes_pa": (amplitudes_atm * PATM).tolist(),
        "frequencies": frequencies.tolist(),
        "sim_dir": best_entry["sim_dir"],
    }

    with best_params_path.open("w") as f:
        json.dump(best_data, f, indent=4)

    return best_plot_path, best_params_path


def run_optimization(
    init_points=INIT_POINTS,
    n_iter=N_ITER,
    time_limit=TIME_LIMIT,
    nsal_interval=NSAL_INTERVAL,
    output_dir=OUTPUT_DIR,
    best_params_path=BEST_PARAMS_PATH,
):

    bounds = build_bounds()
    history = []
    evaluations_dir = output_dir / "evaluations"
    evaluation_count = 0

    def objective(A_1, A_2, A_3, f_1, f_2, f_3):
        nonlocal evaluation_count

        params = {
            "A_1": A_1,
            "A_2": A_2,
            "A_3": A_3,
            "f_1": f_1,
            "f_2": f_2,
            "f_3": f_3,
        }
        evaluation_count += 1
        sim_dir = evaluations_dir / f"eval_{evaluation_count:03d}"
        result = evaluate_params(
            params,
            sim_dir,
            time_limit=time_limit,
            nsal_interval=nsal_interval,
        )
        history.append({**params, **result})

        print(
            f"eval {evaluation_count}: "
            f"Tmax = {result['max_temperature']:.6e} K, "
            f"max R-T = {result['max_rt_instability']:.6e}, "
            f"stable = {result['stable']}"
        )

        return result["target"]

    optimizer = BayesianOptimization(
        f=objective,
        pbounds=bounds,
        random_state=RANDOM_STATE,
        verbose=2,
    )

    optimizer.probe(params=REFERENCE_PARAMS, lazy=True)
    optimizer.probe(params=STABLE_SEED_PARAMS, lazy=True)
    optimizer.maximize(init_points=init_points, n_iter=n_iter)

    trace_path = save_history(history, bounds, output_dir)
    progress_path = save_progress_plot(history, output_dir, n_probe=2)
    best_entry = best_valid_entry(history)
    best_plot_path, best_params_path = save_best_result(
        best_entry,
        output_dir,
        best_params_path,
    )

    print(f"trace: {trace_path}")
    print(f"progress figure: {progress_path}")

    if best_entry is None:
        print("No R-T stable solution was found.")
    else:
        amplitudes_atm, frequencies = params_to_arrays(best_entry)
        print(f"best max temperature: {best_entry['max_temperature']:.6e} K")
        print(f"best normalized target: {best_entry['target']:.6e}")
        print(f"best max R-T instability: {best_entry['max_rt_instability']:.6e}")
        print(f"best amplitudes [atm]: {amplitudes_atm}")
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
            nsal_interval=QUICK_NSAL_INTERVAL,
            output_dir=QUICK_OUTPUT_DIR,
            best_params_path=QUICK_BEST_PARAMS_PATH,
        )
    else:
        run_optimization()


if __name__ == "__main__":
    main()
