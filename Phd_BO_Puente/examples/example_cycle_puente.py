import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PUENTE_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))
if str(PUENTE_ROOT) not in sys.path:
    sys.path.append(str(PUENTE_ROOT))


from lib_phd_bo_puente.functions.fun_evolution import evolution
from lib_phd_bo_puente.functions.fun_instability import cargo_file, instability_ratio, puente_instabilities
from src.main.parameters import PATM, RHO_AGUA, S_SUP, VISCOSIDAD_K, factor_s_to_mus


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "puente_cycle"
CYCLE_AMPLITUDES_ATM = (1.4, 1.0, 0.5)
CYCLE_FREQUENCIES = (30e3, 15e3, 20e3)
DEFAULT_R_0 = 3.46e-6
DEFAULT_NSAL_INTERVAL = 5


def puente_build_dir():

    puente_original_dir = PUENTE_ROOT / "lib_phd_bo_puente" / "puente_original"

    for build_name in ("build_mit", "build"):
        build_dir = puente_original_dir / build_name
        if (build_dir / "pablito.exe").exists() or (build_dir / "pablito").exists():
            return build_dir

    raise FileNotFoundError("pablito executable was not found. Build the Puente C++ model first.")


def cycle_period(frequencies=CYCLE_FREQUENCIES):

    return np.sum(1.0 / np.asarray(frequencies, dtype=float))


def cycle_control_parameters(
    amplitudes_atm=CYCLE_AMPLITUDES_ATM,
    frequencies=CYCLE_FREQUENCIES,
    R_0=DEFAULT_R_0,
    time_limit=None,
    nsal_interval=DEFAULT_NSAL_INTERVAL,
):

    amplitudes = np.asarray(amplitudes_atm, dtype=float) * PATM
    frequencies = np.asarray(frequencies, dtype=float)

    return {
        "Vi": 0.0,
        "Ri": R_0,
        "Amp_1": float(amplitudes[0]),
        "f_1": float(frequencies[0]),
        "Amp_list": amplitudes.tolist(),
        "f_list": frequencies.tolist(),
        "nh2o0": 0.0,
        "nar0": 1e10,
        "nh20": 1.0,
        "no20": 1.0,
        "tfin": float(cycle_period(frequencies) if time_limit is None else time_limit),
        "nsal_interval": nsal_interval,
    }


def save_control_parameters(control_parameters, output_dir):

    output_dir.mkdir(parents=True, exist_ok=True)
    parameters_file = output_dir / "puente_cycle_control_parameters.json"

    with parameters_file.open("w") as f:
        json.dump(control_parameters, f, indent=4)

    return parameters_file


def plot_cycle_result(output_dir):

    data = cargo_file(output_dir / "res6.dat")
    data_pressure = cargo_file(output_dir / "res9.dat")
    shape_data = cargo_file(output_dir / "res10.dat")
    rt_data = cargo_file(output_dir / "res11.dat")

    t = data["tiempo"] * factor_s_to_mus
    t_pressure = data_pressure["tiempo"] * factor_s_to_mus
    t_shape = shape_data["tiempo"] * factor_s_to_mus
    t_rt = rt_data["tiempo"] * factor_s_to_mus
    shape_ratios = instability_ratio(data, shape_data)
    rt_ratios = instability_ratio(data, rt_data)

    fig, ax = plt.subplots(5, 1, figsize=(10, 10), sharex=True)

    ax[0].plot(t, data["radio"] * 1e6)
    ax[0].set_ylabel(r"R [$\mu$m]")
    ax[0].grid(True)

    max_temperature = np.nanmax(data["temperatura"])
    ax[1].plot(t, data["temperatura"])
    ax[1].set_ylabel(f"T [K]\nTmax = {max_temperature:.3g} K")
    ax[1].grid(True)

    for i, key in enumerate([key for key in shape_data.keys() if key.startswith("I_")]):
        ax[2].plot(t_shape, np.maximum(np.abs(shape_data[key]), np.finfo(float).tiny), label=key)
    ax[2].axhline(1.0, color="black", linestyle="--", linewidth=1)
    ax[2].set_ylabel("|a_n/R|")
    ax[2].set_yscale("log")
    ax[2].legend()
    ax[2].grid(True, which="both")

    for i, key in enumerate([key for key in rt_data.keys() if key.startswith("I_")]):
        ax[3].plot(t_rt, np.maximum(np.abs(rt_data[key]), np.finfo(float).tiny), label=key)
    ax[3].axhline(1.0, color="black", linestyle="--", linewidth=1)
    ax[3].set_ylabel("|q_n/R|")
    ax[3].set_yscale("log")
    ax[3].legend()
    ax[3].grid(True, which="both")

    ax[4].plot(t_pressure, data_pressure["p_s"] / PATM)
    ax[4].set_ylabel("Presion acustica [atm]")
    ax[4].set_xlabel(r"Tiempo [$\mu$s]")
    ax[4].grid(True)

    output_path = output_dir / "puente_cycle_evolution.png"
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path, shape_ratios, rt_ratios


def run_cycle_puente(output_dir=OUTPUT_DIR, time_limit=None, nsal_interval=DEFAULT_NSAL_INTERVAL):

    output_dir = Path(output_dir)
    control_parameters = cycle_control_parameters(
        time_limit=time_limit,
        nsal_interval=nsal_interval,
    )
    parameters_file = save_control_parameters(control_parameters, output_dir)

    evolution(
        str(puente_build_dir()),
        str(parameters_file),
        str(output_dir),
    )
    instability_result = puente_instabilities(
        str(output_dir),
        VISCOSIDAD_K,
        S_SUP,
        RHO_AGUA,
    )
    figure_path, shape_ratios, rt_ratios = plot_cycle_result(output_dir)

    data = cargo_file(output_dir / "res6.dat")
    metrics = {
        "max_temperature": float(np.nanmax(data["temperatura"])),
        "min_radius": float(np.nanmin(data["radio"])),
        "max_shape_instability": float(np.nanmax(shape_ratios)),
        "max_rt_instability": float(np.nanmax(rt_ratios)),
        "rt_stable": bool(np.nanmax(rt_ratios) < 1.0),
        "figure": str(figure_path),
        "shape_file": instability_result["shape_file"],
        "rt_file": instability_result["rt_file"],
    }

    metrics_path = output_dir / "puente_cycle_metrics.json"
    with metrics_path.open("w") as f:
        json.dump(metrics, f, indent=4)

    return metrics, metrics_path


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--time-limit", type=float, default=None, help="Simulation time in seconds.")
    parser.add_argument("--nsal-interval", type=int, default=DEFAULT_NSAL_INTERVAL)
    args = parser.parse_args()

    metrics, metrics_path = run_cycle_puente(
        time_limit=args.time_limit,
        nsal_interval=args.nsal_interval,
    )

    print(f"max temperature: {metrics['max_temperature']:.6e} K")
    print(f"min radius: {metrics['min_radius']:.6e} m")
    print(f"max R-T instability: {metrics['max_rt_instability']:.6e}")
    print(f"R-T stable: {metrics['rt_stable']}")
    print(f"figure: {metrics['figure']}")
    print(f"metrics: {metrics_path}")


if __name__ == "__main__":
    main()
