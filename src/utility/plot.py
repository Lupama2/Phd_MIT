from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


from src.lib.fun_pressure import acustic_pressure_from_args
from src.main.parameters import A_modes, Q_modes, factor_atm_to_pa, factor_s_to_mus


PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs"
OUTPUT_PATH = OUTPUT_DIR / "model_evolution.png"
SWEEP_OUTPUT_PATH = OUTPUT_DIR / "acustic_pressure_sweep.png"
factor_m_to_mum = 1e6


def positive_values(y):

    return np.maximum(np.asarray(y), np.finfo(float).tiny)


def plot_solution(solution, acustic_pressure_args, output_path=OUTPUT_PATH):
    '''
    Grafica R, temperatura, |a_n/R|, |q_n/R| y la presion acustica en una unica figura.
    '''

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    t = solution.t * factor_s_to_mus
    R = solution.y[0]
    temperature_values = getattr(solution, "temperature", None)
    has_temperature = temperature_values is not None

    if has_temperature:
        temperature_values = np.asarray(temperature_values)
        if temperature_values.shape != solution.t.shape:
            raise ValueError("solution.temperature must have the same shape as solution.t.")

    p_acustic = acustic_pressure_from_args(solution.t, acustic_pressure_args) / factor_atm_to_pa

    if hasattr(solution, "mode_info"):
        shape_modes = [
            (positive_values(np.abs(solution.y[mode["index"]] / R)), f"|{mode['name']}/R|")
            for mode in solution.mode_info["shape"]
        ]
        q_modes = [
            (positive_values(np.abs(solution.y[mode["index"]] / R)), f"|{mode['name']}/R|")
            for mode in solution.mode_info["rt"]
        ]
    else:
        shape_modes = [
            (positive_values(np.abs(solution.y[2 + 2 * mode_index] / R)), f"|a_{mode}/R|")
            for mode_index, mode in enumerate(A_modes)
            if 2 + 2 * mode_index < solution.y.shape[0]
        ]
        q_start = 2 + 2 * len(A_modes)
        q_modes = [
            (positive_values(np.abs(solution.y[q_start + 2 * mode_index] / R)), f"|q_{mode}/R|")
            for mode_index, mode in enumerate(Q_modes)
            if q_start + 2 * mode_index < solution.y.shape[0]
        ]

    n_axes = 5 if has_temperature else 4
    fig, axes = plt.subplots(n_axes, 1, figsize=(10, 2.5 * n_axes), sharex=True)
    axes = axes.flatten()

    ax_index = 0

    axes[ax_index].plot(t, R * factor_m_to_mum)
    axes[ax_index].set_ylabel(r"R [$\mu$m]")
    axes[ax_index].grid(True)
    ax_index += 1

    if has_temperature:
        max_temperature = getattr(solution, "max_temperature", None)
        if max_temperature is None:
            max_temperature = np.nanmax(temperature_values)
        axes[ax_index].plot(t, temperature_values)
        axes[ax_index].set_ylabel(f"T [K]\nTmax = {max_temperature:.3g} K")
        axes[ax_index].grid(True)
        ax_index += 1

    shape_ax = axes[ax_index]
    for y, label in shape_modes:
        shape_ax.plot(t, y, label=label)
    #Plot y = 1
    shape_ax.axhline(1.0, color="black", linewidth=1, linestyle="--")
    shape_ax.set_ylabel("|a_n/R|")
    shape_ax.set_yscale("log")
    shape_ax.legend()
    shape_ax.grid(True, which="both")
    ax_index += 1

    rt_ax = axes[ax_index]
    for y, label in q_modes:
        rt_ax.plot(t, y, label=label)
    #Plot y = 1
    rt_ax.axhline(1.0, color="black", linewidth=1, linestyle="--")
    rt_ax.set_ylabel("|q_n/R|")
    rt_ax.set_yscale("log")
    rt_ax.legend()
    rt_ax.grid(True, which="both")
    ax_index += 1

    axes[ax_index].plot(t, p_acustic)
    axes[ax_index].set_ylabel("Presion acustica [atm]")
    axes[ax_index].grid(True)

    axes[-1].set_xlabel(r"Tiempo [$\mu$s]")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def plot_mode_threshold(ax, x, y, ylabel):

    y = np.asarray(y)
    y_plot = np.where(y > 1.0, 1.0, y)
    y_plot = np.maximum(y_plot, np.finfo(float).tiny)
    finite_y_plot = y_plot[np.isfinite(y_plot)]

    stable = np.isfinite(y) & (y <= 1.0)
    unstable = np.isfinite(y) & (y > 1.0)

    ax.scatter(x[stable], y_plot[stable], color="green", s=25)
    ax.scatter(x[unstable], y_plot[unstable], color="red", s=25)
    ax.axhline(1.0, color="red", linewidth=1, linestyle="--")
    ax.set_ylabel(ylabel)
    ax.set_yscale("log")
    if finite_y_plot.size > 0:
        ax.set_ylim(
            bottom=min(np.nanmin(finite_y_plot) * 0.5, 0.5),
            top=2.0,
        )
    ax.grid(True, which="both")


def plot_acustic_pressure_sweep(
    acustic_pressure_amplitudes,
    min_radius,
    max_temperature,
    max_mode_values,
    output_path=SWEEP_OUTPUT_PATH,
):
    '''
    Grafica R_min, T_max y maximos de inestabilidades en funcion de la amplitud acustica.
    '''

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    x = acustic_pressure_amplitudes / factor_atm_to_pa
    mode_names = list(max_mode_values.keys())

    fig, axes = plt.subplots(len(mode_names) + 2, 1, figsize=(10, 2 * (len(mode_names) + 2)), sharex=True)
    axes = axes.flatten()

    axes[0].plot(x, min_radius * factor_m_to_mum, marker="o")
    axes[0].set_ylabel(r"$R_{min}$ [$\mu$m]")
    axes[0].grid(True)

    axes[1].plot(x, max_temperature, marker="o")
    axes[1].set_ylabel(r"$T_{max}$ [K]")
    axes[1].grid(True)

    for ax, mode_name in zip(axes[2:], mode_names):
        plot_mode_threshold(
            ax,
            x,
            max_mode_values[mode_name],
            f"max |{mode_name}/R|",
        )

    axes[-1].set_xlabel("Amplitud acustica [atm]")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def plot_R_0_sweep(
    R_0_values,
    min_radius,
    max_temperature,
    max_mode_values,
    output_path=OUTPUT_DIR / "R_0_sweep.png",
):
    '''
    Grafica R_min, T_max y maximos de inestabilidades en funcion de R_0.
    '''

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    x = R_0_values * factor_m_to_mum
    mode_names = list(max_mode_values.keys())

    fig, axes = plt.subplots(len(mode_names) + 2, 1, figsize=(10, 2 * (len(mode_names) + 2)), sharex=True)
    axes = axes.flatten()

    axes[0].plot(x, min_radius * factor_m_to_mum, marker="o")
    axes[0].set_ylabel(r"$R_{min}$ [$\mu$m]")
    axes[0].grid(True)

    axes[1].plot(x, max_temperature, marker="o")
    axes[1].set_ylabel(r"$T_{max}$ [K]")
    axes[1].grid(True)

    for ax, mode_name in zip(axes[2:], mode_names):
        plot_mode_threshold(
            ax,
            x,
            max_mode_values[mode_name],
            f"max |{mode_name}/R|",
        )

    axes[-1].set_xlabel(r"$R_0$ [$\mu$m]")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def plot_puente_energy_sweep(
    energies,
    initial_radius,
    max_radius,
    min_radius,
    max_temperature,
    max_mode_values,
    output_path=OUTPUT_DIR / "sim_puente_energy" / "puente_energy_sweep.png",
):
    '''
    Grafica radios, temperatura e inestabilidades en funcion de la energia laser.
    '''

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    mode_names = list(max_mode_values.keys())
    fig, axes = plt.subplots(len(mode_names) + 2, 1, figsize=(10, 2 * (len(mode_names) + 2)), sharex=True)
    axes = axes.flatten()

    axes[0].plot(energies, initial_radius * factor_m_to_mum, marker="o", label=r"$R_{inicial}$")
    axes[0].plot(energies, max_radius * factor_m_to_mum, marker="o", label=r"$R_{max}$")
    axes[0].plot(energies, min_radius * factor_m_to_mum, marker="o", label=r"$R_{min}$")
    axes[0].set_ylabel(r"R [$\mu$m]")
    axes[0].legend()
    axes[0].grid(True)

    axes[1].plot(energies, max_temperature, marker="o")
    axes[1].set_ylabel(r"$T_{max}$ [K]")
    axes[1].grid(True)

    for ax, mode_name in zip(axes[2:], mode_names):
        plot_mode_threshold(
            ax,
            energies,
            max_mode_values[mode_name],
            f"max |{mode_name}/R|",
        )

    axes[-1].set_xlabel("Energia laser [mJ]")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def plot_puente_energy_instability_limits(
    energies,
    shape_instability_limits,
    rt_instability_limits,
    output_path=OUTPUT_DIR / "sim_puente_energy" / "puente_energy_instability_limits.png",
):
    '''
    Grafica limites antes de inestabilidad de forma y R-T en funcion de la energia laser.
    '''

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    axes = axes.flatten()

    axes[0].plot(
        energies,
        shape_instability_limits["min_radius"] * factor_m_to_mum,
        marker="o",
        fillstyle="none",
        markersize=8,
        label="shape",
    )
    axes[0].plot(
        energies,
        rt_instability_limits["min_radius"] * factor_m_to_mum,
        marker="x",
        label="R-T",
    )
    axes[0].set_ylabel(r"$R_{min}$ before instability [$\mu$m]")
    axes[0].legend()
    axes[0].grid(True)

    axes[1].plot(
        energies,
        shape_instability_limits["max_temperature"],
        marker="o",
        fillstyle="none",
        markersize=8,
        label="shape",
    )
    axes[1].plot(
        energies,
        rt_instability_limits["max_temperature"],
        marker="x",
        label="R-T",
    )
    axes[1].set_ylabel(r"$T_{max}$ before instability [K]")
    axes[1].legend()
    axes[1].grid(True)

    axes[2].plot(
        energies,
        shape_instability_limits["time"] * factor_s_to_mus,
        marker="o",
        fillstyle="none",
        markersize=8,
        label="shape",
    )
    axes[2].plot(
        energies,
        rt_instability_limits["time"] * factor_s_to_mus,
        marker="x",
        label="R-T",
    )
    axes[2].set_ylabel(r"$t_{instability}$ [$\mu$s]")
    axes[2].set_xlabel("Energia laser [mJ]")
    axes[2].legend()
    axes[2].grid(True)

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def plot_puente_phase_sweep(
    phases,
    initial_radius,
    max_radius,
    min_radius,
    max_temperature,
    max_mode_values,
    output_path=OUTPUT_DIR / "sim_puente_phase" / "puente_phase_sweep.png",
):
    '''
    Grafica radios, temperatura e inestabilidades en funcion de la fase acustica.
    '''

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    mode_names = list(max_mode_values.keys())
    fig, axes = plt.subplots(len(mode_names) + 2, 1, figsize=(10, 2 * (len(mode_names) + 2)), sharex=True)
    axes = axes.flatten()

    axes[0].plot(phases, initial_radius * factor_m_to_mum, marker="o", label=r"$R_{inicial}$")
    axes[0].plot(phases, max_radius * factor_m_to_mum, marker="o", label=r"$R_{max}$")
    axes[0].plot(phases, min_radius * factor_m_to_mum, marker="o", label=r"$R_{min}$")
    axes[0].set_ylabel(r"R [$\mu$m]")
    axes[0].legend()
    axes[0].grid(True)

    axes[1].plot(phases, max_temperature, marker="o")
    axes[1].set_ylabel(r"$T_{max}$ [K]")
    axes[1].grid(True)

    for ax, mode_name in zip(axes[2:], mode_names):
        plot_mode_threshold(
            ax,
            phases,
            max_mode_values[mode_name],
            f"max |{mode_name}/R|",
        )

    axes[-1].set_xlabel(r"Fase acustica [$\pi$ rad]")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path


def plot_puente_phase_instability_limits(
    phases,
    shape_instability_limits,
    rt_instability_limits,
    output_path=OUTPUT_DIR / "sim_puente_phase" / "puente_phase_instability_limits.png",
):
    '''
    Grafica limites antes de inestabilidad de forma y R-T en funcion de la fase acustica.
    '''

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    axes = axes.flatten()

    axes[0].plot(
        phases,
        shape_instability_limits["min_radius"] * factor_m_to_mum,
        marker="o",
        fillstyle="none",
        markersize=8,
        label="shape",
    )
    axes[0].plot(
        phases,
        rt_instability_limits["min_radius"] * factor_m_to_mum,
        marker="x",
        label="R-T",
    )
    axes[0].set_ylabel(r"$R_{min}$ before instability [$\mu$m]")
    axes[0].legend()
    axes[0].grid(True)

    axes[1].plot(
        phases,
        shape_instability_limits["max_temperature"],
        marker="o",
        fillstyle="none",
        markersize=8,
        label="shape",
    )
    axes[1].plot(
        phases,
        rt_instability_limits["max_temperature"],
        marker="x",
        label="R-T",
    )
    axes[1].set_ylabel(r"$T_{max}$ before instability [K]")
    axes[1].legend()
    axes[1].grid(True)

    axes[2].plot(
        phases,
        shape_instability_limits["time"] * factor_s_to_mus,
        marker="o",
        fillstyle="none",
        markersize=8,
        label="shape",
    )
    axes[2].plot(
        phases,
        rt_instability_limits["time"] * factor_s_to_mus,
        marker="x",
        label="R-T",
    )
    axes[2].set_ylabel(r"$t_{instability}$ [$\mu$s]")
    axes[2].set_xlabel(r"Fase acustica [$\pi$ rad]")
    axes[2].legend()
    axes[2].grid(True)

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)

    return output_path
