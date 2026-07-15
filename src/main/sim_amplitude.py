import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.lib.fun_differential_equations import gas_mass, model_derivative
from src.lib.fun_temperature import temperature
from src.main.parameters import A_DOT_0, FREQ_LIMITS, PATM, R_DOT_0, TIME_LIMIT
from src.utility.plot import plot_acustic_pressure_sweep, plot_solution


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs"
SIM_OUTPUT_DIR = OUTPUT_DIR / "sim_amplitude"
EVOLUTION_OUTPUT_DIR = SIM_OUTPUT_DIR / "evolutions"

DEFAULT_R_0 = 3.46e-6
DEFAULT_R_DOT_0 = R_DOT_0
RELATIVE_INSTABILITY_AMPLITUDE = 0.01
SOLVER_METHOD = "LSODA"

N_ACUSTIC_PRESSURES = 21
POST_TRANSIENT_TIME = 100e-6
MODE_NAMES = ("a_2", "a_3", "a_4", "a_5", "q_2", "q_3", "q_4", "q_5")
MODE_INDEXES = (2, 4, 6, 8, 10, 12, 14, 16)


def initial_conditions(R_0=DEFAULT_R_0, R_DOT_0=DEFAULT_R_DOT_0):
    '''
    Condiciones iniciales para:
    R, R_dot, a_2, a_2_dot, a_3, a_3_dot, a_4, a_4_dot, a_5, a_5_dot,
    q_2, q_2_dot, q_3, q_3_dot, q_4, q_4_dot, q_5, q_5_dot
    '''
    A_0 = RELATIVE_INSTABILITY_AMPLITUDE * R_0

    return np.array([
        R_0,
        R_DOT_0,
        A_0,
        A_DOT_0,
        A_0,
        A_DOT_0,
        A_0,
        A_DOT_0,
        A_0,
        A_DOT_0,
        A_0,
        A_DOT_0,
        A_0,
        A_DOT_0,
        A_0,
        A_DOT_0,
        A_0,
        A_DOT_0,
    ])


def solve_model(
    acustic_pressure_args,
    R_0=DEFAULT_R_0,
    R_DOT_0=DEFAULT_R_DOT_0,
    rtol=1e-8,
    atol=1e-12,
):

    t_span = (0.0, TIME_LIMIT)
    M_g = gas_mass(R_0)

    solution = solve_ivp(
        model_derivative,
        t_span,
        initial_conditions(R_0=R_0, R_DOT_0=R_DOT_0),
        method=SOLVER_METHOD,
        args=(acustic_pressure_args, R_0, M_g),
        rtol=rtol,
        atol=atol,
    )
    solution.temperature = temperature(solution.y[0], R_0=R_0)
    solution.max_temperature = np.nanmax(solution.temperature)

    return solution


def mode_maximums_after_time(solution, time_min):

    t_mask = solution.t >= time_min
    R = solution.y[0]

    max_values = []
    for mode_index in MODE_INDEXES:
        if np.any(t_mask):
            mode_ratio = np.abs(solution.y[mode_index, t_mask] / R[t_mask])
            max_values.append(np.nanmax(mode_ratio))
        else:
            max_values.append(np.nan)

    return np.array(max_values)


def solve_acustic_pressure_sweep(plot_evolutions=True):

    acustic_pressure_amplitudes = np.linspace(
        0.0,
        2.0 * PATM,
        N_ACUSTIC_PRESSURES,
    )
    min_radius = np.zeros_like(acustic_pressure_amplitudes)
    max_temperature = np.zeros_like(acustic_pressure_amplitudes)
    max_mode_values = {
        mode_name: np.zeros_like(acustic_pressure_amplitudes)
        for mode_name in MODE_NAMES
    }

    for i, A_acustic_pressure in enumerate(acustic_pressure_amplitudes):
        acustic_pressure_args = (
            A_acustic_pressure,
            FREQ_LIMITS[0],
            0.0,
        )
        solution = solve_model(
            acustic_pressure_args,
            rtol=1e-6,
            atol=1e-10,
        )

        min_radius[i] = np.nanmin(solution.y[0])
        max_temperature[i] = solution.max_temperature
        max_values = mode_maximums_after_time(solution, POST_TRANSIENT_TIME)

        for mode_name, max_value in zip(MODE_NAMES, max_values):
            max_mode_values[mode_name][i] = max_value

        if plot_evolutions:
            output_path = EVOLUTION_OUTPUT_DIR / f"A_{A_acustic_pressure / PATM:.2f}_atm.png"
            plot_solution(solution, acustic_pressure_args, output_path=output_path)

        print(
            f"sweep {i + 1}/{N_ACUSTIC_PRESSURES}: "
            f"A = {A_acustic_pressure / PATM:.2f} atm, "
            f"success = {solution.success}"
        )

    return acustic_pressure_amplitudes, min_radius, max_temperature, max_mode_values


def main():

    A_acustic_pressure = PATM
    f_acustic_pressure = FREQ_LIMITS[0]
    phi_acustic_pressure = 0.0

    acustic_pressure_args = (
        A_acustic_pressure,
        f_acustic_pressure,
        phi_acustic_pressure,
    )

    solution = solve_model(
        acustic_pressure_args,
        rtol=1e-6,
        atol=1e-10,
    )
    output_path = plot_solution(
        solution,
        acustic_pressure_args,
        output_path=SIM_OUTPUT_DIR / "model_evolution.png",
    )

    (
        acustic_pressure_amplitudes,
        min_radius,
        max_temperature,
        max_mode_values,
    ) = solve_acustic_pressure_sweep()
    sweep_output_path = plot_acustic_pressure_sweep(
        acustic_pressure_amplitudes,
        min_radius,
        max_temperature,
        max_mode_values,
        output_path=SIM_OUTPUT_DIR / "acustic_pressure_sweep.png",
    )

    print(f"status: {solution.message}")
    print(f"figure: {output_path}")
    print(f"sweep figure: {sweep_output_path}")


if __name__ == "__main__":
    main()
