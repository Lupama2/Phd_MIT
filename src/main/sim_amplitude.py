import sys
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.integrate import solve_ivp


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.lib.fun_differential_equations import (
    gas_mass,
    radius_derivative,
    rayleigh_taylor_instability_derivative,
    shape_instability_derivative,
)
from src.lib.fun_temperature import temperature
from src.main.parameters import A_DOT_0, A_modes, FREQ_LIMITS, PATM, Q_modes, R_DOT_0, TIME_LIMIT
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
MODE_NAMES = tuple([f"a_{mode}" for mode in A_modes] + [f"q_{mode}" for mode in Q_modes])
MODE_INDEXES = tuple(
    [2 + 2 * i for i in range(len(A_modes))]
    + [2 + 2 * len(A_modes) + 2 * i for i in range(len(Q_modes))]
)
Q_MODE_NAMES = tuple(f"q_{mode}" for mode in Q_modes)
Q_MODE_INDEXES = tuple(2 + 2 * len(A_modes) + 2 * i for i in range(len(Q_modes)))


def radius_initial_conditions(R_0=DEFAULT_R_0, R_DOT_0=DEFAULT_R_DOT_0):

    return np.array([R_0, R_DOT_0])


def instability_initial_conditions(mode_numbers, R_0=DEFAULT_R_0):
    '''
    Condiciones iniciales para amplitudes de inestabilidad.
    '''
    A_0 = RELATIVE_INSTABILITY_AMPLITUDE * R_0
    y_0 = []

    for _ in mode_numbers:
        y_0.extend((A_0, A_DOT_0))

    return np.array(y_0)


def initial_conditions(R_0=DEFAULT_R_0, R_DOT_0=DEFAULT_R_DOT_0):
    '''
    Condiciones iniciales completas para compatibilidad.
    '''

    return np.concatenate((
        radius_initial_conditions(R_0=R_0, R_DOT_0=R_DOT_0),
        instability_initial_conditions(A_modes, R_0=R_0),
        instability_initial_conditions(Q_modes, R_0=R_0),
    ))


def mode_info():

    shape_info = [
        {
            "mode": mode,
            "name": f"a_{mode}",
            "index": 2 + 2 * mode_index,
            "dot_index": 3 + 2 * mode_index,
        }
        for mode_index, mode in enumerate(A_modes)
    ]
    q_start = 2 + 2 * len(A_modes)
    rt_info = [
        {
            "mode": mode,
            "name": f"q_{mode}",
            "index": q_start + 2 * mode_index,
            "dot_index": q_start + 2 * mode_index + 1,
        }
        for mode_index, mode in enumerate(Q_modes)
    ]

    return {
        "shape": shape_info,
        "rt": rt_info,
    }


def solution_values(solution, t):

    if getattr(solution, "sol", None) is not None:
        return solution.sol(t)

    return np.vstack([
        np.interp(t, solution.t, solution.y[row])
        for row in range(solution.y.shape[0])
    ])


def build_model_solution(radius_solution, shape_solution, rt_solution, R_0):

    t_end = min(radius_solution.t[-1], shape_solution.t[-1], rt_solution.t[-1])
    t = np.unique(np.concatenate((
        radius_solution.t[radius_solution.t <= t_end],
        shape_solution.t[shape_solution.t <= t_end],
        rt_solution.t[rt_solution.t <= t_end],
    )))

    radius_y = solution_values(radius_solution, t)
    shape_y = solution_values(shape_solution, t)
    rt_y = solution_values(rt_solution, t)
    y = np.vstack((radius_y, shape_y, rt_y))
    temperature_values = temperature(y[0], R_0=R_0)
    success = radius_solution.success and shape_solution.success and rt_solution.success
    message = (
        f"radius: {radius_solution.message} | "
        f"shape: {shape_solution.message} | "
        f"R-T: {rt_solution.message}"
    )

    return SimpleNamespace(
        t=t,
        y=y,
        success=success,
        message=message,
        temperature=temperature_values,
        max_temperature=np.nanmax(temperature_values),
        radius_solution=radius_solution,
        shape_solution=shape_solution,
        rt_solution=rt_solution,
        mode_info=mode_info(),
    )


def solve_model(
    acustic_pressure_args,
    R_0=DEFAULT_R_0,
    R_DOT_0=DEFAULT_R_DOT_0,
    time_limit=TIME_LIMIT,
    rtol=1e-8,
    atol=1e-12,
):

    t_span = (0.0, time_limit)
    M_g = gas_mass(R_0)

    radius_solution = solve_ivp(
        radius_derivative,
        t_span,
        radius_initial_conditions(R_0=R_0, R_DOT_0=R_DOT_0),
        method=SOLVER_METHOD,
        dense_output=True,
        args=(acustic_pressure_args, R_0),
        rtol=rtol,
        atol=atol,
    )

    shape_span = (t_span[0], radius_solution.t[-1])
    shape_solution = solve_ivp(
        shape_instability_derivative,
        shape_span,
        instability_initial_conditions(A_modes, R_0=R_0),
        method=SOLVER_METHOD,
        dense_output=True,
        args=(radius_solution, acustic_pressure_args, A_modes, R_0),
        rtol=rtol,
        atol=atol,
    )

    rt_span = (t_span[0], shape_solution.t[-1])
    rt_solution = solve_ivp(
        rayleigh_taylor_instability_derivative,
        rt_span,
        instability_initial_conditions(Q_modes, R_0=R_0),
        method=SOLVER_METHOD,
        dense_output=True,
        args=(radius_solution, shape_solution, acustic_pressure_args, Q_modes, R_0, M_g),
        rtol=rtol,
        atol=atol,
    )

    return build_model_solution(radius_solution, shape_solution, rt_solution, R_0)


def mode_maximums_after_time(solution, time_min, mode_indexes=MODE_INDEXES):

    t_mask = solution.t >= time_min
    R = solution.y[0]

    max_values = []
    for mode_index in mode_indexes:
        if np.any(t_mask):
            mode_ratio = np.abs(solution.y[mode_index, t_mask] / R[t_mask])
            max_values.append(np.nanmax(mode_ratio))
        else:
            max_values.append(np.nan)

    return np.array(max_values)


def q_mode_maximums_after_time(solution, time_min):

    return mode_maximums_after_time(solution, time_min, mode_indexes=Q_MODE_INDEXES)


def solve_acustic_pressure_sweep(
    plot_evolutions=True,
    acustic_pressure_amplitudes=None,
    time_limit=TIME_LIMIT,
):

    if acustic_pressure_amplitudes is None:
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
            output_path = EVOLUTION_OUTPUT_DIR / f"A_{A_acustic_pressure / PATM:.2f}_atm.png"
            plot_solution(solution, acustic_pressure_args, output_path=output_path)

        print(
            f"sweep {i + 1}/{len(acustic_pressure_amplitudes)}: "
            f"A = {A_acustic_pressure / PATM:.2f} atm, "
            f"success = {solution.success}"
        )

    return acustic_pressure_amplitudes, min_radius, max_temperature, max_mode_values


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="Run a short smoke version.")
    args = parser.parse_args()

    if args.quick:
        sim_output_dir = OUTPUT_DIR / "sim_amplitude_quick"
        time_limit = 150e-6
        pressure_amplitudes = np.linspace(0.0, 2.0 * PATM, 5)
        plot_evolutions = False
    else:
        sim_output_dir = SIM_OUTPUT_DIR
        time_limit = TIME_LIMIT
        pressure_amplitudes = None
        plot_evolutions = True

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
        time_limit=time_limit,
        rtol=1e-6,
        atol=1e-10,
    )
    output_path = plot_solution(
        solution,
        acustic_pressure_args,
        output_path=sim_output_dir / "model_evolution.png",
    )

    (
        acustic_pressure_amplitudes,
        min_radius,
        max_temperature,
        max_mode_values,
    ) = solve_acustic_pressure_sweep(
        plot_evolutions=plot_evolutions,
        acustic_pressure_amplitudes=pressure_amplitudes,
        time_limit=time_limit,
    )
    sweep_output_path = plot_acustic_pressure_sweep(
        acustic_pressure_amplitudes,
        min_radius,
        max_temperature,
        max_mode_values,
        output_path=sim_output_dir / "acustic_pressure_sweep.png",
    )

    print(f"status: {solution.message}")
    print(f"figure: {output_path}")
    print(f"sweep figure: {sweep_output_path}")


if __name__ == "__main__":
    main()
