import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.integrate import solve_ivp


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.lib.fun_differential_equations import rayleigh_taylor_coefficients, shape_instability_coefficients
from src.main.parameters import A_DOT_0, A_modes, FREQ_LIMITS, Q_modes
from src.utility.plot import plot_solution


INPUT_PATH = PROJECT_ROOT / "data" / "inputs" / "laser_puente" / "res6.dat"
OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "puente_instabilities"
OUTPUT_PATH = OUTPUT_DIR / "puente_instabilities.png"

UMA_TO_KG = 1.6605e-27
ATOMIC_MASS = {
    "H": 1.00784,
    "O": 15.999,
    "N": 14.0067,
    "Ar": 39.948,
}
PARTICLE_COMPOSITION = {
    "nH2": {"H": 2},
    "nH": {"H": 1},
    "nO": {"O": 1},
    "nO2": {"O": 2},
    "nOH": {"O": 1, "H": 1},
    "nH2O": {"H": 2, "O": 1},
    "nN": {"N": 1},
    "nNH": {"N": 1, "H": 1},
    "nNH2": {"N": 1, "H": 2},
    "nNH3": {"N": 1, "H": 3},
    "nN2H": {"N": 2, "H": 1},
    "nNO": {"N": 1, "O": 1},
    "nNO2": {"N": 1, "O": 2},
    "nN2O": {"N": 2, "O": 1},
    "nHNO": {"H": 1, "N": 1, "O": 1},
    "nN2": {"N": 2},
    "nAr": {"Ar": 1},
    "nH2O2": {"H": 2, "O": 2},
    "nHO2": {"H": 1, "O": 2},
}
MODE_NAMES = tuple([f"a_{mode}" for mode in A_modes] + [f"q_{mode}" for mode in Q_modes])
PUENTE_MODE_INDEXES = tuple(
    [2 * i for i in range(len(A_modes))]
    + [2 * len(A_modes) + 2 * i for i in range(len(Q_modes))]
)
SHAPE_MODE_INDEXES = tuple(2 * i for i in range(len(A_modes)))
RT_MODE_INDEXES = tuple(2 * len(A_modes) + 2 * i for i in range(len(Q_modes)))
RELATIVE_INSTABILITY_AMPLITUDE = 0.01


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


def particle_mass(particle_name):

    return sum(
        ATOMIC_MASS[element] * atoms
        for element, atoms in PARTICLE_COMPOSITION[particle_name].items()
    ) * UMA_TO_KG


def read_puente_output(input_path=INPUT_PATH):

    data = np.genfromtxt(input_path, names=True)
    time, indexes = np.unique(data["tiempo"], return_index=True)

    return data[indexes]


def data_from_compression_start(data):

    max_radius_index = np.argmax(data["radio"])

    return data[max_radius_index:]


def gas_mass_from_particles(data):

    M_g = np.zeros_like(data["tiempo"])

    for particle_name in PARTICLE_COMPOSITION:
        if particle_name in data.dtype.names:
            M_g += data[particle_name] * particle_mass(particle_name)

    return M_g


def initial_conditions(R_0):
    '''
    Condiciones iniciales para:
    a_n, a_n_dot, q_n, q_n_dot
    '''
    y_0 = []
    A_0 = RELATIVE_INSTABILITY_AMPLITUDE * R_0

    for n in A_modes:
        y_0.extend((A_0, A_DOT_0))

    for n in Q_modes:
        y_0.extend((A_0, A_DOT_0))

    return np.array(y_0)


def interpolate(data, M_g, t):

    time = data["tiempo"]

    r = np.interp(t, time, data["radio"])
    r_dot = np.interp(t, time, data["velocidad"])
    r_dot_dot = np.interp(t, time, data["aceleracion"])
    M_g_t = np.interp(t, time, M_g)

    return r, r_dot, r_dot_dot, M_g_t


def puente_instability_derivative(t, y, data, M_g, f_acustic_pressure):

    r, r_dot, r_dot_dot, M_g_t = interpolate(data, M_g, t)

    derivatives = []

    for mode_index, n in enumerate(A_modes):
        a_n = y[2 * mode_index]
        a_n_dot = y[2 * mode_index + 1]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)
        a_n_dot_dot = A_n * a_n - B_n * a_n_dot
        derivatives.extend((a_n_dot, a_n_dot_dot))

    q_start = 2 * len(A_modes)

    for mode_index, n in enumerate(Q_modes):
        q_n = y[q_start + 2 * mode_index]
        q_n_dot = y[q_start + 2 * mode_index + 1]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)
        A_RT_n, B_RT_n = rayleigh_taylor_coefficients(r, r_dot_dot, A_n, B_n, n=n, M_g=M_g_t)
        q_n_dot_dot = A_RT_n * q_n - B_RT_n * q_n_dot
        derivatives.extend((q_n_dot, q_n_dot_dot))

    return np.array(derivatives)


def solve_puente_instabilities(input_path=INPUT_PATH):

    data = read_puente_output(input_path)
    data = data_from_compression_start(data)
    M_g = gas_mass_from_particles(data)
    time = data["tiempo"]
    f_acustic_pressure = FREQ_LIMITS[0]

    solution = solve_ivp(
        puente_instability_derivative,
        (time[0], time[-1]),
        initial_conditions(data["radio"][0]),
        method="LSODA",
        t_eval=time,
        args=(data, M_g, f_acustic_pressure),
        rtol=1e-6,
        atol=1e-10,
    )

    return data, M_g, solution


def build_solution_for_plot(data, solution):

    R = np.interp(solution.t, data["tiempo"], data["radio"])
    R_dot = np.interp(solution.t, data["tiempo"], data["velocidad"])
    y = np.vstack((R, R_dot, solution.y))
    temperature = np.interp(solution.t, data["tiempo"], data["temperatura"])

    return SimpleNamespace(
        t=solution.t,
        y=y,
        temperature=temperature,
        max_temperature=np.nanmax(temperature),
        mode_info=mode_info(),
    )


def main():

    data, M_g, solution = solve_puente_instabilities()
    plot_solution_data = build_solution_for_plot(data, solution)
    output_path = plot_solution(
        plot_solution_data,
        (0.0, FREQ_LIMITS[0], 0.0),
        output_path=OUTPUT_PATH,
    )

    print(f"status: {solution.message}")
    print(f"figure: {output_path}")


if __name__ == "__main__":
    main()
