import numpy as np
from scipy.integrate import solve_ivp


from src.lib.fun_differential_equations import (
    rayleigh_taylor_coefficients_from_density,
    shape_instability_coefficients,
)
from src.main.parameters import A_DOT_0, A_modes, Q_modes


RELATIVE_INSTABILITY_AMPLITUDE = 0.01
SOLVER_METHOD = "LSODA"


def cargo_file(file_data):

    data_raw = np.loadtxt(file_data, skiprows=1)
    data_raw = np.atleast_2d(data_raw)

    #Cargo el nombre de las variables
    with open(file_data) as f:
        variables = f.readline().split()

    #Creo un diccionario con los datos
    data = {}
    for i in range(len(variables)):
        data[variables[i]] = data_raw[:, i]

    return data


def interpolation_functions(data, data_pressure):

    t_array = data["tiempo"]
    t_pressure = data_pressure["tiempo"]

    r_interp = lambda t: np.interp(t, t_array, data["radio"])
    r_dot_interp = lambda t: np.interp(t, t_array, data["velocidad"])
    r_dot_dot_interp = lambda t: np.interp(t, t_array, data["aceleracion"])
    f_interp = lambda t: np.interp(t, t_pressure, data_pressure["f"])

    return r_interp, r_dot_interp, r_dot_dot_interp, f_interp


def instability_initial_conditions(mode_numbers, R_0):

    A_0 = RELATIVE_INSTABILITY_AMPLITUDE * R_0
    y_0 = []

    for n in mode_numbers:
        y_0.extend((A_0, A_DOT_0))

    return np.array(y_0)


def shape_instability_derivative(t, y, mode_numbers, r_interp, r_dot_interp, r_dot_dot_interp, f_interp):

    r = r_interp(t)
    r_dot = r_dot_interp(t)
    r_dot_dot = r_dot_dot_interp(t)
    f_acustic_pressure = f_interp(t)

    derivatives = []

    for mode_index, n in enumerate(mode_numbers):
        a_n = y[2 * mode_index]
        a_n_dot = y[2 * mode_index + 1]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)

        a_n_dot_dot = A_n * a_n - B_n * a_n_dot
        derivatives.extend((a_n_dot, a_n_dot_dot))

    return np.array(derivatives)


def rayleigh_taylor_instability_derivative(
    t,
    y,
    mode_numbers,
    r_interp,
    r_dot_interp,
    r_dot_dot_interp,
    f_interp,
    rho_gas_interp,
    RHO_AGUA,
):

    r = r_interp(t)
    r_dot = r_dot_interp(t)
    r_dot_dot = r_dot_dot_interp(t)
    f_acustic_pressure = f_interp(t)
    rho_gas = rho_gas_interp(t)

    derivatives = []

    for mode_index, n in enumerate(mode_numbers):
        q_n = y[2 * mode_index]
        q_n_dot = y[2 * mode_index + 1]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)
        A_RT_n, B_RT_n = rayleigh_taylor_coefficients_from_density(
            r,
            r_dot_dot,
            A_n,
            B_n,
            n=n,
            rho_gas=rho_gas,
            rho_liquid=RHO_AGUA,
        )

        q_n_dot_dot = A_RT_n * q_n - B_RT_n * q_n_dot
        derivatives.extend((q_n_dot, q_n_dot_dot))

    return np.array(derivatives)


def write_instability_solution(file_instability_data, solution, mode_numbers, mode_prefix, r_interp):

    header = ["tiempo"]
    for n in mode_numbers:
        header.extend((f"{mode_prefix}_{n}", f"{mode_prefix}_{n}_dot", f"I_{mode_prefix}_{n}"))

    with open(file_instability_data, "w") as f:
        f.write(" ".join(header) + "\n")

        for time_index, t in enumerate(solution.t):
            values = [t]

            for mode_index, n in enumerate(mode_numbers):
                mode_value = solution.y[2 * mode_index, time_index]
                mode_dot = solution.y[2 * mode_index + 1, time_index]
                instability_index = mode_value / r_interp(t)
                values.extend((mode_value, mode_dot, instability_index))

            f.write(" ".join(f"{value}" for value in values) + "\n")

    return file_instability_data


def puente_instabilities(folder_sim, VISCOSIDAD_K, S_SUP, RHO_AGUA, shape_modes=None, rt_modes=None):
    #Dada la evolucion de puente, computo las inestabilidades

    if shape_modes is None:
        shape_modes = A_modes
    if rt_modes is None:
        rt_modes = Q_modes

    #Cargo la solucion de puente
    file_data = f"{folder_sim}/res6.dat"
    data = cargo_file(file_data)

    if "rho_gas" not in data:
        raise ValueError("res6.dat must contain rho_gas. Recompile pablito after updating sbsl.cpp.")

    #Cargo la presion acustica aplicada
    file_data_pressure = f"{folder_sim}/res9.dat"
    data_pressure = cargo_file(file_data_pressure)

    t_array = data["tiempo"]
    R_0 = data["radio"][0]
    t_span = (t_array[0], t_array[-1])

    r_interp, r_dot_interp, r_dot_dot_interp, f_interp = interpolation_functions(data, data_pressure)
    rho_gas_interp = lambda t: np.interp(t, t_array, data["rho_gas"])

    shape_solution = solve_ivp(
        shape_instability_derivative,
        t_span,
        instability_initial_conditions(shape_modes, R_0),
        t_eval=t_array,
        method=SOLVER_METHOD,
        args=(shape_modes, r_interp, r_dot_interp, r_dot_dot_interp, f_interp),
        rtol=1e-6,
        atol=1e-10,
    )

    file_shape_instability_data = f"{folder_sim}/res10.dat"
    write_instability_solution(
        file_shape_instability_data,
        shape_solution,
        shape_modes,
        "a",
        r_interp,
    )

    rt_solution = solve_ivp(
        rayleigh_taylor_instability_derivative,
        t_span,
        instability_initial_conditions(rt_modes, R_0),
        t_eval=t_array,
        method=SOLVER_METHOD,
        args=(rt_modes, r_interp, r_dot_interp, r_dot_dot_interp, f_interp, rho_gas_interp, RHO_AGUA),
        rtol=1e-6,
        atol=1e-10,
    )

    file_rt_instability_data = f"{folder_sim}/res11.dat"
    write_instability_solution(
        file_rt_instability_data,
        rt_solution,
        rt_modes,
        "q",
        r_interp,
    )

    return {
        "shape_solution": shape_solution,
        "rt_solution": rt_solution,
        "shape_file": file_shape_instability_data,
        "rt_file": file_rt_instability_data,
    }


def instability_ratio(data, data_instability):

    ratio_keys = [
        key
        for key in data_instability.keys()
        if key.startswith("I_")
    ]

    if len(ratio_keys) > 0:
        return np.array([
            np.abs(data_instability[key])
            for key in ratio_keys
        ])

    #Compatibilidad con el archivo viejo: tiempo a a_dot I
    if "I" in data_instability:
        return np.array([np.abs(data_instability["I"])])

    if "a" in data_instability:
        r_interp = lambda t: np.interp(t, data["tiempo"], data["radio"])
        return np.array([np.abs(data_instability["a"] / r_interp(data_instability["tiempo"]))])

    raise ValueError("No instability ratio columns were found.")


def puente_analysis(file_data, file_ps_data, file_instability_data, tau_ignore=0, file_rt_instability_data=None):
    """
    Ignorando el primer ciclo de la onda acustica, calculo:
    - T_max: temperatura maxima alcanzada durante la simulacion
    - stable: si la burbuja se volvio inestable o no
    - T_max_before_instability: temperatura maxima alcanzada antes de que la burbuja se vuelva inestable

    Si se provee file_rt_instability_data, la estabilidad se calcula con R-T.
    """
    #Cargo files

    data = cargo_file(file_data)
    data_ps = cargo_file(file_ps_data)

    if file_rt_instability_data is None:
        data_instability = cargo_file(file_instability_data)
    else:
        data_instability = cargo_file(file_rt_instability_data)

    #Ignoro el primer ciclo de la onda acustica. Cada archivo tiene su propio tiempo
    if tau_ignore > 0:
        t_ignore_data = tau_ignore
        t_ignore_ps = tau_ignore
        t_ignore_instability = tau_ignore

        data_indices = np.where(data["tiempo"] >= t_ignore_data)[0]
        data_ps_indices = np.where(data_ps["tiempo"] >= t_ignore_ps)[0]
        data_instability_indices = np.where(data_instability["tiempo"] >= t_ignore_instability)[0]

        for key in data.keys():
            data[key] = data[key][data_indices]
        for key in data_ps.keys():
            data_ps[key] = data_ps[key][data_ps_indices]
        for key in data_instability.keys():
            data_instability[key] = data_instability[key][data_instability_indices]

    #Determino la maxima temperatura alcanzada
    T_max = np.max(data["temperatura"])

    #Determino si se volvio inestable. Luego, calculo la temperatura maxima previa a la inestabilidad
    I_array = instability_ratio(data, data_instability)
    max_I_array = np.nanmax(I_array, axis=0)
    stable = True
    if np.any(max_I_array >= 1):
        stable = False
        # print("La burbuja se volvio inestable")

    #Determino el tiempo en el que se volvio inestable
    t_instability_index = np.where(max_I_array >= 1)[0]
    if len(t_instability_index) > 0:
        t_instability = data_instability["tiempo"][t_instability_index[0]]
        #Calculo la temperatura maxima previa a la inestabilidad
        T_before_instability = data["temperatura"][np.where(data["tiempo"] <= t_instability)[0]]
        T_max_before_instability = np.max(T_before_instability)
    else:
        T_max_before_instability = np.max(data["temperatura"])

    return T_max, stable, T_max_before_instability
