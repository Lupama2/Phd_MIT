from functools import lru_cache

import numpy as np


from src.main.parameters import PATM, T_AMB, NA, KB, RHO_AGUA, VISCOSIDAD, VISCOSIDAD_K, S_SUP, C_INF, a_Ar, b_Ar, SIGMA_DELTA, GAMMA, A_modes, Q_modes

from src.utility.math import Vol
from src.lib.fun_pressure import acustic_frequency_from_args, acustic_pressure_from_args


@lru_cache(maxsize=128)
def gas_mass(R_0):

    return 39.948*1.6605*10**(-27)*(PATM + 2*S_SUP/R_0)*Vol(R_0)/(KB*T_AMB)


def bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=None):

    if R_0 is None:
        raise ValueError("R_0 must be provided as an input of the model.")
        
    p_g = (PATM + 2*S_SUP/R_0)*(R_0/r)**(3*GAMMA)
    
    p_g_dot = -3*GAMMA*p_g*r_dot/r
    p_B = p_g - 2*S_SUP/r - 4*VISCOSIDAD*r_dot/r
    p_acustic = acustic_pressure_from_args(t, acustic_pressure_args)

    # Keller-Miksis
    term1 = -3/2*r_dot**2*(1-r_dot/C_INF/3)
    term2 = 1/RHO_AGUA*(1+r_dot/C_INF)*(p_B - p_acustic - PATM)
    term3 = r/C_INF/RHO_AGUA*(p_g_dot + 2*S_SUP*r_dot/r**2 + 4*VISCOSIDAD*r_dot**2/r**2)

    denominator = (1-r_dot/C_INF)*r + 4*VISCOSIDAD/C_INF/RHO_AGUA

    r_dot_dot = (term1 + term2 + term3) / denominator


    return r_dot_dot


def radius_derivative(t, y, acustic_pressure_args, R_0=None):

    r, r_dot = y
    r_dot_dot = bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=R_0)

    return np.array([r_dot, r_dot_dot])


def radius_from_solution(radius_solution, t):

    if getattr(radius_solution, "sol", None) is not None:
        r, r_dot = radius_solution.sol(t)
    else:
        r = np.interp(t, radius_solution.t, radius_solution.y[0])
        r_dot = np.interp(t, radius_solution.t, radius_solution.y[1])

    return r, r_dot


def radius_acceleration_from_solution(radius_solution, t, acustic_pressure_args, R_0=None):

    r, r_dot = radius_from_solution(radius_solution, t)

    return bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=R_0)

#Paper_Lin
# def shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot):

#     delta = min(np.sqrt(VISCOSIDAD_K / (2*np.pi*f_acustic_pressure)), r / 2/n)
#     beta_n = (n-1)*(n+1)*(n+2)

#     A_n = (n-1)*r_dot_dot/r - beta_n*S_SUP/RHO_AGUA/r**3 - 2*VISCOSIDAD_K*r_dot/r**3*(n-1)*( (n+1)*(n+2) - n*(n+2)/(1 + 2*delta/r)  )
#     B_n = 3*r_dot/r + 2*VISCOSIDAD_K/r**2*( -beta_n + n*(n+2)**2/(1 + 2*delta/r) )
#     # Second order homogeneous ODE

#     return A_n, B_n

#Paper_RL
def shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot):

    delta = min(np.sqrt(VISCOSIDAD_K / (2*np.pi*f_acustic_pressure)), r / 2/n)
    beta_n = (n-1)*(n+1)*(n+2)

    A_n = (n-1)*r_dot_dot/r - beta_n*S_SUP/RHO_AGUA/r**3 - 2*VISCOSIDAD_K*r_dot/r**3*( (n-1)*(n+2) + 2*n*(n+2)*(n-1)*delta/r  )
    B_n = 3*r_dot/r + 2*VISCOSIDAD_K/r**2*( (n+2)*(2*n+1) - 2*n*(n+2)**2*delta/r )
    # Second order homogeneous ODE

    return A_n, B_n



def rayleigh_taylor_coefficients_from_density(
    r,
    r_dot_dot,
    A_n,
    B_n,
    n,
    rho_gas,
    rho_liquid=RHO_AGUA,
):

    denominator = rho_gas / n + rho_liquid / (n + 1)
    liquid_weight = (rho_liquid / (n + 1)) / denominator
    gas_weight = (rho_gas / n) / denominator

    A_RT_n = liquid_weight * A_n - gas_weight * (n - 1) * r_dot_dot / r
    B_RT_n = liquid_weight * B_n

    return A_RT_n, B_RT_n


def rayleigh_taylor_coefficients(r, r_dot_dot, A_n, B_n, n, R_0=None, M_g=None):

    if M_g is None and R_0 is None:
        raise ValueError("R_0 must be provided as an input of the model.")

    if M_g is None:
        M_g = gas_mass(R_0)

    RHO_GAS = M_g/Vol(r)

    return rayleigh_taylor_coefficients_from_density(
        r,
        r_dot_dot,
        A_n,
        B_n,
        n=n,
        rho_gas=RHO_GAS,
    )


def shape_instability_derivative(t, y, radius_solution, acustic_pressure_args, mode_numbers=A_modes, R_0=None):

    r, r_dot = radius_from_solution(radius_solution, t)
    r_dot_dot = bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=R_0)
    f_acustic_pressure = acustic_frequency_from_args(t, acustic_pressure_args)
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
    radius_solution,
    shape_solution,
    acustic_pressure_args,
    mode_numbers=Q_modes,
    R_0=None,
    M_g=None,
):

    # Current R-T equations reuse the shape coefficients, but not the solved a_n values.
    # shape_solution is kept here for the staged model contract.
    r, r_dot = radius_from_solution(radius_solution, t)
    r_dot_dot = bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=R_0)
    f_acustic_pressure = acustic_frequency_from_args(t, acustic_pressure_args)
    derivatives = []

    for mode_index, n in enumerate(mode_numbers):
        q_n = y[2 * mode_index]
        q_n_dot = y[2 * mode_index + 1]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)
        A_RT_n, B_RT_n = rayleigh_taylor_coefficients(r, r_dot_dot, A_n, B_n, n=n, R_0=R_0, M_g=M_g)

        q_n_dot_dot = A_RT_n * q_n - B_RT_n * q_n_dot
        derivatives.extend((q_n_dot, q_n_dot_dot))

    return np.array(derivatives)


def model_derivative(t, y, acustic_pressure_args, R_0 = None, M_g=None):
    '''

    Calculate the derivative of the system at time t given the state y and acoustic pressure parameters.
    Parameters:
    - t: Current time.
    - y: Current state of the system, which includes:
        - r: Radius of the bubble
        - r_dot: Derivative of the radius with respect to time
        - temperature: Temperature inside the bubble
        - a: Amplitude of the second order homogeneous ODE
        - a_dot: Derivative of a with respect to time
    - acustic_pressure_args: Acoustic pressure parameters. It can be:
        - (A_acustic_pressure, f_acustic_pressure, phi_acustic_pressure)
        - a dictionary built for cycle_sequence or harmonic_first_cycle pressure

    Returns:
    - A numpy array containing the derivatives of the state variables:
        - r_dot: Derivative of the radius
        - r_dot_dot: Second derivative of the radius
        - temperature_dot: Derivative of the temperature
        - a_dot: Derivative of a
        - a_dot_dot: Second derivative of a
    '''

    if R_0 is None:
        raise ValueError("R_0 must be provided as an input of the model.")

    r, r_dot = y[0], y[1]
    f_acustic_pressure = acustic_frequency_from_args(t, acustic_pressure_args)

    r_dot_dot = bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=R_0)
    

    #Shape instability
    mode_numbers = A_modes
    derivatives = []


    for mode_index, n in enumerate(mode_numbers):
        a_n = y[2 + 2 * mode_index]
        a_n_dot = y[3 + 2 * mode_index]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)

        a_n_dot_dot = A_n * a_n - B_n * a_n_dot
        derivatives.extend((a_n_dot, a_n_dot_dot))

    #RT-instability:
    #Modes 2, 3, 4 y 5
    #Añado RT-coefficients for mode 2 como los últimos dos elementos de la lista de derivadas
    q_start = 2 + 2 * len(mode_numbers)

    for mode_index, n in enumerate(Q_modes):
        q_n = y[q_start + 2 * mode_index]
        q_n_dot = y[q_start + 2 * mode_index + 1]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)
        A_RT_n, B_RT_n = rayleigh_taylor_coefficients(r, r_dot_dot, A_n, B_n, n=n, R_0=R_0, M_g=M_g)

        q_n_dot_dot = A_RT_n * q_n - B_RT_n * q_n_dot
        derivatives.extend((q_n_dot, q_n_dot_dot))

    dydt = np.array([r_dot, r_dot_dot, *derivatives])

    return dydt

