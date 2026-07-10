import numpy as np


from src.main.parameters import PATM, T_AMB, NA, KB, RHO_AGUA, VISCOSIDAD, VISCOSIDAD_K, S_SUP, C_INF, a_Ar, b_Ar, SIGMA_DELTA, GAMMA

from src.utility.math import Vol
from src.lib.fun_pressure import acustic_pressure


def bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=None):


    A_acustic_pressure, f_acustic_pressure, phi_acustic_pressure = acustic_pressure_args
        
    p_g = (PATM + 2*S_SUP/R_0)*(R_0/r)**(3*GAMMA)
    
    p_g_dot = -3*GAMMA*p_g*r_dot/r
    p_B = p_g - 2*S_SUP/r - 4*VISCOSIDAD*r_dot/r

    # Keller-Miksis
    term1 = -3/2*r_dot**2*(1-r_dot/C_INF/3)
    term2 = 1/RHO_AGUA*(1+r_dot/C_INF)*(p_B - acustic_pressure(t, A_acustic_pressure, f_acustic_pressure, phi_acustic_pressure) - PATM)
    term3 = r/C_INF/RHO_AGUA*(p_g_dot + 2*S_SUP*r_dot/r**2 + 4*VISCOSIDAD*r_dot**2/r**2)

    denominator = (1-r_dot/C_INF)*r + 4*VISCOSIDAD/C_INF/RHO_AGUA

    r_dot_dot = (term1 + term2 + term3) / denominator


    return r_dot_dot


def shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot):

    delta = min(np.sqrt(VISCOSIDAD_K / (2*np.pi*f_acustic_pressure)), r / 2/n)
    beta_n = (n-1)*(n+1)*(n+2)

    A_n = (n-1)*r_dot_dot/r - beta_n*S_SUP/RHO_AGUA/r**3 - 2*VISCOSIDAD_K*r_dot/r**3*( (n-1)*(n+2) + 2*n*(n+2)*(n-1)*delta/r  )
    B_n = 3*r_dot/r + 2*VISCOSIDAD_K/r**2*( (n+2)*(2*n+1) - 2*n*(n+2)**2*delta/r )
    # Second order homogeneous ODE

    return A_n, B_n


def rayleigh_taylor_coefficients(r, r_dot_dot, A_n, B_n, mode_number):

    from src.main.parameters import RHO_AGUA, M_g

    RHO_GAS = M_g/Vol(r)

    denominator = RHO_GAS / mode_number + RHO_AGUA / (mode_number + 1)
    liquid_weight = (RHO_AGUA / (mode_number + 1)) / denominator
    gas_weight = (RHO_GAS / mode_number) / denominator

    A_RT_n = liquid_weight * A_n - gas_weight * (mode_number - 1) * r_dot_dot / r
    B_RT_n = liquid_weight * B_n

    return A_RT_n, B_RT_n

def model_derivative(t, y, acustic_pressure_args, R_0 = None):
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
    - acustic_pressure_args: Tuple containing parameters for acoustic pressure:
        - A_acustic_pressure: Amplitude of the acoustic pressure
        - f_acustic_pressure: Frequency of the acoustic pressure
        - phi_acustic_pressure: Phase shift of the acoustic pressure

    Returns:
    - A numpy array containing the derivatives of the state variables:
        - r_dot: Derivative of the radius
        - r_dot_dot: Second derivative of the radius
        - temperature_dot: Derivative of the temperature
        - a_dot: Derivative of a
        - a_dot_dot: Second derivative of a
    '''

    r, r_dot = y[0], y[1]
    A_acustic_pressure, f_acustic_pressure, phi_acustic_pressure = acustic_pressure_args

    r_dot_dot = bubble_radius_acceleration(t, r, r_dot, acustic_pressure_args, R_0=R_0)
    

    #Shape instability
    mode_numbers = (2, 3, 4, 5)
    derivatives = []


    for mode_index, n in enumerate(mode_numbers):
        a_n = y[2 + 2 * mode_index]
        a_n_dot = y[3 + 2 * mode_index]

        A_n, B_n = shape_instability_coefficients(r, r_dot, n, f_acustic_pressure, r_dot_dot)

        a_n_dot_dot = A_n * a_n - B_n * a_n_dot
        derivatives.extend((a_n_dot, a_n_dot_dot))

    #RT-instability:
    #Añado RT-coefficients for mode 2 como los últimos dos elementos de la lista de derivadas
    q_2 = y[2 + 2 * (len(mode_numbers) - 1) + 2]
    q_2_dot = y[2 + 2 * (len(mode_numbers) - 1) + 3]
    
    A_2, B_2 = shape_instability_coefficients(r, r_dot, 2, f_acustic_pressure, r_dot_dot)
    A_RT_n, B_RT_n = rayleigh_taylor_coefficients(r, r_dot_dot, A_2, B_2, mode_number = 2)

    q_2_dot_dot = A_RT_n * q_2 - B_RT_n * q_2_dot
    derivatives.extend((q_2_dot, q_2_dot_dot))

    dydt = np.array([r_dot, r_dot_dot, *derivatives])

    return dydt

