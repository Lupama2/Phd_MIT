import numpy as np


def acustic_pressure(t, A, f, phi):
    '''
    Calculate the sinusoidal acoustic pressure at time t.
    '''
    #Desempaqueto si se trata de arrays de un solo elemento
    if isinstance(A, (list, np.ndarray)):
        if len(A) == 0:
            raise ValueError("Amplitude array A cannot be empty.")
        if len(f) != len(A) or len(phi) != len(A):
            raise ValueError("Amplitude, frequency, and phase arrays must have the same length.")

        if len(A) == 1:
            A = A[0]
            f = f[0]
            phi = phi[0]
        elif len(A) > 1:
            raise ValueError("Amplitude array A must have a single value for this function.")

    return A * np.sin(2*np.pi * (t*f + phi))


def acustic_pressure_derivative(t, A, f, phi):
    '''
    Calculate the derivative of the sinusoidal acoustic pressure with respect to time t.
    This is the derivative of the function acustic_pressure(t, A, f, phi).
    '''
    #Desempaqueto si se trata de arrays de un solo elemento
    if isinstance(A, (list, np.ndarray)):
        if len(A) == 0:
            raise ValueError("Amplitude array A cannot be empty.")
        if len(f) != len(A) or len(phi) != len(A):
            raise ValueError("Amplitude, frequency, and phase arrays must have the same length.")
        if len(A) == 1:
            A = A[0]
            f = f[0]
            phi = phi[0]
        elif len(A) > 1:
            raise ValueError("Amplitude array A must have a single value for this function.")

    return A * (2*np.pi*f) * np.cos(2*np.pi * (t*f + phi))

