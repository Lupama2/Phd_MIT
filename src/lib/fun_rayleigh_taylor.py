"""Rayleigh-Taylor post-processing for mode n=2."""

from __future__ import annotations

import numpy as np
import sdeint

from src.lib.fun_differential_equations import (
    bubble_radius_acceleration,
    shape_instability_coefficients,
)
from src.main.parameters import (
    KB,
    RHO_AGUA,
    S_SUP,
    T_AMB,
    M_g,
    
)

from src.utility.math import Vol


def rayleigh_taylor_coefficients(
    radius: float,
    radius_velocity: float,
    radius_acceleration: float,
    mode_number: int,
    acoustic_frequency: float,
) -> tuple[float, float, float]:
    """Compute the coefficients of the RT mode SDE."""

    a_n, b_n = shape_instability_coefficients(
        radius,
        radius_velocity,
        mode_number,
        acoustic_frequency,
        radius_acceleration,
    )

    RHO_GAS = M_g/Vol(radius)

    denominator = RHO_GAS / mode_number + RHO_AGUA / (mode_number + 1)
    liquid_weight = (RHO_AGUA / (mode_number + 1)) / denominator
    gas_weight = (RHO_GAS / mode_number) / denominator

    a_tilde = liquid_weight * a_n + gas_weight * (mode_number - 1) * radius_acceleration / radius
    b_tilde = liquid_weight * b_n
    c_tilde = 2 * KB * T_AMB * a_tilde * b_tilde / (S_SUP * (mode_number**2 + mode_number + 2))

    return a_tilde, b_tilde, c_tilde


def solve_rayleigh_taylor_mode2(
    time_values: np.ndarray,
    deterministic_state_values: np.ndarray,
    acoustic_frequency: float,
    acoustic_args: tuple[float, float, float],
    radius_0: float,
    initial_state: tuple[float, float] = (0.0, 0.0),
    seed: int | None = 1234,
) -> np.ndarray:
    """Solve the mode-2 Rayleigh-Taylor post-processing SDE."""

    time_values = np.asarray(time_values)
    deterministic_state_values = np.asarray(deterministic_state_values)

    if deterministic_state_values.ndim != 2:
        raise ValueError("deterministic_state_values must be a 2D array.")

    radius_values = deterministic_state_values[0]
    radius_velocity_values = deterministic_state_values[1]
    radius_acceleration_values = np.array(
        [
            bubble_radius_acceleration(t, state[0], state[1], acoustic_args, R_0=radius_0)
            for t, state in zip(time_values, deterministic_state_values.T)
        ],
        dtype=float,
    )

    a_tilde_values = np.empty_like(radius_values)
    b_tilde_values = np.empty_like(radius_values)
    c_tilde_values = np.empty_like(radius_values)

    for index, (radius, radius_velocity, radius_acceleration) in enumerate(
        zip(radius_values, radius_velocity_values, radius_acceleration_values)
    ):
        a_tilde_values[index], b_tilde_values[index], c_tilde_values[index] = rayleigh_taylor_coefficients(
            radius,
            radius_velocity,
            radius_acceleration,
            mode_number=2,
            acoustic_frequency=acoustic_frequency,
        )

    if seed is not None:
        np.random.seed(seed)

    def drift(state: np.ndarray, time: float) -> np.ndarray:
        #q = a de mis ecuaciones
        q_2, q_2_dot = state
        a_tilde = np.interp(time, time_values, a_tilde_values)
        b_tilde = np.interp(time, time_values, b_tilde_values)
        return np.array([q_2_dot, -(b_tilde * q_2_dot + a_tilde * q_2)], dtype=float)

    def diffusion(state: np.ndarray, time: float) -> np.ndarray:
        c_tilde = np.interp(time, time_values, c_tilde_values)
        return np.array([[0.0], [c_tilde]], dtype=float)

    return sdeint.itoint(drift, diffusion, np.asarray(initial_state, dtype=float), time_values)
