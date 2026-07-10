"""Helpers to sample adaptive ODE solutions on a fixed time grid."""

from __future__ import annotations

import numpy as np


def sample_solution(solution, time_values: np.ndarray) -> np.ndarray:
    """Evaluate an adaptive solve_ivp solution on a fixed time grid."""

    if solution.sol is None:
        raise ValueError("solution must be created with dense_output=True.")

    time_values = np.asarray(time_values)
    return np.asarray(solution.sol(time_values))