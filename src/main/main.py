"""Entry point to solve the bubble model numerically with LSODA."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


from src.lib.fun_differential_equations import model_derivative
from src.main.parameters import (
    A_0,
    A_DOT_0,
    R_0,
    R_DOT_0,
    TIME_LIMIT,
    AMP_LIMITS,
    FREQ_LIMITS,
)
from src.utility.plots import plot_solution


ACOUSTIC_AMPLITUDE = AMP_LIMITS[1]
ACOUSTIC_FREQUENCY = FREQ_LIMITS[0]
ACOUSTIC_PHASE = 0.0

MODE_NUMBERS = (2, 3, 4, 5)
MODE_INITIAL_AMPLITUDE = A_0
MODE_INITIAL_VELOCITY = A_DOT_0

OUTPUT_DIR = Path("data/outputs/figures")
OUTPUT_FILE = "evolution.png"


def solve_model() -> solve_ivp:
    acoustic_args = (ACOUSTIC_AMPLITUDE, ACOUSTIC_FREQUENCY, ACOUSTIC_PHASE)
    initial_state = np.array(
        [
            R_0,
            R_DOT_0,
            MODE_INITIAL_AMPLITUDE,
            MODE_INITIAL_VELOCITY,
            MODE_INITIAL_AMPLITUDE,
            MODE_INITIAL_VELOCITY,
            MODE_INITIAL_AMPLITUDE,
            MODE_INITIAL_VELOCITY,
            MODE_INITIAL_AMPLITUDE,
            MODE_INITIAL_VELOCITY,
        ],
        dtype=float,
    )

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        return model_derivative(t, y, acoustic_args, R_0=R_0)

    solution = solve_ivp(
        rhs,
        (0.0, TIME_LIMIT),
        initial_state,
        method="LSODA"
    )

    return solution


def main() -> int:
    solution = solve_model()
    acoustic_args = (ACOUSTIC_AMPLITUDE, ACOUSTIC_FREQUENCY, ACOUSTIC_PHASE)

    if not solution.success:
        print(f"Integration failed: {solution.message}")
        return 1

    output_dir = OUTPUT_DIR
    output_dir.mkdir(parents=True, exist_ok=True)
    figure_path = output_dir / OUTPUT_FILE

    plot_solution(
        time_values=solution.t,
        state_values=solution.y,
        acoustic_args=acoustic_args,
        mode_numbers=MODE_NUMBERS,
        save_path=figure_path,
    )

    final_state = solution.y[:, -1]
    print("Integration completed successfully.")
    print(f"Steps computed: {solution.t.size}")
    print(f"Final time: {solution.t[-1]:.6e} s")
    print(f"Final state [r, r_dot, a2, a2_dot, a3, a3_dot, a4, a4_dot, a5, a5_dot]: {final_state}")
    print(f"Figure saved to: {figure_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())