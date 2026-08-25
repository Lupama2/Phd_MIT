import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))


from src.main.parameters import FREQ_LIMITS
from src.main.sim_amplitude import solve_model
from src.utility.plot import plot_solution


OUTPUT_DIR = PROJECT_ROOT / "data" / "outputs" / "sim_laser"

#Burbuja que crece
R_0_LASER = 40e-6
R_DOT_0_LASER = 1300.0

#Burbuja desde el momento de máxima expansión
# R_0_LASER = 40e-6
# R_DOT_0_LASER = 0

def main():

    acustic_pressure_args = (
        0.0,
        FREQ_LIMITS[0],
        0.0,
    )

    solution = solve_model(
        acustic_pressure_args,
        R_0=R_0_LASER,
        R_DOT_0=R_DOT_0_LASER,
        rtol=1e-6,
        atol=1e-10,
    )
    output_path = plot_solution(
        solution,
        acustic_pressure_args,
        output_path=OUTPUT_DIR / "laser_evolution.png",
    )

    print(f"status: {solution.message}")
    print(f"figure: {output_path}")


if __name__ == "__main__":
    main()
