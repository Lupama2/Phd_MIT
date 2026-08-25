import numpy as np


_EMPTY_HARMONICS = np.empty((0, 2), dtype=float)


def prepare_harmonics(harmonics):

    if harmonics is None:
        return _EMPTY_HARMONICS

    harmonics = np.asarray(harmonics, dtype=float)

    if harmonics.size == 0:
        return _EMPTY_HARMONICS

    if harmonics.ndim != 2 or harmonics.shape[1] != 2:
        raise ValueError("harmonics must have shape (N, 2).")

    return harmonics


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


def cycle_sequence_position(t, frequencies):

    frequencies = np.asarray(frequencies, dtype=float)

    if frequencies.ndim != 1:
        raise ValueError("frequencies must be a 1D array.")
    if np.any(frequencies <= 0.0):
        raise ValueError("frequencies must be positive.")

    cycle_times = 1.0 / frequencies
    cycle_ends = np.cumsum(cycle_times)
    cycle_starts = np.concatenate(([0.0], cycle_ends[:-1]))
    cycle_period = cycle_ends[-1]

    t_array = np.asarray(t, dtype=float)
    t_period = np.mod(t_array, cycle_period)
    cycle_indexes = np.searchsorted(cycle_ends, t_period, side="right")
    local_time = t_period - cycle_starts[cycle_indexes]

    return cycle_indexes, local_time


def cycle_sequence_pressure(t, amplitudes, frequencies):

    amplitudes = np.asarray(amplitudes, dtype=float)
    frequencies = np.asarray(frequencies, dtype=float)

    if amplitudes.shape != frequencies.shape:
        raise ValueError("amplitudes and frequencies must have the same shape.")
    if amplitudes.ndim != 1:
        raise ValueError("amplitudes and frequencies must be 1D arrays.")

    cycle_indexes, local_time = cycle_sequence_position(t, frequencies)
    pressure = amplitudes[cycle_indexes] * np.sin(
        2*np.pi * frequencies[cycle_indexes] * local_time
    )

    if np.asarray(t).ndim == 0:
        return float(pressure)

    return pressure


def harmonic_pressure(t, base_A, base_f, harmonics=None):

    harmonics = prepare_harmonics(harmonics)
    t_array = np.asarray(t, dtype=float)
    pressure = base_A * np.sin(2*np.pi * base_f * t_array)

    for i in range(harmonics.shape[0]):
        mode_number = i + 1
        pressure += harmonics[i, 0] * np.sin(2*np.pi * mode_number * base_f * t_array)
        pressure += harmonics[i, 1] * np.cos(2*np.pi * mode_number * base_f * t_array)

    if np.asarray(t).ndim == 0:
        return float(pressure)

    return pressure


def harmonic_series_pressure(t, base_f, harmonics=None):

    harmonics = prepare_harmonics(harmonics)
    t_array = np.asarray(t, dtype=float)
    pressure = np.zeros_like(t_array, dtype=float)

    for i in range(harmonics.shape[0]):
        mode_number = i + 1
        pressure += harmonics[i, 0] * np.sin(2*np.pi * mode_number * base_f * t_array)
        pressure += harmonics[i, 1] * np.cos(2*np.pi * mode_number * base_f * t_array)

    if np.asarray(t).ndim == 0:
        return float(pressure)

    return pressure


def harmonic_first_cycle_pressure(t, amplitudes, frequencies, harmonics=None):

    amplitudes = np.asarray(amplitudes, dtype=float)
    frequencies = np.asarray(frequencies, dtype=float)

    pressure = cycle_sequence_pressure(t, amplitudes, frequencies)
    cycle_indexes, local_time = cycle_sequence_position(t, frequencies)

    if np.asarray(t).ndim == 0:
        if cycle_indexes == 0:
            return harmonic_pressure(
                local_time,
                amplitudes[0],
                frequencies[0],
                harmonics=harmonics,
            )
        return pressure

    first_cycle = cycle_indexes == 0
    pressure[first_cycle] = harmonic_pressure(
        local_time[first_cycle],
        amplitudes[0],
        frequencies[0],
        harmonics=harmonics,
    )

    return pressure


def harmonic_cycle_sequence_frequencies(first_cycle_frequency, cycle_frequencies):

    first_cycle_frequency = float(first_cycle_frequency)
    cycle_frequencies = np.asarray(cycle_frequencies, dtype=float)

    if first_cycle_frequency <= 0.0:
        raise ValueError("first_cycle_frequency must be positive.")
    if cycle_frequencies.ndim != 1:
        raise ValueError("cycle_frequencies must be a 1D array.")
    if np.any(cycle_frequencies <= 0.0):
        raise ValueError("cycle_frequencies must be positive.")

    return np.concatenate(([first_cycle_frequency], cycle_frequencies))


def harmonic_cycle_sequence_pressure(
    t,
    first_cycle_frequency,
    cycle_amplitudes,
    cycle_frequencies,
    harmonics=None,
):

    cycle_amplitudes = np.asarray(cycle_amplitudes, dtype=float)
    cycle_frequencies = np.asarray(cycle_frequencies, dtype=float)

    if cycle_amplitudes.shape != cycle_frequencies.shape:
        raise ValueError("cycle_amplitudes and cycle_frequencies must have the same shape.")
    if cycle_amplitudes.ndim != 1:
        raise ValueError("cycle_amplitudes and cycle_frequencies must be 1D arrays.")

    frequencies = harmonic_cycle_sequence_frequencies(
        first_cycle_frequency,
        cycle_frequencies,
    )
    cycle_indexes, local_time = cycle_sequence_position(t, frequencies)

    if np.asarray(t).ndim == 0:
        if cycle_indexes == 0:
            return harmonic_series_pressure(
                local_time,
                first_cycle_frequency,
                harmonics=harmonics,
            )

        cycle_index = cycle_indexes - 1
        return cycle_amplitudes[cycle_index] * np.sin(
            2*np.pi * cycle_frequencies[cycle_index] * local_time
        )

    pressure = np.zeros_like(np.asarray(t, dtype=float), dtype=float)
    first_cycle = cycle_indexes == 0
    pressure[first_cycle] = harmonic_series_pressure(
        local_time[first_cycle],
        first_cycle_frequency,
        harmonics=harmonics,
    )

    for cycle_index in range(cycle_amplitudes.size):
        cycle_mask = cycle_indexes == cycle_index + 1
        pressure[cycle_mask] = cycle_amplitudes[cycle_index] * np.sin(
            2*np.pi * cycle_frequencies[cycle_index] * local_time[cycle_mask]
        )

    return pressure


def acustic_pressure_from_args(t, acustic_pressure_args):

    if isinstance(acustic_pressure_args, dict):
        pressure_type = acustic_pressure_args.get("type", "sin")

        if pressure_type == "sin":
            return acustic_pressure(
                t,
                acustic_pressure_args["amplitude"],
                acustic_pressure_args["frequency"],
                acustic_pressure_args.get("phase", 0.0),
            )

        if pressure_type == "cycle_sequence":
            return cycle_sequence_pressure(
                t,
                acustic_pressure_args["amplitudes"],
                acustic_pressure_args["frequencies"],
            )

        if pressure_type == "harmonic_first_cycle":
            return harmonic_first_cycle_pressure(
                t,
                acustic_pressure_args["amplitudes"],
                acustic_pressure_args["frequencies"],
                harmonics=acustic_pressure_args.get("harmonics"),
            )

        if pressure_type == "harmonic_cycle_sequence":
            return harmonic_cycle_sequence_pressure(
                t,
                acustic_pressure_args["first_cycle_frequency"],
                acustic_pressure_args["cycle_amplitudes"],
                acustic_pressure_args["cycle_frequencies"],
                harmonics=acustic_pressure_args.get("harmonics"),
            )

        raise ValueError(f"Unknown acustic pressure type: {pressure_type}")

    A_acustic_pressure, f_acustic_pressure, phi_acustic_pressure = acustic_pressure_args

    return acustic_pressure(
        t,
        A_acustic_pressure,
        f_acustic_pressure,
        phi_acustic_pressure,
    )


def acustic_frequency_from_args(t, acustic_pressure_args):

    if isinstance(acustic_pressure_args, dict):
        pressure_type = acustic_pressure_args.get("type", "sin")

        if pressure_type == "sin":
            return acustic_pressure_args["frequency"]

        if pressure_type in ("cycle_sequence", "harmonic_first_cycle"):
            frequencies = np.asarray(acustic_pressure_args["frequencies"], dtype=float)
            cycle_indexes, _ = cycle_sequence_position(t, frequencies)
            frequency = frequencies[cycle_indexes]

            if np.asarray(t).ndim == 0:
                return float(frequency)

            return frequency

        if pressure_type == "harmonic_cycle_sequence":
            frequencies = harmonic_cycle_sequence_frequencies(
                acustic_pressure_args["first_cycle_frequency"],
                acustic_pressure_args["cycle_frequencies"],
            )
            cycle_indexes, _ = cycle_sequence_position(t, frequencies)
            frequency = frequencies[cycle_indexes]

            if np.asarray(t).ndim == 0:
                return float(frequency)

            return frequency

        raise ValueError(f"Unknown acustic pressure type: {pressure_type}")

    _, f_acustic_pressure, _ = acustic_pressure_args

    return f_acustic_pressure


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

