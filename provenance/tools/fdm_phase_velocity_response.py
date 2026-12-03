"""Velocity response of the discrete FDM GRAFIC phase initialization."""

import argparse
import json

import numpy as np


def response(wave_number_cell):
    """Map a velocity mode to the velocity recovered with a centred phase gradient.

    wave_number_cell contains the dimensionless Cartesian components k_i dx.
    The response uses the principal periodic FFT band on a uniform grid.
    """
    q = np.asarray(wave_number_cell, dtype=float)
    if q.shape[-1:] != (3,) or not np.isfinite(q).all() or np.any(abs(q) > np.pi):
        raise ValueError("Expected finite k_i dx within the Cartesian Nyquist band")
    sine = np.sin(q)
    # The centred derivative annihilates the exact discrete Nyquist modes.
    sine = np.where(abs(q) == np.pi, 0., sine)
    denominator = 4 * np.sum(np.sin(q / 2)**2, axis=-1)
    numerator = sine[..., :, None] * sine[..., None, :]
    return np.divide(numerator, denominator[..., None, None], out=np.zeros_like(numerator),
                     where=denominator[..., None, None] > 0.)


def longitudinal_response(wave_number_cell):
    """Return the signed fraction along k and the transverse leakage fraction."""
    q = np.asarray(wave_number_cell, dtype=float)
    matrix = response(q)
    norm = np.linalg.norm(q, axis=-1, keepdims=True)
    direction = np.divide(q, norm, out=np.zeros_like(q), where=norm > 0.)
    recovered = (matrix @ direction[..., None])[..., 0]
    parallel = np.sum(recovered * direction, axis=-1)
    transverse = np.linalg.norm(recovered - parallel[..., None] * direction, axis=-1)
    return parallel, transverse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k_dx", type=float, nargs=3)
    args = parser.parse_args()
    parallel, transverse = longitudinal_response(args.k_dx)
    print(json.dumps(dict(k_dx=args.k_dx, longitudinal_amplitude_fraction=float(parallel),
                          longitudinal_power_fraction=float(parallel**2),
                          transverse_amplitude_fraction=float(transverse)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
