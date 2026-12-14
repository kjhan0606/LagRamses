"""Write a small GRAFIC fixture with signed long- and short-wavelength velocities."""

import argparse
from pathlib import Path

import numpy as np

from check_grafic_zoom_reader import HEADER, record


SIZE = 32


def prepare(run, *, mixed=False):
    ic = run / "ic"
    ic.mkdir()
    # Match the known uniform FDM reader box (25 h^-1 comoving Mpc).
    hubble = 67.36
    dx = 25 / ((hubble / 100) * SIZE)
    baryon_density, matter_density = .0493017, .315
    header = HEADER.pack(SIZE, SIZE, SIZE, dx, 0., 0., 0., .05, matter_density, 1-matter_density,
                         hubble, baryon_density)

    blanks = np.zeros((SIZE,) * 3)
    z, y, x = np.indices(blanks.shape)
    # Small signed velocities keep even the longest wave phase within one turn.
    fields = dict(delta=blanks, deltab=blanks, deltac=blanks, velbx=blanks, velby=blanks, velbz=blanks,
                  poscx=blanks, poscy=blanks, poscz=blanks, velcy=blanks,
                  velcx=.001 * np.sin(2 * np.pi * x / SIZE),
                  velcz=-.002 * np.sin(2 * np.pi * 8 * z / SIZE))
    if mixed:
        # Orthogonal modes distinguish the two readers even at fixed total mass.
        fields["deltab"] = .0625 * np.cos(4 * np.pi * y / SIZE)
        fields["deltac"] = -.03125 * np.sin(6 * np.pi * x / SIZE)
        fb = baryon_density / matter_density
        fields["delta"] = fb * fields["deltab"] + (1 - fb) * fields["deltac"]
    for label, values in fields.items():
        with (ic / f"ic_{label}").open("xb") as stream:
            stream.write(record(header))
            for plane in np.asarray(values, dtype="<f4"):
                stream.write(record(plane.tobytes()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--mixed", action="store_true")
    args = parser.parse_args()
    prepare(args.run, mixed=args.mixed)
