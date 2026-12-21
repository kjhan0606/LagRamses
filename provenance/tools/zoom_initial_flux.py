"""Predict early fixed-cell gas changes by holding the initial comoving mass flux fixed."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad

from lcdm_g434_trace_density import grid


def face_divergence(root, cells, box, omega, level):
    # Memory-mapped input planes are stored z, y, x. Use views in physical x,y,z order.
    folder = root / f"ic{level}"
    fields = {}
    for name in ["refmap", "deltab", "velbx", "velby", "velbz"]:
        field, offset = grid(folder / f"ic_{name}", 99, level, box_mpc_h=box, omega_m=omega)
        if fields:
            np.testing.assert_array_equal(offset, origin)
            assert field.shape == fields["refmap"].T.shape
        origin = offset
        fields[name] = field.T
    width = 2**(level - 8)
    face_values = {}
    def flux(left, axis):
        key = tuple(left), axis
        if key not in face_values:
            face = left*width - origin
            planes = []
            for side in (-1, 0):
                indices = [slice(x, x+width) for x in face]
                indices[axis] = int(face[axis]+side)
                if min(face) < 0 or face[axis]+side < 0 or face[axis]+side >= fields["refmap"].shape[axis]:
                    raise ValueError("Face outside zoom rectangle")
                idx = tuple(indices)
                mask = fields["refmap"][idx]
                if mask.shape != (width, width) or not np.all(mask == 1):
                    raise ValueError("Incomplete finest-level coverage at face")
                density = np.maximum(1 + fields["deltab"][idx].astype(float), .1)
                speed = fields["velb"+"xyz"[axis]][idx]
                planes.append(np.mean(density*speed))
            face_values[key] = np.mean(planes)
        return face_values[key]
    divergence = []
    for cell in cells:
        net = 0.
        for axis in range(3):
            high = cell.copy()
            high[axis] += 1
            net += flux(high, axis) - flux(cell, axis)
        divergence.append(net)
    if not np.isfinite(divergence).all():
        raise ValueError("Invalid flux")
    return np.asarray(divergence)


def predict(root, cells, box, cosmology, level=14):
    om, ol, ok, h0, a = cosmology
    # Integral(dt/a) in Mpc/(km/s), with the background of the actual checkpoint.
    start_a = float(np.float32(.01))
    distance = quad(lambda u: 1/(h0*np.sqrt(om*u+ok*u*u+ol*u**4)), start_a, a)[0]
    dx = (box/256) / (h0/100)
    return -distance/dx * face_divergence(root, cells, box, om, level), distance, dx


def measure(parent, output):
    tab = np.genfromtxt(parent/"cells.csv", names=True, delimiter=",")
    cells = np.column_stack([tab[k] for k in ("ix", "iy", "iz")]).astype(int)
    meta = json.loads((parent/"growth.json").read_text())
    assert len(cells) == len(np.unique(cells, axis=0)) == meta["cells"]
    result = {"z": meta["redshift"], "cells": len(cells)}
    columns = [*cells.T]
    for model in ("l", "q"):
        info = parent/model/f"output_{output}/info_{output}.txt"
        header = dict(line.split("=",1) for line in info.read_text().splitlines() if "=" in line)
        vals = {k.strip(): v.strip() for k,v in header.items()}
        om, ol, ok, h0, a = [float(vals[k]) for k in ("omega_m","omega_l","omega_k","H0","aexp")]
        np.testing.assert_allclose(a, meta["aexp"], rtol=1e-12, atol=0)
        box = 256 * meta["parent_cell_cmpc_h"]
        pred, distance, dx = predict(parent/model, cells, box, (om,ol,ok,h0,a))
        measured = tab[f"{model}_final"] - tab[f"{model}_initial"]
        rms = lambda x: np.sqrt(np.mean(x**2))
        result[model] = dict(flux_time_mpc_per_kms=distance, cell_comoving_mpc=dx,
                             predicted_mean=pred.mean(), measured_mean=measured.mean(),
                             predicted_rms=rms(pred), measured_rms=rms(measured),
                             prediction_error_rms=rms(pred-measured),
                             relative_rms_error=rms(pred-measured)/rms(measured),
                             cell_correlation=np.corrcoef(pred,measured)[0,1],
                             matching_signs=int((np.sign(pred)==np.sign(measured)).sum()))
        columns.extend((pred,measured))
    np.savetxt(f"flux_{output}.csv", np.column_stack(columns), comments="", delimiter=",",
               header="ix,iy,iz,l_predicted,l_measured,q_predicted,q_measured", fmt=["%d"]*3+["%.16e"]*4)
    return result


if __name__ == "__main__":
    print(json.dumps(measure(Path(sys.argv[1]), sys.argv[2]), indent=2, allow_nan=False))
