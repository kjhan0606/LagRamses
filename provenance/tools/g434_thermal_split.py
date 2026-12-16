"""Decompose matched Group 434 thermal changes into mean and spatial terms."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path

import h5py
import numpy as np

from g434_timestep_fields import CHUNK, CHILD_BITS, LEVEL, grid_parent_coordinates, read_gas_fields, refmap

FIELDS = ("log_internal_energy", "adiabatic_compression", "log_entropy_proxy")
REGIONS = ("unmarked", "initial_zoom_mask")
PAIRS = ("qumond_timestep", "gravity_model")


class Moments:
    def __init__(self):
        self.volume = np.zeros(2)
        self.first = np.zeros((2, 2, 3))
        self.second = np.zeros_like(self.first)
        self.cross = np.zeros((2, 3))

    def add(self, level, region, delta):
        weight = 8.0**(-level)
        self.volume += weight * np.bincount(region, minlength=2)
        for i, group in enumerate(REGIONS):
            rows = delta[:, :, region == i]
            self.first[i] += weight * rows.sum(axis=-1)
            self.second[i] += weight * np.sum(rows**2, axis=-1)
            self.cross[i] += weight * np.sum(rows[0] * rows[1], axis=-1)

    def report(self):
        report = {}
        for i, region in enumerate(REGIONS):
            if self.volume[i] == 0:
                continue
            mean = self.first[i] / self.volume[i]
            moment = self.second[i] / self.volume[i]
            variance = np.maximum(0., moment - mean**2)
            raw, scatter = np.sqrt(moment), np.sqrt(variance)
            covariance = self.cross[i] / self.volume[i] - mean[0]*mean[1]
            data = {}
            for k, name in enumerate(FIELDS):
                r = {
                    pair: dict(mean=float(mean[j,k]), rms=float(raw[j,k]),
                               rms_about_mean=float(scatter[j,k]),
                               squared_rms_fraction_in_mean=float(mean[j,k]**2/moment[j,k]) if moment[j,k] else None)
                    for j, pair in enumerate(PAIRS)
                }
                r.update(raw_timestep_to_gravity=float(raw[0,k]/raw[1,k]) if raw[1,k] else None,
                         spatial_timestep_to_gravity=float(scatter[0,k]/scatter[1,k]) if scatter[1,k] else None,
                         spatial_correlation=(float(covariance[k]/(scatter[0,k]*scatter[1,k]))
                                              if scatter[0,k]*scatter[1,k] else None))
                data[name] = r
            report[region] = dict(volume=float(self.volume[i]), fields=data)
        return report


def compare(paths, mask):
    whole = Moments()
    by_level = {}
    with ExitStack() as stack:
        sources = [stack.enter_context(h5py.File(path, "r")) for path in paths]
        headers = [file["header"].attrs for file in sources]
        keys = ("aexp", "time", "omega_m", "omega_b", "h0", "boxlen", "boxlen_ini", "gamma")
        values = np.array([[h[key].item() for key in keys] for h in headers])
        np.testing.assert_allclose(values, np.broadcast_to(values[0], values.shape), rtol=1e-11, atol=0.)
        steps = [int(h["nstep_coarse"].item()) for h in headers]
        modes = [bool(h["qumond_force_enabled"].item()) for h in headers]
        if steps != [24,16,24] or modes != [True,True,False]:
            raise ValueError("Unexpected matched-epoch evolution arms")
        layout = [tuple(int(h[k].item()) for k in ("levelmin", "nlevelmax", "nboundary")) for h in headers]
        if layout.count(layout[0]) != len(layout) or layout[0][0] != LEVEL or layout[0][2] != 0:
            raise ValueError("Expected the same periodic mesh")
        gamma = values[0,-1]
        for level in range(LEVEL, layout[0][1]+1):
            name = f"level_{level}"
            present = [name in file["amr"] for file in sources]
            if not any(present):
                continue
            if not all(present):
                raise ValueError(f"Level {level} absent in one snapshot")
            grids = [file["amr"][name] for file in sources]
            gas = [file["hydro"][name] for file in sources]
            lengths = [len(g["xg_1"]) for g in grids]
            if lengths.count(lengths[0]) != len(lengths):
                raise ValueError(f"Non-matching AMR count at level {level}")
            local = Moments()
            for start in range(0, lengths[0], CHUNK):
                stop = min(start + CHUNK, lengths[0])
                slab = slice(8*start, 8*stop)
                positions = [np.column_stack([g[f"xg_{i}"][start:stop] for i in (1,2,3)]) for g in grids]
                sons = [g["son_flag"][slab].reshape(-1,8) for g in grids]
                for other in (1,2):
                    np.testing.assert_array_equal(positions[0], positions[other])
                    np.testing.assert_array_equal(sons[0], sons[other])
                parent, child = np.nonzero(sons[0] == 0)
                cells = 2*grid_parent_coordinates(positions[0], level)[parent] + CHILD_BITS[child]
                region = mask[tuple((cells >> (level-LEVEL)).T)]
                states = [read_gas_fields(h, slab, parent, child) for h in gas]
                density = np.log1p(np.array([state[0] for state in states]))
                thermal = np.log(np.array([state[2] for state in states]))
                t_change = thermal[1:] - thermal[0]
                compression = (gamma - 1)*(density[1:] - density[0])
                delta = np.stack((t_change, compression, t_change-compression), axis=1)
                whole.add(level, region, delta)
                local.add(level, region, delta)
            by_level[str(level)] = local.report()
    np.testing.assert_allclose(whole.volume, np.bincount(mask.ravel(), minlength=2)/mask.size,
                               rtol=0., atol=1e-14)
    return dict(scale_factor=float(values[0,0]), steps=steps, gamma=float(gamma),
                regions=whole.report(), by_level=by_level)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("fine", "coarse", "newton", "mask", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    marker, _ = refmap(args.mask)
    with args.output.open("x") as stream:
        json.dump(compare((args.fine,args.coarse,args.newton), marker), stream, indent=2, allow_nan=False)
        stream.write("\n")
