"""Estimate the rank-local cost of resolving early Jeans lengths in Group 434."""
import argparse
import json
from pathlib import Path

import numpy as np

from g434_jeans_snapshot import REGIONS, measure, refmap

CELLS = (4, 8, 16)
DENSE = (.1, 1.)


class ResolutionBudget:
    def setup(self, file):
        header = file["header"].attrs
        self.ranks = int(header["ncpu"].item())
        self.capacity = int(header["ngridmax"].item())
        self.owners = {}
        for name, group in file["amr"].items():
            level = int(name.removeprefix("level_"))
            counts = group["ngrid_per_cpu"][:]
            if counts.shape != (self.ranks,) or np.any(counts < 0) or sum(counts) != len(group["xg_1"]):
                raise ValueError(f"Invalid rank distribution at level {level}")
            if counts.sum():
                self.owners[level] = counts
        self.finest = max(self.owners)
        self.active = sum(self.owners.values())
        if np.any(self.active > self.capacity) or self.finest > int(header["nlevelmax"].item()):
            raise ValueError("Checkpoint counts exceed the advertised limits")
        self.ends = {level: np.cumsum(counts) for level, counts in self.owners.items()}
        self.leaves = np.zeros(2, dtype=np.int64)
        self.mass_volume = np.zeros((2, 2))
        self.under = {value: np.zeros((2, 2)) for value in CELLS}
        self.high_density = {value: np.zeros((2, 2)) for value in DENSE}
        self.additional = {
            (region, limit, level): np.zeros((3, self.ranks), dtype=np.int64)
            for region in range(2) for limit in CELLS for level in self.owners
        }

    def add(self, level, parents, regions, rho, jeans, hydrogen):
        if np.any(~np.isfinite(jeans)) or np.any(jeans <= 0):
            raise ValueError("Invalid Newtonian gas Jeans length")
        dv = 8.0**(-level)
        for i in range(2):
            local = regions == i
            densities, count = rho[local], int(local.sum())
            self.leaves[i] += count
            self.mass_volume[i] += dv * np.array([densities.sum(), count])
            for limits, sample, is_low in ((self.under, jeans, True), (self.high_density, hydrogen, False)):
                for limit, sums in limits.items():
                    mask = sample[local] < limit if is_low else sample[local] >= limit
                    sums[i] += dv * np.array([densities[mask].sum(), mask.sum()])
            owner = np.searchsorted(self.ends[level], parents[local], side="right")
            values = jeans[local]
            for limit in CELLS:
                for row, factor in enumerate((1, 2, 4)):
                    self.additional[i, limit, level][row] += np.bincount(
                        owner[values < limit / factor], minlength=self.ranks)

    def report(self, measured):
        np.testing.assert_array_equal(self.leaves, measured["total_leaves"])
        np.testing.assert_allclose(self.mass_volume[:, 1].sum(), 1, rtol=0, atol=1e-12)
        diagnostics = {}
        for i, region in enumerate(REGIONS):
            diagnostics[region] = dict(
                baryon_mass_in_code_units=float(self.mass_volume[i, 0]),
                box_volume_fraction=float(self.mass_volume[i, 1]),
                jeans={str(limit): dict(zip(("mass_fraction", "volume_fraction"),
                                            (sums[i]/self.mass_volume[i]).tolist(), strict=True))
                       for limit, sums in self.under.items()},
                hydrogen_above_cm3={str(limit): dict(zip(("mass_fraction", "volume_fraction"),
                                                         (sums[i]/self.mass_volume[i]).tolist(), strict=True))
                                    for limit, sums in self.high_density.items()},
            )
        extra = {}
        all_levels = {}
        for i, region in enumerate(REGIONS):
            for limit in CELLS:
                key = f"{region}_{limit}"
                extra[key] = self.project(self.additional[i, limit, self.finest])
                all_levels[key] = self.project(sum(self.additional[i, limit, level] for level in self.owners))
        return dict(snapshot=measured, region_fractions=diagnostics, rank_projection=extra,
                    rank_projection_all_occupied_levels=all_levels,
                    finest_occupied_level=self.finest, checkpoint_oct_capacity_per_rank=self.capacity,
                    occupied_octs_per_rank=self.active.tolist())

    def project(self, requested):
        first, second, deeper = requested
        # One first-level oct per selected leaf. Eight more octs
        # if all children need a second level at fixed gas state.
        rows = []
        for rank, active in enumerate(self.active):
            rows.append(dict(rank_one_based=rank+1, checkpoint_owned_octs=int(active),
                             needs_one_or_more=int(first[rank]), needs_two_or_more=int(second[rank]),
                             unresolved_after_two=int(deeper[rank]),
                             owned_octs_after_one=int(active+first[rank]),
                             owned_octs_after_two=int(active+first[rank]+8*second[rank])))
        return rows



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot", "mask", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    mask, _ = refmap(args.mask)
    ledger = ResolutionBudget()
    profile = measure(args.snapshot, mask, ledger=ledger)
    with args.output.open("x") as stream:
        json.dump(ledger.report(profile), stream, indent=2, allow_nan=False)
        stream.write("\n")
