"""Project mass constraints from four G451 decks using the measured L12 gas mass."""
from pathlib import Path
import json
import math
import sys

from g451_birth_conditions import fields
from g451_population import require


def predict(folder, ref):
    keys = ("m_star", "f_w", "rar_birth_level", "levelmax", "eps_star", "n_star", "del_star",
            "h0", "omega_b", "levelmin")
    cfg = fields(folder / "effective.nml", {*keys, *(f"initfile({i})" for i in range(1, 9))})
    grid = [cfg[f"initfile({i})"].strip("'\"") for i in range(1, len(cfg)-len(keys)+1)]
    level = 7 + len(grid)
    require(level in (12, 13) and grid == [f"ic{k}" for k in range(8, level+1)], "wrong IC sequence")
    m, wind, floor, cap, eff, cold, delta, h0, ob, first = (float(cfg[k].replace("d", "e")) for k in keys)
    require((m, wind, floor, cap, eff, cold, delta, first) == (.1, 0., 20, 20, .01, 1., 200., 8)
            and math.isclose(h0, 67.36, rel_tol=1.e-7) and math.isclose(ob, .0493017, rel_tol=1.e-7),
            "inconsistent G451 birth settings")
    require(math.isclose(ref["mass_sph_code"], 8.**-12, rel_tol=1.e-7), "expected L12 QUMOND reference")
    event = ref["event_msun"] * 8.**(12-level)
    ratio = 2*m*(1+wind)*8.**(floor-level)
    result = {}
    for z in (39, 29, 24, 19, 14, 9, 7, 4, 3, 2, 1, 0):
        nbar = ref["nbar_cm3"] * (ref["aexp"]*(1+z))**3
        threshold = max(cold, delta*nbar)
        result[z] = dict(density_cut_cm3=threshold, mass_floor_cm3=ratio*nbar,
                         limiting_density_cm3=max(threshold, ratio*nbar))
    return dict(initial_level=level, event_msun=event, required_gas_msun=2*event,
                mass_floor_over_mean=ratio, epochs=result)


if __name__ == "__main__":
    reference = json.loads(Path("conditions.json").read_text())["extend"]["q"]
    paths = [Path(name) for name in sys.argv[1:]]
    predictions = {d.name: predict(d, reference) for d in paths}
    low, low_q, high, high_q = predictions.values()
    require(low == low_q and high == high_q and low["initial_level"] == 12 and high["initial_level"] == 13,
            "inconsistent predictions across models")
    print(json.dumps(predictions, allow_nan=False, indent=2))
