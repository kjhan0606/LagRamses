"""Account for the mass, energy and momentum in the two 1923418 restart logs."""
from collections import defaultdict
import json
import math
from pathlib import Path
import sys

TAG = "RAR_NATIVE_SINK_ACCRETION_V1"
FIELDS = ("gross_mass_code", "net_mass_code", "radiated_erg",
          "momentum_x_code", "momentum_y_code", "momentum_z_code")


def events(path):
    with path.open() as stream:
        for line in stream:
            if line.lstrip().startswith(TAG + " "):
                yield line.split()[1:]


def event_pair(x, y, nvar):
    # sink_particle.kjhan.f90, revision 057190887c, lines 4916-4918.
    # Integers, time, cell volume, efficiency and both gas states must match.
    if len(x) != 14 + 2*nvar or len(y) != len(x) or int(x[4]) != nvar:
        raise ValueError("Invalid accretion record width")
    if x[:7] != y[:7] or x[9] != y[9] or x[11:-3] != y[11:-3]:
        raise ValueError("Changed event identity, geometry, efficiency or donor state")
    data = []
    for row in (x, y):
        values = tuple(map(float, (row[7], row[8], row[10], *row[-3:])))
        if not all(map(math.isfinite, values)) or not 0 <= values[1] <= values[0] or values[2] < 0:
            raise ValueError("Invalid mass, radiation or momentum")
        if not math.isclose(values[1], values[0]*(1-float(row[9])), rel_tol=2.e-14):
            raise ValueError("Net sink mass inconsistent with radiative efficiency")
        data.append(values)
    return tuple(map(int, (x[0], x[3]))), data


def budget(pairs):
    a, b = zip(*pairs, strict=True)
    normalization = math.fsum(map(abs, a))
    signed = math.fsum(y-x for x, y in pairs)
    unsigned = math.fsum(abs(y-x) for x, y in pairs)
    return dict(control=math.fsum(a), expanded=math.fsum(b),
                changed_events=sum(x != y for x, y in pairs),
                signed_sum_of_changes=signed, sum_of_absolute_changes=unsigned,
                absolute_changes_over_absolute_control=unsigned/normalization if normalization else None,
                max_change_in_local_ulps=max(abs(x-y)/max(math.ulp(x), math.ulp(y)) for x,y in pairs))


def measure(folder, ranks, nvar, steps, sinks):
    by_group = defaultdict(list)
    for rank in range(ranks):
        arms = [events(folder/name/f"rank_{rank}.log") for name in ("control", "expanded")]
        for x, y in zip(*arms, strict=True):
            key, pair = event_pair(x, y, nvar)
            by_group[key].append(pair)
    if set(by_group) != {(i,s) for i in steps for s in sinks}:
        raise ValueError("Unexpected step or black hole identity")
    out = []
    for (step, sink), rows in sorted(by_group.items()):
        if len(rows) != 2109:
            raise ValueError("Incomplete cloud census")
        quantities = {name: budget([(a[i], b[i]) for a,b in rows]) for i,name in enumerate(FIELDS)}
        out.append(dict(step=step, sink=sink, events=len(rows), quantities=quantities))
    return out


def report(root):
    result = dict(l=measure(root/"l", 16, 18, (4,5), (1,)),
                  q=measure(root/"q", 4, 19, (4,5,6,7), (1,2)))
    path = root/"l/control/agn_coarse_state_v1.jsonl"
    if path.read_bytes() != (root/"l/expanded"/path.name).read_bytes():
        raise ValueError("Coarse AGN record changed")
    record = json.loads(path.read_text())
    if (record["nstep_coarse"], record["sink_id"], record["ledger_phase"]) != (5,1,"pre_feedback_pre_reset"):
        raise ValueError("Unmatched coarse AGN record")
    # Report the coarse reference independently of the sums over the two steps.
    result["lcdm_step5_agn"] = {key: record[key] for key in
        ("mass_code", "coarse_accreted_bh_mass_code", "unit_mass_cgs", "mass_msun")}
    return result


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=2, allow_nan=False))
