"""Reconstruct the failing leaf's energy budget independently from the conserved states."""
import json
import math
from pathlib import Path

report = json.loads(Path("observed.json").read_text())
event, = report["alerts"]
assert not report["accepted_for_science"]
assert event["bad"] == [0, 1, 1] and event["cell"] == event["post_min_cell"]
assert event["cell"] == 6128182
assert event["internal"][0] > 0 > event["internal"][1]

def state(values):
    rho, *p, total = values
    kinetic = math.fsum(x*x for x in p)/(2*rho)
    return dict(total=total, kinetic=kinetic, internal=total-kinetic)

before, flux, after = [state(event[name]) for name in ("old", "transported", "committed")]
eps = max(math.ulp(s["total"]) for s in (before, flux, after))
for row, recorded in zip((before, flux, after), event["internal"], strict=True):
    assert abs(row["internal"] - recorded) <= 16*eps

def delta(start, end):
    change = {name: end[name]-start[name] for name in start}
    assert abs(change["total"]-change["kinetic"]-change["internal"]) <= 16*eps
    return change

transport, kick = delta(before, flux), delta(flux, after)
assert abs(kick["internal"]) <= 16*eps and abs(kick["total"] - event["native_work"]) <= 16*eps
assert flux["internal"] + event["passive_work"] - kick["total"] < 0
assert abs(flux["internal"] + event["passive_work"] - kick["total"] - event["passive"]) <= 16*eps
# Interpolate conserved states, not temperature. This helps distinguish a
# marginal sign change from cancellation at machine precision. It does
# not reproduce time stepping or limit a face shared by two cells.
def internal(f):
    values = [a + f*(b-a) for a, b in zip(event["old"], event["transported"], strict=True)]
    return state(values)["internal"]

left, right = 0., 1.
for _ in range(45):
    mid = (left+right)/2
    if internal(mid) > 0:
        left = mid
    else:
        right = mid
assert internal(left) > 0 >= internal(right)
result = dict(before=before, transported=flux, committed=after, transport_change=transport,
              kick_change=kick, deficit_in_total_energy_ulps=-flux["internal"]/eps,
              deficit_over_incoming_internal=-flux["internal"]/before["internal"],
              fraction_at_zero=[left, right], passive_internal=event["passive"],
              scope="One replayed leaf. Linear interpolation in conserved states cannot predict a stable timestep.")
Path("balance.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
