"""Compare global gas inventories and elapsed clocks at a common redshift."""
import json
import struct
import math
import re
from pathlib import Path

def read(path):
    return json.loads(Path(path).read_text())

clock = read("clock.json")
start, target = clock["start"], clock["target"]
result = {}
for model in ("l", "q", "n"):
    root = Path(model)
    summary = read(root/"summary.json")
    deck = (root/"effective.nml").read_text()
    def value(name):
        number, = re.findall(r"(?m)^\s*"+name+r"=([^\s,]+)", deck)
        return float(number.replace("d","e"))
    om, ol, ob = map(value, ("omega_m", "omega_l", "omega_b"))
    assert abs(1-om-ol)<1e-10 and (om>ob if model=="l" else om==ob)
    h0 = float(struct.unpack("<f", struct.pack("<f",value("h0")))[0])
    log = (root/("run.log" if model=="l" else "rank_0.log")).read_text()
    marker = "after_agn" if model=="l" else "after_native_birth"
    record = log.rsplit("RAR_GLOBAL_INVENTORY_V1"+marker,1)[1]
    fields = list(map(float,record.split()[:33]))
    step, a, nv, gas, px, py, pz, energy = fields[:8]
    assert nv==18 and abs(a-target)<1e-13 and step==int(model=="l")
    assert abs(gas/(ob/om)-1)<1e-6 and abs(gas-summary["gas_mass"])<1e-12
    assert math.isfinite(energy) and energy>0
    if model=="l":
        matches = re.findall(r"RAR_FRW_CLOCK\] level=(\d+) end=\s*(\S+) dt=\s*(\S+) seconds=\s*(\S+)",log)
        assert sorted(int(m[0]) for m in matches)==list(range(8,15))
        dt = float(matches[0][2])
        assert abs(dt-clock["delta_tau"])<1e-11
    else:
        dt, = summary["timesteps"]
        assert abs(dt-.01)<1e-14 and summary["stars"]==summary["sinks"]==0
        assert abs(energy-summary["final_gas_energy"])<1e-22
    # The step stays in the first interpolation interval of the running table.
    # Compare its linear scale factor to the continuous flat matter + Lambda clock.
    hubble_time = 3.08e24/(h0*1e5)
    elapsed = hubble_time*dt*(start**2+start*a+a*a)/3
    if model=="l":
        for m in matches:
            assert math.isclose(float(m[3]),elapsed,rel_tol=1e-8)
    def age_factor(x):
        return 2*math.asinh(math.sqrt(ol/om)*x**1.5)/(3*math.sqrt(ol))
    exact = hubble_time*(age_factor(a)-age_factor(start))
    assert abs(elapsed/exact-1)<.01
    velocity = 10000/a  # 100 Mpc/h box, km/s
    row = dict(scale_factor=a,gas_fraction_code=gas,physical_years_table=elapsed/31557600,
               physical_years_continuous=exact/31557600,relative_clock_difference=elapsed/exact-1,
               gas_specific_energy_kms2=energy*velocity**2/gas,
               bulk_speed_kms=math.hypot(px,py,pz)*velocity/gas)
    result[model]=row
print(json.dumps(result, indent=2, allow_nan=False))
