"""Check the printed 8 kpc entries from the archived ring medians and FLRW headers."""
import json
import math
from pathlib import Path

assert __debug__
pair=Path("../g451_pair_update_1923299")
data=json.loads((pair/"measurements.json").read_text())
profiles=json.loads((pair/"rotation/rotation.json").read_text())["models"]
for m in "lq":
    hdr=dict((k.strip(),float(v)) for k,v in (line.split("=") for line in Path(m+".info").read_text().splitlines()))
    assert hdr["aexp"]==.025
    matter=hdr["omega_m"]/.025**3
    vac=hdr["omega_l"]
    h0=hdr["H0"]/1000
    h=h0*math.sqrt(matter+hdr["omega_k"]/.025**2+vac)
    r=data["centre_rings"][m]["profiles"]["tag"]["rings"][-1]
    sample=profiles[m]["profiles"]["tag"]["samples"][-1]
    assert r["r_kpc"]==sample["radius_proper_kpc"]==8
    assert math.isclose(8*h,sample["hubble_speed_kms"],rel_tol=1.e-12)
    v2=8*3.085677581491367e19*r["inward_m_s2"]/1.e6+(h0*8)**2*(matter/2-vac)
    speed=math.sqrt(v2)
    if m=="q":
        assert round(speed,2)==20.56
    print(m,8*h,r["vr_kms"]+8*h,abs(r["vphi_kms"]),speed,abs(r["vphi_kms"])/speed)
