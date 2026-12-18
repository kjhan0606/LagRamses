"""Predict intrinsic speeds without using the two target rotation curves."""
from pathlib import Path
import numpy as np
from rar_paper2_wallaby_force import main as force, read, PRIORS
from rar_paper2_wallaby_nfw import main as predict
from rar_paper2_wallaby_optical_geometry import write

base=Path("provenance/results")
targets=base/"rar_p2_dr2h_select_1773332/candidates.csv"
sources=read(targets)
groups=base/"rar_p2_dr2h_groups_1773311/associations.csv"
matched={r["name"]:r for r in read(groups)}
stellar=base/"rar_p2_dr2h_sps_1773341"
gas=base/"rar_p2_dr2h_hi_1773203/hi_profiles.csv"
out=Path("accelerations.csv")
assert [s["name"] for s in sources]==["WALLABY J125956-192430","WALLABY J130235-113803"]
for source in sources:
    assert source["hold"]=="0" and matched[source["name"]]["within_30"]=="1"
force(targets,stellar/"stellar_mass_profiles.csv",gas,out,4,expected=2)
data=read(out)
checks=[]
for source in sources:
    for prior in PRIORS:
        rows=[r for r in data if r["prior"]==prior and r["name"]==source["name"]]
        n=int(source["full_stellar_annuli"])
        assert len(rows)==4*n
        for field in ("g_baryon_m_s2","g_qumond_m_s2"):
            values=np.array([float(r[field]) for r in rows]).reshape(4,n)
            assert np.isfinite(values).all() and (values[0]!=0).all()
            for j,tag in enumerate(("mesh","box","thickness_and_taper"),1):
                checks.append(dict(name=source["name"],prior=prior,field=field,test=tag,
                              sign_flips=int(np.sum(values[j]*values[0]<=0)),max_absolute_change=np.max(np.abs(values[j]-values[0])),
                              max_fractional_change=np.max(np.abs(values[j]/values[0]-1))))
write(Path("sensitivity.csv"),checks)
# Keep all radii in accelerations.csv. Predict speeds only on circularly
# supported QUMOND rings, with signed baryon forces in the halo model.
fine=[r for r in data if r["full_nmesh"]=="512" and float(r["full_box_beams"])==32.]
assert len(fine)==22
usable=[r for r in fine if float(r["g_qumond_m_s2"])>0]
assert all(any(r["name"]==s["name"] and r["prior"]==p for r in usable) for s in sources for p in PRIORS)
write(Path("inward.csv"),usable)
predict(targets,groups,base/"wallaby_dr1_paper2_identity/nedd_group_distance_summary.csv",
        stellar/"stellar_mass_summary.csv",Path("inward.csv"))
rings=read(Path("predictive_rings.csv"))
assert len(rings)==len(usable)
keys={(r["name"],r["prior"],float(r["radius_arcsec"])):r for r in rings}
merged=[]
for r in fine:
    key=r["name"],r["prior"],float(r["radius_arcsec"])
    supported=float(r["g_qumond_m_s2"])>0
    assert (key in keys)==supported
    merged.append(dict(**r,qumond_inward=int(supported),**{k:v for k,v in keys.get(key,{}).items() if k not in r}))
write(Path("all_rings.csv"),merged)
for row in rings:
    for model in ("qumond","nfw","difference"):
        v=[float(row[model+"_p"+p]) for p in ("16","50","84")]
        assert np.isfinite(v).all() and v[0]<=v[1]<=v[2]
