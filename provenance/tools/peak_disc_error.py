"""Separate mesh and periodic volume changes from observational uncertainty at fixed radii."""
import json
from pathlib import Path
import numpy as np

rings=np.genfromtxt("compiled.csv",delimiter=",",names=True)
r=rings["radius_kpc"]
ix=np.searchsorted(r,[1.77,2.18,2.57])
np.testing.assert_array_equal(r[ix],[1.77,2.18,2.57])
x=np.log10(r[ix])
u=(x[1]-x[0])/(x[2]-x[0])
w=np.array([u-1,1.,-u])
def contrast(v):
    return float(w @ np.log10(v[ix]**2/r[ix]))
sigma=2*rings["vobs_err"][ix]/(np.log(10)*rings["vobs"][ix])
errors={}
for length in (0.,.5,2.):
    cov=np.eye(3)
    if length:
        cov=.5*cov+.5*np.exp(-abs(r[ix,None]-r[None,ix])/length)
    errors[str(length)]=float(np.sqrt((w*sigma)@cov@(w*sigma)))
report=dict(observed_dex=contrast(rings["vobs"]),sigma_dex=errors,models=[])
table=np.genfromtxt("curves.csv",delimiter=",",names=True)
for ml in (.5,.7):
    data=json.loads(Path(f"mesh_{ml}.json").read_text())
    assert data["box_kpc"]==256 and data["ml"]==ml
    gaps={}
    for dx in (125.,62.5,31.25):
        a=table[(table["ml"]==ml)&(table["dx_pc"]==dx)]
        np.testing.assert_array_equal(a["radius_kpc"],r)
        dm=a["nfw_kms"]**2-a["baryon_kms"]**2
        q,h=contrast(a["qumond_kms"]),contrast(a["nfw_kms"])
        row=dict(q=q,nfw=h,gap=q-h,separation_sigma={k:abs(q-h)/e for k,e in errors.items()})
        if dx>31.25:
            b,=[b for b in data["grids"] if b["mesh"]==int(256000/dx)]
            np.testing.assert_array_equal(b["spherical_radii_kpc"],r)
            vb2=np.array(b["newtonian_midplane_m_s2"])*r*3.0856775814913673e19/1.e6
            vq2=np.array(b["qumond_midplane_m_s2"])*r*3.0856775814913673e19/1.e6
            np.testing.assert_allclose(vb2+dm,np.square(b["nominal_nfw_kms"]),rtol=1e-6)
            large=contrast(np.sqrt(vq2))-contrast(np.sqrt(vb2+dm))
            row.update(gap_256=large,box_shift=large-(q-h))
        if dx<125:
            row["mesh_shift"]=q-h-gaps[2*dx]["gap"]
        gaps[dx]=row
    report["models"].append(dict(ml=ml,gaps=gaps))
print(json.dumps(report,indent=2,allow_nan=False))
