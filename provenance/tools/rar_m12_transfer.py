"""Transfer FIRE dark matter to NGC 5105 without fitting halo or disc parameters."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.special import ellipk, ellipe

G = 4.30091727003628e-6


def ring(r,a,z,eps):
    # Squared circular speed per G times unit mass, averaged over relative azimuth.
    s = (r+a)**2+z*z+eps*eps
    k2 = 4*r*a/s
    return (ellipk(k2)+(r*r-a*a-z*z-eps*eps)/((r-a)**2+z*z+eps*eps)*ellipe(k2))/(np.pi*np.sqrt(s))


def sphere(r,t,eps):
    u = np.hypot(r+t,eps)
    v = np.hypot(r-t,eps)
    return 2*r*((r+t)/u+(r-t)/v)/(u+v)**2


def check():
    phi = np.arange(65536)*2*np.pi/65536
    ct = np.cos(phi)
    for r,a,z in [(9.,8.99,.025),(3.,12.,.1),(12.,3.,0.),(11.,0.,9.)]:
        eps = .12
        direct = (r*(r-a*ct)/(r*r+a*a+z*z+eps**2-2*r*a*ct)**1.5).mean()
        np.testing.assert_allclose(ring(r,a,z,eps),direct,rtol=2.e-10,atol=1.e-12)
        dr = 1.e-4
        def pot(x):
            return -2/(np.hypot(x+a,eps)+np.hypot(x-a,eps))
        deriv = r*(pot(r-2*dr)-8*pot(r-dr)+8*pot(r+dr)-pot(r+2*dr))/(12*dr)
        np.testing.assert_allclose(sphere(r,a,eps),deriv,rtol=1.e-6,atol=1.e-10)
    print("Ring quadrature and spherical derivative verified",flush=True)


def flatten(r,source,step,outer,eps,coarse=False):
    if coarse:
        source = source.reshape(len(source)//2,2,len(source)//2,2).sum(axis=(1,3))
        step *= 2
    i,j = np.nonzero(source)
    a,z = (i+.5)*step,(j+.5)*step
    t = np.hypot(a,z)
    ok = t<outer
    w = source[i,j][ok]*G
    a,z,t = a[ok],z[ok],t[ok]
    return np.array([(ring(x,a,z,eps)-sphere(x,t,eps))@w for x in r])


def write(name,rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


check()
data = np.load("target.npz",allow_pickle=False)
host = json.loads(Path("host.json").read_text())
run = host["run"]
raw = np.load("enclosed.npz",allow_pickle=False)
cyl = np.load("cyl.npz",allow_pickle=False)
clean = min(60.,host["min_coarse_kpc"])
assert host["n_dm"]>=1000000 and clean>30.
grid = raw["radius"]
dm = raw["mass"][1]
np.testing.assert_allclose(dm[-2],cyl["mass"].sum(),rtol=1.e-8)
np.testing.assert_array_equal(raw["count"][2,grid<clean],0)
resp = data["response"]
angles = data["angles"]
arc = data["arc"]
idx = np.searchsorted(angles,arc)
rows,stats = [],[]
for case in (0,1):
    r,bar,q,star,target,D,ml,gas = (data[key+str(case)] for key in
                                   ("radius","vb2","vq2","mstar","target","D","ml","gas"))
    np.testing.assert_allclose(resp@np.sqrt(q),target,rtol=1.e-12)
    pos = np.searchsorted(grid,r)
    assert np.all(pos>0) and grid[pos].max()<clean and np.all(np.diff(dm)>=0)
    dark = G*np.interp(r,grid,dm)/r
    low,high = np.sqrt(bar+G*dm[pos-1]/r),np.sqrt(bar+G*dm[pos]/r)
    # Use both signs of the linear response when constructing bounds.
    lo = np.maximum(resp,0)@low+np.minimum(resp,0)@high
    hi = np.maximum(resp,0)@high+np.minimum(resp,0)@low
    assert np.all(hi>=lo)
    limit = clean-.10
    velocities = {"sphere":dark}
    for name,eps,cut,coarse in [("aligned",.12,limit,False),("softer",.24,limit,False),
                                ("coarse",.12,limit,True),("short",.12,min(limit,40.),False)]:
        velocities[name] = dark+flatten(r,cyl["mass"],float(cyl["step"]),cut,eps,coarse)
    projected = {key:resp@np.sqrt(bar+v) for key,v in velocities.items()}
    assert np.all(projected["sphere"]<=hi+1.e-9) and np.all(projected["sphere"]>=lo-1.e-9)
    required = (q-bar)*r/G
    assert np.all(required[idx]>0)
    for name,vel in projected.items():
        assert np.isfinite(vel).all() and vel.min()>0
        diff = target-vel
        adjusted = target-vel*(target[0]/vel[0])
        info = dict(run=run,D=float(D),ml=float(ml),gas=float(gas),model=name)
        stat = dict(**info,log_stellar_ratio=np.log10(host["Mstar90"]/star),
                    target_mass_ratio=required[idx[-1]]/required[idx[0]],dm_mass_ratio=(dark*r)[idx[-1]]/(dark*r)[idx[0]],
                    rms_pair=np.sqrt(np.mean(diff[[0,-1]]**2)),rms_eight=np.sqrt(np.mean(diff**2)),
                    inner=diff[0],outer=diff[-1],outer_scaled=adjusted[-1],
                    dm_bin_width=np.max(hi-lo),vs_aligned=np.max(np.abs(vel-projected["aligned"])),
                    max_radius=limit)
        stats.append(stat)
        for k,j in enumerate(idx):
            rows.append(dict(**info,arc=arc[k],r=r[j],mass_required=required[j],mass_sim=dark[j]*r[j]/G,
                             q=target[k],transferred=vel[k],residual=diff[k],after_scaling=adjusted[k],
                             dark_v2=velocities[name][j],sphere_lo=lo[k],sphere_hi=hi[k]))
        print(case,name,stat["rms_pair"],stat["outer_scaled"],stat["vs_aligned"],flush=True)
assert len(rows)==80 and len(stats)==10
write("rings",rows)
write("comparison",stats)
print("M12_NGC5105_VERIFIED")
