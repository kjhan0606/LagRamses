"""Check the in-situ integrals against independent MPI gas, force and kick exports."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


def independent(d, epoch, step, stage, cfg, time, a):
    # In these tests the unit box wraps and the normal is tilted.
    # Match by local RAMSES cell index for kicks, by geometry for remaps.
    cells = []
    for rank in range(1, 5):
        tag = f"rank{rank:05d}"
        f = d/f"composite_epoch_{epoch:05d}_{tag}_leaf.tsv"
        with f.open() as stream:
            next(stream)
            np.testing.assert_allclose(float(next(stream).split()[-1]), a, rtol=1.e-14)
            np.testing.assert_allclose(float(next(stream).split()[-1]), time, rtol=1.e-14)
        field = np.loadtxt(f, ndmin=2)
        if stage==1:
            raw = np.loadtxt(d/f"gravity_kicks_{step:05d}_{tag}.tsv", ndmin=2)
            gas = raw[raw[:,0]==1]
            gas = gas[np.argsort(gas[:,1])]
            field = field[np.argsort(field[:,0])]
            np.testing.assert_array_equal(field[:,:2], gas[:,1:3])
            np.testing.assert_allclose(field[:,10:13], gas[:,6:9], rtol=1.e-12, atol=1.e-16)
            np.testing.assert_array_equal(gas[:,3],gas[:,4])
            np.testing.assert_allclose(gas[:,13:16]-gas[:,9:12],gas[:,4:5]*gas[:,5:6]*gas[:,6:9],
                                       rtol=1.e-8, atol=2.e-15)
            state = np.column_stack([gas[:,4],gas[:,13:17]])
        else:
            gas = np.loadtxt(d/f"gas_regrid_{step:05d}_after_{tag}.tsv",ndmin=2)
            order = np.lexsort(gas[:,:4].T)
            gas = gas[order]
            index = np.column_stack([field[:,1],np.floor(field[:,2:5]/field[:,5:6])])
            order = np.lexsort(index.T)
            np.testing.assert_array_equal(index[order],gas[:,:4])
            field = field[order]
            state = gas[:,4:9]
        cells.append(np.column_stack([field[:,2:6],field[:,10:13],state]))
    data = np.vstack(cells)
    off = data[:,:3]-cfg[1:4]-(time-cfg[0])*cfg[4:7]
    off -= np.rint(off)
    normal = cfg[7:10]
    z = off@normal
    plane = off-z[:,None]*normal
    r = np.linalg.norm(plane,axis=1)
    dx = data[:,3]
    rho = data[:,7]
    v0 = data[:,8:11]/rho[:,None]
    pressure = (data[:,11]-.5*rho*np.sum(v0**2,axis=1))*(2./3.)
    v = v0-cfg[4:7]
    def dot(x,y):
        return np.einsum("ij,ij->i",x,y)
    er = plane/np.where(r>0,r,1)[:,None]
    vr = dot(v,er)
    vt = dot(v,np.cross(normal,er))
    vz = v@normal
    gravity = -r*dot(data[:,4:7],er)
    def weight(x,b):
        f = np.maximum(0.,1-(x/b)**2)
        return f**3, (-6./b)*(x/b)*f*f
    Z,dZ = weight(z,cfg[11])
    vals = []
    for radius in cfg[12:]:
        F,dF = weight(r-radius,cfg[10])
        vol = dx**3
        W = F*Z
        m = rho*vol*W
        assert m.sum()>0 and np.all(pressure[m>0]>0)
        vals.append([m.sum(),m@m,m@r,m@vt,m@(vt**2),m@(r*vr),m@gravity,
                     (vol*pressure)@((2*F+r*dF)*Z),
                     (rho*vol*vr**2)@((F+r*dF)*Z),
                     (rho*vol*vr*vz)@(r*F*dZ),m@dx,m[pressure<=0].sum(),np.count_nonzero(m)])
    return np.array(vals)


def csvfile(name, rows):
    with open(name,"x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

rows = []
summary = {}
sets = {}
reference = {Path(path).name: sha for sha,path in
             (line.split() for line in Path("reference.sha256").read_text().splitlines())
             if path.startswith("control/composite_")}
assert len(reference)==96
for name in ("qumond","newton"):
    d = Path("pair")/name
    log = (d/"rank_0.log").read_text()
    assert "Run completed" in log and not list(d.glob("output_*")) and not list(d.glob("backup_*"))
    pubs = log.split("RAR_QUMOND_PUBLICATION_V1")[1:]
    assert len(pubs)==24 and all(max(float(x) for x in p.split()[5:7])<=1.e-9 for p in pubs)
    assert len(list(d.glob("composite_*_leaf.tsv")))==96
    if name=="qumond":
        for fname,digest in reference.items():
            assert hashlib.sha256((d/fname).read_bytes()).hexdigest()==digest, fname
    cfg = np.loadtxt(d/"rar_windows.in")
    data = np.loadtxt(d/"windows.txt",usecols=range(1,20))
    assert data.shape==(192,19) and np.isfinite(data).all()
    assert np.all(data[:,6]>0) and np.all(data[:,17]==0)
    rec = {(int(t[0]),int(t[1])):a for a in data.reshape(-1,6,19) for t in a[:1]}
    assert len(rec)==32 and all(np.all(a[:,:2]==k) for k,a in rec.items())
    assert all(np.all(a[:,2]==np.arange(1,7)) and np.all(a[:,5]==cfg[12:]) for a in rec.values())
    epoch = 0
    checks = []
    for step in range(8):
        before, end, stars = (rec[step,s] for s in (0,1,3))
        remap = rec.get((step,2),end)
        np.testing.assert_array_equal(stars[:,3:],rec[step+1,0][:,3:])
        np.testing.assert_array_equal(end[:,3:5],remap[:,3:5])
        np.testing.assert_array_equal(end[:,3:5],stars[:,3:5])
        assert end[0,4]>before[0,4]
        dt = end[0,3]-before[0,3]
        np.testing.assert_allclose(dt,.02,atol=1.e-12)
        for stage in (1,2,3):
            if (step,stage) not in rec:
                continue
            epoch += 1
            if stage==3:
                continue
            a = rec[step,stage]
            other = independent(d,epoch,step,stage,cfg,*a[0,3:5])
            np.testing.assert_allclose(a[:,6:],other,atol=1.e-16,rtol=5.e-11)
            checks.append(abs(a[:,6:]-other).max(axis=0))
        # Integrate over the transport interval first. Stages 2 and 3 have zero duration.
        def steady(a):
            return a[:,10]+a[:,13]+a[:,14]+a[:,15]
        avg_mass = .5*(before[:,6]+end[:,6])
        direct = .5*(before[:,12]+end[:,12])/avg_mass
        fluid = .5*(steady(before)+steady(end))/avg_mass
        factor = 1/(dt*avg_mass)
        motion = -(end[:,11]-before[:,11])*factor
        regrid = (remap[:,11]-end[:,11])*factor
        sources = (stars[:,11]-remap[:,11])*factor
        naive = -(stars[:,11]-before[:,11])*factor
        np.testing.assert_allclose(naive+regrid+sources,motion,rtol=1.e-11,atol=1.e-16)
        for j in range(6):
            rows.append(dict(model=name,step=step,ring=j+1,r=before[j,5],a0=before[j,4],a1=end[j,4],
                             mass=avg_mass[j],neff=end[j,6]**2/end[j,7],direct=direct[j],steady=fluid[j],
                             time=motion[j],remap=regrid[j],sources=sources[j],unseparated=naive[j],
                             residual=fluid[j]+motion[j]-direct[j],uncorrected=fluid[j]+naive[j]-direct[j]))
    assert epoch==23 and len(checks)==15
    terms = {k:np.array([r[k] for r in rows if r["model"]==name]) for k in rows[0] if k!="model"}
    sets[name] = data
    summary[name] = dict(checked_windows=6*len(checks),max_abs_difference=np.max(checks,axis=0).tolist(),
                         full_rows=len(data),effective_count_min=terms["neff"].min(),
                         signed_gravity_nonpositive=int(sum(terms["direct"]<=0)),
                         rms={k:rms(terms[k]) for k in ("direct","steady","time","remap","sources",
                                                      "residual","uncorrected")})
np.testing.assert_array_equal(sets["qumond"][:6,:12],sets["newton"][:6,:12])
np.testing.assert_array_equal(sets["qumond"][:6,13:],sets["newton"][:6,13:])
assert not np.allclose(sets["qumond"][:6,12],sets["newton"][:6,12],atol=1.e-14)
summary["qumond_identical_leaf_files"]=len(reference)
csvfile("terms.csv",rows)
Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("ANNULI_INTEGRALS_VERIFIED")
