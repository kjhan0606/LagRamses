"""Audit changes of acceleration at the actual L13/L14 boundary in paired zooms."""
import csv
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.ndimage import distance_transform_cdt, minimum_filter1d, maximum_filter1d

sys.path.insert(0,".")
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

epoch = .01007596192292711
seps = (1,2,4,8)


def positions(f,level):
    g = f[f"amr/level_{level}"]
    return grid_parent_coordinates(np.column_stack([g[f"xg_{i}"][:] for i in (1,2,3)]),level)


def field(f,branch,last,level,lo,shape):
    group = f[f"amr/level_{level}"]
    grav = f[f"gravity/level_{level}"]
    p = positions(f,level)
    values = np.full((*shape,3), np.nan)
    children = np.zeros(shape,dtype=bool)
    written = 0
    for start in range(0,len(p),65536):
        b = p[start:start+65536]
        sl = slice(start*8, (start+len(b))*8)
        g = np.column_stack([grav[f"f_{k}"][sl] for k in (1,2,3)])
        refined = group["son_flag"][sl]!=0
        if level == 14:
            assert not refined.any(), (branch,last,"finer children")
            cells = b-lo
            g = g.reshape(-1,8,3).mean(axis=1)
            refined = np.zeros(len(b),bool)
        else:
            cells = (b[:,None,:]*2+CHILD_BITS).reshape(-1,3)-lo
        take = ((cells>=0) & (cells<shape)).all(axis=1)
        index = tuple(cells[take].T)
        assert np.isfinite(g[take]).all()
        values[index] = g[take]
        children[index] = refined[take]
        written += take.sum()
    valid = np.isfinite(values).all(axis=-1)
    assert valid.sum()==written
    if level == 14:
        assert written == len(p)
    return values,children,valid


def load(branch):
    store = {}
    meta = {}
    for last in (14,13):
        path = Path(f"{branch}{last}/output_00001/data_00001.h5")
        with h5py.File(path) as f:
            attr = lambda k: np.asarray(f["header"].attrs[k]).item()
            a,om,box,h0 = [attr(k) for k in ("aexp","omega_m","boxlen_ini","h0")]
            np.testing.assert_allclose(a,epoch,atol=1.e-12,rtol=0.)
            np.testing.assert_allclose([om,box,h0],[.315 if branch=="l" else .0493017,100.,67.36],rtol=1.e-6)
            assert attr("nlevelmax")==last+(branch=="l")
            if branch!="l":
                assert attr("nstep_coarse")==8
            u = physical_units(path,a,box,h0,om)
            scale = u.box_kpc*M_PER_KPC/u.time_seconds**2
            if last==14:
                p = positions(f,14)
                lo = p.min(axis=0)-9
                shape = p.max(axis=0)+10-lo
                assert np.prod(shape)<80_000_000 and lo.min()>0 and (lo+shape).max()<8192
                fine, _, mask = field(f,branch,last,14,lo,shape)
                meta.update(origin=lo.tolist(),shape=shape.tolist(),l14_octets=int(mask.sum()),
                            a=a,dx_kpc=u.box_kpc/8192,units=u.source)
            v, child, valid = field(f,branch,last,13,lo,shape)
            if last==14:
                np.testing.assert_array_equal(child,mask)
                v[mask] = fine[mask]
                del fine
            else:
                assert not child.any()
            meta[f"run{last}"] = dict(steps=int(attr("nstep_coarse")),valid=int(valid.sum()),scale=scale)
            v *= scale
            store[last]=v
    valid = np.isfinite(store[13]).all(-1)&np.isfinite(store[14]).all(-1)
    meta.update(common=int(valid.sum()),missing_under_patch=int((mask&~valid).sum()))
    assert not meta["missing_under_patch"]
    print(branch,meta,flush=True)
    return store[13],store[14],mask,valid,lo,meta


def tally(x,y,axis):
    diff = x-y
    norm = lambda a: np.sum(a*a)
    return np.array([len(x),norm(x),norm(y),norm(diff),norm(diff[:,axis]),sum(norm(diff[:,j]) for j in range(3) if j!=axis),np.sum(x*y)])


def report(v):
    count,s0,s1,sd,sn,st,dot = v
    np.testing.assert_allclose(sn+st,sd,atol=0.,rtol=1.e-12)
    assert count>0 and min(s0,s1)>0 and sn<=sd*(1.+1.e-12)
    np.testing.assert_allclose(s0+s1-2*dot,sd,atol=s1*1.e-12,rtol=1.e-8)
    return dict(count=int(count),coarse_rms=np.sqrt(s0/count),fine_rms=np.sqrt(s1/count),
                delta_rms=np.sqrt(sd/count),relative_l2=np.sqrt(sd/s1),
                normal=np.sqrt(sn/count),transverse=np.sqrt(st/count),
                cosine=dot/np.sqrt(s0*s1))


def segments(a,b,mask,valid,sep):
    depth = distance_transform_cdt(np.pad(mask,1),metric="taxicab")[1:-1,1:-1,1:-1]
    outside = distance_transform_cdt(~mask, metric="taxicab")
    depth[~mask] = -outside[~mask]
    stats = {}
    lost = 0
    for axis in range(3):
        A,B,D,V = [np.moveaxis(v,axis,0) for v in (a,b,depth,valid)]
        end = len(D)-sep
        center = (sep+1)//2
        def roll(fn,t):
            return fn(t,size=sep+1,axis=0,mode="nearest")[center:center+end]
        low,high = roll(minimum_filter1d,D),roll(maximum_filter1d,D)
        support = roll(minimum_filter1d,V.astype(np.uint8)).astype(bool)
        for i in range(0,end,8):
            sl = slice(i,min(i+8,end))
            good,mn,mx = support[sl],low[sl],high[sl]
            cross = (mn<0)&(mx>0)
            lost += np.sum(cross&~good)
            cases = {"cross":cross,"skin":mn==1,"depth2_4":(mn>=2)&(mn<=4),
                     "depth5_8":(mn>=5)&(mn<=8),"core":mn>=9,"outside":mx==-1}
            assert np.all(sum(z.astype(int) for z in cases.values()) == (mx>=-1))
            for label,case in cases.items():
                select = case & good
                if not select.any():
                    continue
                def jump(F):
                    return F[sep:][sl][select]-F[sl][select]
                stats.setdefault(label,np.zeros(7))
                stats[label] += tally(jump(A),jump(B),axis)
    return {label:report(value) for label,value in stats.items()}, int(lost)


def checks():
    pos = np.indices((38,40,42))
    mask = np.all((pos>=5)&(pos<32),axis=0)
    v = np.moveaxis(pos.astype(float),0,-1)
    for sep in seps:
        result,lost = segments(.8*v+117., v,mask,np.ones_like(mask),sep)
        assert lost==0 and result["core"]["count"]>0
        if sep==1:
            assert result["cross"]["count"]==6*27**2
        for z in result.values():
            np.testing.assert_allclose([z["relative_l2"], z["normal"],z["transverse"]],[.2,.2*sep,0.],atol=1.e-12)


def run(branch):
    a,b,mask,valid,origin,meta = load(branch)
    benchmark = json.loads(Path("central.json").read_text())[branch]["0"]
    sl = tuple(slice(4088-k,4136-k) for k in origin)
    assert mask[sl].shape==(48,48,48) and mask[sl].all()
    rows = []
    meta["missing_segments"] = {}
    for sep in seps:
        former = benchmark[str(sep)+"_full"]
        for_test = np.zeros(7)
        for axis in range(3):
            def diff(f):
                x = np.moveaxis(f[sl],axis,0)
                return (x[sep:]-x[:-sep]).reshape(-1,3)
            for_test += tally(diff(a),diff(b),axis)
        central = report(for_test)
        for key in ("coarse_rms","fine_rms","relative_l2","cosine"):
            np.testing.assert_allclose(central[key],former[key],rtol=1.e-9,atol=0.)
        stats,lost = segments(a,b,mask,valid,sep)
        meta["missing_segments"][sep] = lost
        assert "cross" in stats
        for name,t in {**stats,"central48":central}.items():
            rows.append(dict(model=branch,separation=sep,region=name,**t))
        print(branch,sep,stats["cross"],lost,flush=True)
    with open("faces.csv","x",newline="") as f:
        tab = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        tab.writeheader()
        tab.writerows(rows)
    Path("grid.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print("ZOOM_FACES_VERIFIED")


checks()
run(sys.argv[1])
