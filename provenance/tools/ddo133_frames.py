"""Frame sensitivity of the local circular velocity proxy for DDO 133."""
from pathlib import Path
import sys
import numpy as np

from ddo133_velocity import (operators, radial, FACT, KPC, grid, squared_speeds, interpolate,
                             projected, TYPES, TASKS)
from ddo133_response import (ALL, CASES, ML, LIGHTS, GASES, MESHES, COLUMNS, PEAK,
                             SOURCES, bend, write_csv)

FRAMES = ("raw","relative","even")
KERNELS = ("point","robust","natural","extra")


def components(plane,xy,pitch):
    """Remove the origin acceleration or average the two opposing inward forces."""
    n = plane.shape[1]//2
    c = plane[:,n-1:n+1,n-1:n+1].mean(axis=(1,2))
    raw = radial(plane,xy,pitch)
    relative = raw+(c@xy)/np.hypot(*xy)
    even = .5*(raw+radial(plane,-xy,pitch))
    return np.stack([raw,relative,even])


def summarize(original,b):
    """Follow each pair of models over all three grids and record missing cases."""
    ok = np.isfinite(original)&np.isfinite(b)
    negative = (b<0)&ok
    reference = (original<0)&ok
    out = dict(total=b.size,usable=int(ok.sum()),negative=int(negative.sum()),
               pos_to_neg=int((negative&~reference).sum()),
               neg_to_pos=int((~negative&reference).sum()),
               low=b[ok].min() if ok.any() else None,high=b[ok].max() if ok.any() else None)
    return out


def counts(store):
    rows,stable = [],[]
    for ib,beam in enumerate(KERNELS):
        for model,cols in COLUMNS.items():
            # source, mesh, frame, halo assignment
            delta = store[:,:,ib,:,:1]-store[:,:,ib,:,cols]
            for centre in ("both","iorio","p3"):
                for ml in (*ML,"all"):
                    use = [i for i,(mass,o,pa,l,g) in enumerate(SOURCES)
                           if centre in ("both",o) and ml in ("all",mass)]
                    key = dict(beam=beam,model=model,centre=centre,ml=ml)
                    a = delta[use]
                    for k,mesh in enumerate(MESHES):
                        for j,frame in enumerate(FRAMES):
                            res = summarize(a[:,k,0],a[:,k,j])
                            rows.append(dict(**key,mesh=mesh,frame=frame,**res))
                    for j,frame in enumerate((*FRAMES,"all")):
                        d = a if frame=="all" else a[:,:,j:j+1,:]
                        common = np.isfinite(d).all(axis=(1,2))
                        neg = (d<0).all(axis=(1,2))
                        pos = (d>0).all(axis=(1,2))
                        stable.append(dict(**key,frame=frame,total=common.size,valid=int(common.sum()),
                                           always_negative=int(neg.sum()),always_positive=int(pos.sum()),
                                           uncertain=int((common&~(neg|pos)).sum())))
    return rows,stable


def run(root,mass,weights,velocity,out):
    out.mkdir()
    values = np.full((len(SOURCES),len(MESHES),len(KERNELS),len(FRAMES),19),np.nan)
    records = []
    for n,(origin,pa) in enumerate(CASES):
        kernels = operators(root/f"ddo133_weights_{weights}/products",n)
        vpath = root/f"ddo133_velocity_{velocity}_{n}/products/speeds.npz"
        with np.load(vpath) as ref:
            for im,ml in enumerate(ML):
                task = TASKS.index((ml,n))
                with np.load(root/f"ddo133_mass_{mass}_{task}/products/planes.npz") as z:
                    if (float(z["ml"]),str(z["origin"]),int(z["pa"]))!=(ml,origin,pa):
                        raise ValueError("Unexpected geometry")
                    for light in LIGHTS:
                        _,haloes = grid(float(z[light+"_mass"]),ml,"assigned")
                        for gas in GASES:
                            i = SOURCES.index((ml,origin,pa,light,gas))
                            for k,(mesh,(box,cells)) in enumerate(MESHES.items()):
                                pref = f"{light}_{gas}_{mesh}_"
                                qp,gp = [z[pref+s+"_plane"] for s in ("q","g")]
                                check = ref[f"{im}_{pref}assigned"]
                                for ib,beam in enumerate(KERNELS):
                                    point,t = kernels[beam]
                                    r = np.hypot(*point)
                                    h = interpolate(r,haloes)
                                    q,g = [components(p,point*KPC,box/cells)*FACT*r*KPC for p in (qp,gp)]
                                    for j,(a,b) in enumerate(zip(q,g,strict=True)):
                                        v2 = squared_speeds(a,b,h)
                                        speed = projected(t[:1],v2)[0]
                                        if j==0:
                                            old = check[ALL.index(beam),TYPES.index("local")]
                                            np.testing.assert_allclose(speed,old,atol=1.e-11,rtol=1.e-12,
                                                                       equal_nan=True)
                                        values[i,k,ib,j] = bend(speed)[:,PEAK]
                                        records.append(dict(source=i,mesh=mesh,beam=beam,frame=FRAMES[j],
                                                            emitters=len(r),outward_q=int((a<=0).sum()),
                                                            failed_halo=int((v2[1:]<=0).any(axis=1).sum())))
        print(n,origin,pa,flush=True)
    if len(records)!=1728:
        raise ValueError("Incomplete frame audit")
    rows,stable = counts(values)
    write_csv(out/"signs.csv",rows)
    write_csv(out/"stable.csv",stable)
    write_csv(out/"support.csv",records)
    np.savez_compressed(out/"bends.npz",values=values)


if __name__=="__main__":
    run(Path(sys.argv[1]),*map(int,sys.argv[2:5]),Path(sys.argv[5]))
