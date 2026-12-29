"""Predict the change in ring velocities by integrating gravity at fixed density."""
import csv
import json
from pathlib import Path
import numpy as np

from iv_live import (N, DX, R, X, S, UNIT_L, UNIT_T, MYR, BOX_KPC, RING_WIDTH, A0,
                     read_grafic, stellar_density, fourth_order_force,
                     fast_poisson, discrete_phantom_density)
from iv_ramp import expected, check_cycle


def write(path,rows):
    with open(path,"x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def tabulate():
    rho = read_grafic(Path("ic/ic_d"),N)
    seed = json.loads(Path("seed.json").read_text())
    assert seed["mesh"]==N==128
    np.testing.assert_allclose(rho.mean(),seed["input_mass_code"],rtol=1.e-10)
    total = rho+stellar_density(N,seed)
    solve = lambda source: fourth_order_force(fast_poisson(source,DX,2),DX)
    newton = solve(total)
    masks = []
    for r in R:
        mask = abs(S*BOX_KPC-r)<RING_WIDTH/2
        i,j = np.where(mask)
        c,s = X[i,None]/S[mask,None], X[j,None]/S[mask,None]
        w = rho[mask]/rho[mask].sum()
        masks.append((mask,c*w,s*w,w))
    data = np.empty((201,7,3))
    z = expected("slow",np.arange(201)/20.)
    rows = []
    for k,g in enumerate(z):
        ph = discrete_phantom_density(newton,DX,A0,[0.,0.,g*A0])
        f = solve(total+ph)*(UNIT_L/UNIT_T**2/100.)
        for i,(mask,c,s,w) in enumerate(masks):
            x,y = f[0][mask],f[1][mask]
            data[k,i] = (np.sum(c*x+s*y),np.sum(c*y-s*x),np.sum(w*f[2][mask]))
            rows.append(dict(sample=k,external_a0=g,radius_kpc=R[i],outward_ms2=data[k,i,0],
                             azimuthal_ms2=data[k,i,1],vertical_ms2=data[k,i,2]))
        if k%25==0:
            print(k,g,flush=True)
    assert np.isfinite(data).all()
    with open("layer.csv") as f:
        reference = list(csv.DictReader(f))
    for k,tag in [(0,"weak"),(-1,"jump")]:
        saved = [row for row in reference if row["model"]==tag]
        np.testing.assert_allclose(R,[float(s["radius_kpc"]) for s in saved],rtol=1.e-12)
        np.testing.assert_allclose(-data[k,:,0],[float(s["total_layer"]) for s in saved],rtol=1.e-10,atol=1.e-22)
    assert np.max(abs(data[:,:,1])) < 1.e-20
    write("fields.csv",rows)
    return z,data


def impulses(steps,z,data):
    check_cycle(steps)
    t = np.linspace(0.,20.,steps+1)
    indices = np.arange(steps+1)
    n = steps//2
    phase = (3*np.minimum(indices,n))%steps
    ix = dict(weak=0*indices,slow=np.minimum(indices,n),
              fast=np.clip(5*indices-4*n,0,n),cycle=np.minimum(phase,steps-phase))
    force = {}
    for tag,sample in ix.items():
        chosen = sample*(200//n)
        np.testing.assert_allclose(z[chosen],expected(tag,t),rtol=0.,atol=1.e-15)
        if steps==200 and tag!="cycle":
            applied = np.loadtxt(tag+".csv",skiprows=1,delimiter=",")
            np.testing.assert_allclose(applied[:,1],t,atol=1.e-12)
            np.testing.assert_allclose(applied[:,2],z[chosen],rtol=0,atol=1.e-15)
        force[tag]=data[chosen]
    np.testing.assert_array_equal(np.sort(ix["slow"]),np.sort(ix["cycle"]))
    output = {}
    for a,b in (("slow","fast"),("cycle","slow"),("slow","weak"),("fast","weak")):
        dg = force[a]-force[b]
        # All branches share both endpoints at t=0. The weak control has
        # a different final field. Integrate each difference in physical time.
        dv = (.5*(dg[:-1]+dg[1:])).sum(axis=0)*MYR/1000.*(20./steps)
        output[a+"_minus_"+b] = dv
    assert np.max(abs(output["cycle_minus_slow"]))<1.e-12
    return output


def main():
    z,data = tabulate()
    coarse,fine = [impulses(n,z,data) for n in (200,400)]
    with open("profiles.csv") as f:
        measured = list(csv.DictReader(f))
    result,rows = {},[]
    for pair in fine:
        match = [r for r in measured if r["comparison"]==pair]
        assert len(match)==(0 if pair=="cycle_minus_slow" else 7)
        branch = {}
        for j,key in enumerate(("mean_vr_kms","vphi_kms","mean_vz_kms")):
            a,b = coarse[pair][:,j],fine[pair][:,j]
            v = np.array([float(r[key]) for r in match]) if match else None
            if match:
                np.testing.assert_allclose(R,[float(r["radius_kpc"]) for r in match],rtol=1.e-12)
            for i,r in enumerate(R):
                rows.append(dict(comparison=pair,quantity=key,radius_kpc=r,impulse200=a[i],impulse400=b[i],
                                 live200=v[i] if match else None,live_minus_impulse=v[i]-a[i] if match else None))
            branch[key] = dict(outer3_impulse200=a[-3:].mean(),outer3_impulse400=b[-3:].mean(),
                               max_sampling_shift=np.max(abs(b-a)))
            if match:
                branch[key].update(outer3_live200=v[-3:].mean(),outer3_excess=(v-a)[-3:].mean(),
                    max_abs_excess=np.max(abs(v-a)),relative_l2_excess=np.linalg.norm(v-a)/np.linalg.norm(v))
        result[pair]=branch
    write("impulses.csv",rows)
    Path("summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
