"""Compare two fixed AMR hierarchies at the same expansion and mode support."""
import json
from pathlib import Path
import sys
import numpy as np

from paired_growth import at, load, norm, projection
from paired_sonic import ledger, entropy, write_table

TARGETS = (48.75,48.5,48.,47.)


def entropy_change(cells, n):
    """Mass-weighted change in log K and a resolved compression-only ceiling."""
    results = {}
    for step in (0,n):
        rows = cells[cells[:,0]==step]
        if len(rows)==0 or np.any(rows[:,3:]<=0) or not np.isfinite(rows).all():
            raise ValueError("Bad endpoint")
        rho, u = rows[:,3:].T
        volume = 8.**(-rows[:,1])
        np.testing.assert_allclose(volume.sum(),1.,rtol=0,atol=1.e-14)
        m = rho*volume
        power = rho**(5./3.)
        K = u/power
        results[step] = dict(m=m.sum(),max_K=K.max(),min_K=K.min(),
                             mean_s=m@np.log(K)/m.sum(),U=volume@u,I=volume@power)
    initial,final = results[0],results[n]
    np.testing.assert_allclose(initial["m"],final["m"],rtol=1.e-12,atol=0.)
    return dict(delta_mass_weighted_lnK=final["mean_s"]-initial["mean_s"],
                compression_upper_over_initial=initial["max_K"]*final["I"]/initial["U"],
                compression_lower_over_initial=initial["min_K"]*final["I"]/initial["U"],
                final_U_over_compression_bound=final["U"]/(initial["max_K"]*final["I"]),
                initial_K_max=initial["max_K"],initial_K_min=initial["min_K"])


def evaluate(folder, base, name, branch, n, dt, slope, rows):
    targets = TARGETS[:3] if name in ("baseline","flat") else TARGETS
    run = folder/"run"
    state,a,F = load(folder,branch,n,dt,base=base,targets=targets)
    stats, entry = ledger((run/"run.log").read_text(),n,slope==9,base=base)
    cells = np.fromfile(run/"entropy.bin","<f8").reshape(-1,5)
    state.update(stats,**entropy(cells,n,entry,base=base),**entropy_change(cells,n))
    raw = np.fromfile(run/"gas_base.bin","<f8").reshape(n+1,4105)
    np.testing.assert_allclose(entry[:,:,0].sum(1),raw[:,9:].mean(1),rtol=2.e-12)
    U = entry[:,:,5].sum(1)
    for z in targets:
        target = 1/(1+z)
        u,j,w = at(a,U,target)
        # The maximum density bounds the mass-weighted mean rho**(2/3).
        # Apply this bound to each adjacent record before interpolating.
        upper = at(a,entry[:,:,0].sum(1)*state["initial_K_max"]*raw[:,5]**(2/3),target)[0]
        q = F[z]["0_7"]
        seed = F[49.]["0_7"]
        rows.append(dict(case=name,base=base,z=z,growth=norm(q)/norm(seed),
                         U_over_initial=u/U[0],upper_over_initial=upper/U[0],
                         min_Tmu_bracket=min((raw[:,6]*raw[:,8])[j-1:j+1]),
                         rms=norm(q),delta_rms=norm(q-seed)))
    return state,a,F


def shift(low,high):
    """Compare vectors, retaining phase and normalizing to the finer result."""
    if norm(high)==0 or norm(low)==0:
        raise ValueError("Undefined relative change")
    return dict(low_norm=norm(low),high_norm=norm(high),relative_shift=norm(high-low)/norm(high),
                cosine=np.vdot(low,high).real/norm(low)/norm(high))


def comparison(data):
    out = []
    for z in TARGETS:
        for band in data[4,"qumond"][z]:
            def mode(base,name,epoch=z):
                return data[base,name][epoch][band]
            for name in ("lcdm","half","newtonian","qumond","flat","baseline"):
                if (5,name) not in data or z not in data[5,name]:
                    continue
                low,high = [mode(b,name)-mode(b,name,49.) for b in (4,5)]
                out.append(dict(case=name,z=z,band=band,**shift(low,high)))
            for base in (4,5):
                np.testing.assert_array_equal(mode(base,"qumond",49.),mode(base,"newtonian",49.))
            low,high = [mode(b,"qumond")-mode(b,"newtonian") for b in (4,5)]
            out.append(dict(case="Q_minus_N",z=z,band=band,**shift(low,high)))
            out.append(dict(case="LCDM_timestep_32",z=z,band=band,
                            **shift(*[mode(5,k)-mode(5,k,49.) for k in ("lcdm","half")])))
    return out


def run(coarse,fine):
    data,clock,info,rows = {},{},{},[]
    cases=(fine/"cases.txt").read_text().splitlines()[1:]
    if len(cases)!=6:
        raise ValueError("Missing cases")
    for base,root in ((4,coarse),(5,fine)):
        for line in cases:
            name,br,n,dt,slope = line.split()
            print(base,name,flush=True)
            pair=(base,name)
            key=f"{base}_{name}"
            if key in info:
                raise ValueError("Repeated case")
            folder=root/name
            if base==5 and not (folder/"COMPLETE").exists():
                raise ValueError(f"Review unfinished case {name}")
            state,clock[pair],data[pair] = evaluate(folder,base,name,br,int(n),dt,int(slope),rows)
            info[key] = state
            if base==5:
                np.testing.assert_allclose(clock[pair],clock[4,name],rtol=2.e-12,atol=0.)
                seed = data[pair][49.]["0_7"]
                orig = data[4,name][49.]["0_7"]
                state["seed_relative_shift"] = norm(seed-orig)/norm(orig)
                if state["seed_relative_shift"]>1.e-6:
                    raise ValueError("Changed initial modes")
        np.testing.assert_array_equal(clock[base,"newtonian"],clock[base,"qumond"])
    write_table("growth.csv",rows)
    write_table("vectors.csv",comparison(data))
    with Path("audit.json").open("x") as f:
        json.dump(info,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
