"""Measure energy replaced at the hydro commit in the adiabatic CDM runs."""
import json
import os
from pathlib import Path
import sys

import numpy as np

from paired_growth import at, load, norm
from paired_mesh_audit import entropy_change, shift
from paired_sonic import entropy, write_table


def phases(text, n, base):
    """Require positive committed states. Keep the signed pre-kick minima."""
    counts = (4032, 512)
    record = {}
    for line in text.splitlines():
        if not line.startswith("RAR_SONIC_BUDGET "):
            continue
        fields = line.split()
        step, level, phase, cells = map(int, fields[1:5])
        k = step, phase, level-base
        v = np.array(fields[5:], float)
        if (k in record or k[2] not in (0, 1) or cells != counts[k[2]]*8**(base-4)
                or v.shape != (9,) or not np.isfinite(v).all()
                or min(v[0], v[4], v[5], v[6]) <= 0 or v[8] < v[7]
                or (phase != 2 and v[7] <= 0)):
            raise ValueError(f"Bad stage {k}")
        record[k] = v
    expected = {(s, p, l) for s in range(n+1)
                for p in range(5 if s < n else 2) for l in (0, 1)}
    if set(record) != expected:
        raise ValueError("Missing or extra stage")
    return np.array([[[record[s,p,l] for l in (0,1)] for p in range(5)]
                     for s in range(n)]), np.array([[record[s,0,l] for l in (0,1)]
                                                   for s in range(n+1)])


def budget(hist, entry):
    # 0 start, 1 before transport, 2 after transport and reflux,
    # 3 after gravity, PdV and energy replacement, 4 after sync.
    total = hist[..., :7].sum(axis=2)
    begin = entry[..., :7].sum(axis=1)
    change = np.diff(np.concatenate((total,begin[1:,None]),axis=1),axis=1)
    u0, e0 = begin[0,5], begin[0,4]
    flux, scale = change[:,1], total[:,1]
    errs = np.array([abs(flux[:,0])/scale[:,0],
                     abs(flux[:,1:4]).sum(axis=1)/scale[:,6],
                     abs(flux[:,4])/scale[:,4]]).max(axis=1)
    if errs.max() > 1.e-10:
        raise ValueError("Transport budget failed")
    # The half-kick preserves U analytically. Bound numerical leakage in
    # the companion kicks, and check against the uncorrected reference.
    residual = np.max(abs(change[:,[0,3,4],5]))/u0
    if residual > 1.e-8:
        raise ValueError("Unexplained internal energy outside transport and commit")
    corr = change[:,2,5]
    np.testing.assert_allclose(begin[:,5]-u0, np.r_[0.,np.cumsum(flux[:,5]+corr)],
                               rtol=0.,atol=1.e-8*u0)
    bad = hist[:,2,:,7] <= 0
    idx = np.flatnonzero(bad.any(axis=1))
    stats = dict(transport_errors_mass_momentum_energy=errs.tolist(),
                 other_max_abs_dU_over_U0=residual,
                 precommit_min=hist[:,2,:,7].min(),
                 committed_min=hist[:,3,:,7].min(),
                 precommit_nonpositive_steps_by_level=bad.sum(axis=0).tolist(),
                 first_precommit_nonpositive_update=int(idx[0])+1 if idx.size else None,
                 transport_dU_over_U0=flux[:,5].sum()/u0,
                 commit_dU_over_U0=corr.sum()/u0,
                 commit_dU_over_Egas0=corr.sum()/e0,
                 final_U_over_U0=begin[-1,5]/u0)
    return stats, np.column_stack((begin[:,5]/u0,np.r_[0.,np.cumsum(corr)]/u0,
                                    np.r_[0.,np.cumsum(corr)]/e0))


def measure(folder, base, name, n):
    run = folder/"run"
    epochs = (48.,) if n==28 else (48.,47.)
    state,a,f = load(folder,"lcdm",n,"native",base=base,targets=epochs)
    hist,entry = phases((run/"run.log").read_text(),n,base)
    stats,track = budget(hist,entry)
    cells = np.fromfile(run/"entropy.bin","<f8").reshape(-1,5)
    state.update(stats, **entropy(cells,n,entry,base=base), **entropy_change(cells,n))
    raw = np.fromfile(run/"gas_base.bin","<f8").reshape(n+1,4105)
    np.testing.assert_allclose(entry[:,:,0].sum(1),raw[:,9:].mean(1),rtol=2.e-12)
    rows = []
    seed = f[49.]["0_7"]
    for z in epochs:
        (u,c,e),j,w = at(a,track,1/(1+z))
        rows.append(dict(grid=2**base,case=name,z=z,left=j-1,right=j,weight=w,
                         U_over_U0=u,commit_over_U0=c,commit_over_Egas0=e,
                         transport_over_U0=u-1-c,growth=norm(f[z]["0_7"])/norm(seed)))
    return state,rows,f,raw,hist,entry[-1]


def run(root, large=None, prior=None):
    roots = (root,root) if large is None else (root,root,large)
    Path("compact").mkdir()
    data,rows,vectors,states = {},[],[],{}
    for base,folder_root in enumerate(roots,4):
        cases = (folder_root/"cases.txt").read_text().splitlines()[1:]
        subset = [s.split() for s in cases if int(s.split()[1])==base]
        if len(subset)!=2 or [s[-1] for s in subset]!=["0","1"]:
            raise ValueError("Thresholds missing")
        old = folder_root.parent/subset[0][5]
        control = old/subset[0][2]/"run"
        baseline = (control/"effective.nml").read_text()
        if base==6:
            baseline = baseline.replace("slope_type=9","slope_type=1")
        entries = [("sonic",old/"lcdm",60),("zero",folder_root/subset[0][0],60),
                   ("unit",folder_root/subset[1][0],60)]
        if base!=6:
            entries.insert(0,("off",old/"baseline",28))
        for name,folder,n in entries:
            print(base,name,flush=True)
            extra = name in ("zero","unit")
            if name=="sonic":
                expected = baseline.replace("nstepmax=28","nstepmax=60").replace("slope_type=1","slope_type=9")
                if (folder/"run/effective.nml").read_text()!=expected:
                    raise ValueError("Unmatched slope control")
            if extra:
                beta = int(name=="unit")
                expected = baseline.replace("nstepmax=28","nstepmax=60").replace(
                    "pressure_fix=.false.",f"pressure_fix=.true.\n beta_fix={beta}.0d0")
                if (folder/"run/effective.nml").read_text()!=expected:
                    raise ValueError("Unmatched parameters")
            for l in (base,base+1):
                if not (folder/f"ic{l}").samefile(control.parent/f"ic{l}"):
                    raise ValueError("IC change")
                f = f"paired_force_{l}.tsv"
                if (folder/"run"/f).read_bytes()!=(control/f).read_bytes():
                    raise ValueError("Force change")
            if base==6:
                os.environ["RAR_CDM64_WITNESS"] = str(Path("witness",name+".txt").resolve(strict=True))
            try:
                state,records,fields,raw,hist,endpoint = measure(folder,base,name,n)
            finally:
                if base==6:
                    os.environ.pop("RAR_CDM64_WITNESS")
            if not extra and (abs(state["commit_dU_over_U0"])>1.e-8 or
                              state["first_precommit_nonpositive_update"] is not None):
                raise ValueError("Invalid pressure-off reference")
            prefix = Path("compact")/f"{2**base}_{name}"
            np.savez_compressed(prefix,phase=hist,gas=raw[[0]+sorted({r[k] for r in records for k in ("left","right")})],
                                endpoint=endpoint)
            if name=="off" or (base==6 and name=="sonic"):
                short,ref = raw[:29],hist[:28]
                if base==6:
                    clock = raw[:,:4]
            else:
                np.testing.assert_array_equal(raw[:29,:4],short[:,:4])
                np.testing.assert_array_equal(raw[0],short[0])
                if name=="sonic":
                    clock=raw[:,:4]
                else:
                    np.testing.assert_array_equal(raw[:,:4],clock)
                if name=="zero" and base!=6:
                    np.testing.assert_array_equal(raw[:29],short)
                    np.testing.assert_array_equal(hist[:28],ref)
            rows.extend(records)
            data[base,name] = fields
            states[f"{2**base}_{name}"]=state
    def compare(label,x,y):
        for z in (48.,47.):
            if z not in x or z not in y:
                continue
            for band in x[z]:
                d = shift(x[z][band]-x[49.][band],y[z][band]-y[49.][band])
                vectors.append(dict(pair=label,z=z,band=band,**d))
    for name in ("off","sonic","zero","unit"):
        compare(name+"_16_32",data[4,name],data[5,name])
        if large is not None and name!="off":
            compare(name+"_32_64",data[5,name],data[6,name])
    for b in range(4,4+len(roots)):
        compare(f"unit_zero_{2**b}",data[b,"unit"],data[b,"zero"])
        compare(f"sonic_zero_{2**b}",data[b,"sonic"],data[b,"zero"])
    if prior is not None:
        original = json.loads((prior/"audit.json").read_text())
        replay = {k:v for k,v in states.items() if not k.startswith("64_")}
        if json.loads(json.dumps(replay,allow_nan=False))!=original:
            raise ValueError("Small meshes changed")
        for base in (5,6):
            initial = data[base,"zero"][49.]["0_7"]
            seed = data[4,"zero"][49.]["0_7"]
            if norm(initial-seed)>1.e-6*norm(seed):
                raise ValueError("Initial modes differ across grids")
    write_table("growth.csv",rows)
    write_table("vectors.csv",vectors)
    Path("audit.json").write_text(json.dumps(states,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
