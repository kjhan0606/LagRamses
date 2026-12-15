"""Independent remap checks for a fresh dense cosmological seeded pair."""
import numpy as np
from check_qumond_cosmo_step import records
from check_qumond_regrid_step import force_change
from rar_native_particles import epoch
from qumond_remap_stages import stage_change
from rar_amr_remap_inventory import compare, read_leaf_table


def audit_remap(run, text, times, scales):
    steps = len(times)
    pubs = records(text,"RAR_QUMOND_PUBLICATION_V1",10)
    changed = records(text,"RAR_QUMOND_REGRID_V1",6)
    by_step = {int(row[0]):row for row in changed}
    if not by_step or len(by_step)!=len(changed) or len(pubs)!=1+2*steps+len(changed):
        raise ValueError("Unexpected number of mesh or field transactions")
    fixed = run.parents[1]/"qumond_seed_1753065"/run.name
    initial = "composite_epoch_00000_leaf.tsv"
    if (fixed/initial).read_bytes()!=(run/initial).read_bytes():
        raise ValueError("Initial mesh and gravity differ from fixed reference")
    changes = []
    idx = 1
    for k in range(steps):
        count = 2+int(k in by_step)
        rows = pubs[idx:idx+count]
        np.testing.assert_allclose(rows[:,:2],np.tile([k,times[k]],(count,1)),atol=1e-13,rtol=0)
        if k in by_step:
            _,t,created,destroyed,n0,n1 = by_step[k]
            if n1-n0!=7*(created-destroyed) or tuple(rows[:2,2])!=(n0,n1):
                raise ValueError("Leaf count discrepancy")
            paths = [run/f"gas_regrid_{k:05d}_{side}.tsv" for side in ("before","after")]
            remap = compare(*paths)
            if remap["epoch"]["step"]!=k or len(remap["fields"])!=18:
                raise ValueError("Remap epoch or gas field count")
            np.testing.assert_allclose([t,remap["epoch"]["time"],remap["epoch"]["aexp"]],
                                       [times[k],times[k],scales[k]],rtol=1e-13,atol=0)
            errors = [f["sum_local_absolute_changes_over_initial_magnitude"] for f in remap["fields"].values()]
            if any(e is None or e>1e-11 for e in errors):
                raise ValueError("Nonconservative local gas remap",errors)
            fields,rosters = [],[]
            for j,path in enumerate(paths,idx):
                gas = read_leaf_table(path)[2]
                leaves = np.loadtxt(run/f"composite_epoch_{j:05d}_leaf.tsv",ndmin=2)
                width = leaves[:,5]
                keys = list(zip(leaves[:,1],*np.floor(leaves[:,2:5]/width[:,None]).T))
                if set(keys)!=gas.keys() or len(keys)!=len(gas):
                    raise ValueError("Mismatched gas and gravity geometry")
                stars,ds,_ = epoch(run/f"particles_epoch_{j:05d}.tsv",leaves,"baryon")
                bh,db,_ = epoch(run/f"sinks_epoch_{j:05d}.tsv",leaves,"physical_sink")
                if len(bh)!=1:
                    raise ValueError("Physical BH count")
                rosters.append(np.vstack([stars,bh])[:,:7])
                np.testing.assert_allclose(leaves[:,6],np.array([gas[key][0] for key in keys])/width**3+ds+db,
                                           rtol=1e-12,atol=0)
                fields.append(dict(zip(keys,leaves[:,10:13]*width[:,None]**3)))
            np.testing.assert_array_equal(*rosters)
            force = force_change(*fields)
            gravity = [run/f"composite_epoch_{j:05d}_leaf.tsv" for j in (idx,idx+1)]
            stages = stage_change(gravity,[k,t,scales[k]],force["all"]["rms_change_over_before"])
            changes.append(dict(step=k,created=int(created),removed=int(destroyed),stars=len(stars),
                                max_relative_gas_change=max(errors),force=force,stages=stages))
        idx += count
    return changes
