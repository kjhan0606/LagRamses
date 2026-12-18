"""Isolate the gravity change on matched baryon-only parent meshes."""
from pathlib import Path
import json
import re
import sys

import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.ndimage import gaussian_filter
from check_qumond_cosmo_step import records
from g434_matched_density import snapshot_density
from peak_parent_pair import compare, read


def history(branch, count, dt=.0425):
    text = Path(branch+".log").read_text()
    # Only use a prefix with a subsequent step in live logs.
    if count:
        marker = re.search(r"RAR_QUMOND_EVOLVE_BEGIN_V1\s+"+str(count)+r"\s",text)
        if not marker:
            raise ValueError("Incomplete requested prefix")
        text = text[:marker.start()]
    flags = re.findall(r"RAR_COMPOSITE_MODEL_V1\s+([TF])\s+(\d+)",text)
    assert set(flags) == {("T" if branch.endswith("q") else "F","0")}
    clocks = records(text,"RAR_QUMOND_EVOLVE_END_V1",5)
    inventory = records(re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*","RAR_GLOBAL_INVENTORY_V1",text),
                        "RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
    fields = records(text,"RAR_QUMOND_PUBLICATION_V1",10)
    for values in (clocks,inventory,fields):
        assert np.isfinite(values).all()
    n = len(clocks)
    assert n > 0 and (not count or n==count)
    for values in (clocks,inventory):
        np.testing.assert_array_equal(values[:,0],np.arange(n))
    assert (inventory[:,21]==256**3).all() and not inventory[:,22:].any()
    assert (inventory[:,7]>0).all() and (np.diff(inventory[:,1])>0).all()
    np.testing.assert_allclose(inventory[:,3],1.,rtol=3e-6,atol=0)
    np.testing.assert_allclose(clocks[:,3],dt,rtol=1e-12,atol=0)
    assert (fields[:,2]==256**3).all() and (fields[:,9]>0).all()
    assert abs(fields[:,5:7]).max()<=1e-9 and abs(fields[:,7]).max()<=1e-12
    # Take the final force logged at each completed step (including refresh).
    last = fields[np.r_[np.diff(fields[:,0])!=0,True]]
    np.testing.assert_array_equal(last[:,0],clocks[:,0])
    np.testing.assert_array_equal(last[:,1],clocks[:,2])
    return clocks[:,:4],inventory[:,1],last[:,9],fields[0,9]


def analyse(count):
    qc,a,qf,q0 = history("q",count)
    nc,b,nf,n0 = history("n",count)
    np.testing.assert_array_equal(qc,nc)
    np.testing.assert_array_equal(a,b)
    np.savetxt("history.tsv",np.column_stack((qc[:,0]+1,a,qf,nf,qf/nf)),delimiter="\t",
               header="completed_steps\ta\tQ_rms_code\tN_rms_code\tratio")
    out = dict(steps=len(a),aexp=a[-1],initial_ratio=q0/n0,last_ratio=qf[-1]/nf[-1],
               prefix_only=bool(count))
    if count:
        return out
    case = read("selection.json")["cases"][0]
    assert len(case["sites"])==54 and case["seed"]==0
    ix = tuple(np.array(case["sites"]).T)
    q,n = (read(k+".json") for k in ("q","n"))
    assert q["initial"]==n["initial"] and q["sites_xyz"]==n["sites_xyz"]==case["sites"]
    assert q["steps"]==n["steps"]==len(a)
    cubes = []
    for branch,report in (("q",q),("n",n)):
        d,meta = snapshot_density(Path(branch+".h5"))
        assert meta==report["saved"] and np.isfinite(d).all() and d.min()>-1
        np.testing.assert_allclose(meta["aexp"],a[-1],rtol=1e-10,atol=0)
        np.testing.assert_allclose(d[ix],report["final"]["contrast"],atol=1e-15,rtol=1e-12)
        cubes.append(d)
    delta = cubes[0]-cubes[1]
    # Use the original force selection's Fourier bands on the evolved difference.
    f = np.rint(np.fft.fftfreq(256)*256).astype(int)
    s = f[:,None,None]**2+f[None,:,None]**2+np.arange(129)**2
    spec = rfftn(delta)
    fields = case["fields"]
    extra = np.array(fields["q_total"])-fields["newton_short"]-fields["newton_long"]
    short = np.array(fields["q_increment"])-fields["newton_short"]
    bands = {"long":(s>0)&(s<16),"short":(s>=16)&(s<=112**2),"higher":s>112**2}
    powers = []
    for name,mask in bands.items():
        change = irfftn(spec*mask)
        powers.append(change.var())
        out[name] = dict(rms=change.std(),median_site=np.median(change[ix]),
                         positive=int((change[ix]>0).sum()),sites=change[ix].tolist())
        if name=="short":
            out[name]["vs_initial_short_force_increment"]=compare(short,change[ix])
    np.testing.assert_allclose(sum(powers),delta.var(),rtol=1e-10,atol=0)
    for name,change in (("contrast",delta),("smoothed",gaussian_filter(delta,1.,mode="wrap"))):
        np.testing.assert_allclose(change[ix],np.subtract(q["final"][name],n["final"][name]),
                                   rtol=1e-10,atol=1e-15)
        out[name] = dict(rms=change.std(),median_site=np.median(change[ix]),
                         positive=int((change[ix]>0).sum()),sites=change[ix].tolist(),
                         vs_initial_force_difference=compare(extra,change[ix]))
    return out


if __name__=="__main__":
    print(json.dumps(analyse(int(sys.argv[1])),indent=2,allow_nan=False))
