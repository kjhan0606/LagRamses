"""Compare every published leaf across identically initialized MPI runs."""
import json
import re
from pathlib import Path
import numpy as np


def records(log, key, width):
    return np.asarray([[float(s) for s in part.split()[:width]]
                       for part in log.split(key)[1:]]).reshape(-1,width)


def fields(path, epoch, ranks=4):
    paths = sorted(path.glob(f"composite_epoch_{epoch:05d}_rank*_leaf.tsv"))
    assert len(paths)==ranks
    values = np.vstack([np.loadtxt(f,ndmin=2) for f in paths])
    assert np.isfinite(values).all() and values.shape[1]==13
    return values[np.lexsort(values[:,1:5].T)]


def relative(a,b,vol):
    return float(np.sqrt(np.sum(vol[:,None]*(a-b)**2)/np.sum(vol[:,None]*a*a)))


def audit(root=Path("."), stellar=False):
    control,candidate = root/"control",root/"candidate"
    logs = [(d/"rank_0.log").read_text() for d in (control,candidate)]
    assert "RAR_QUMOND_REGRID_SECANT_V1" not in logs[0]
    pubs = [records(log,"RAR_QUMOND_PUBLICATION_V1",10) for log in logs]
    resets = [records(log,"RAR_QUMOND_MPI_REGRID_V1",4) for log in logs]
    np.testing.assert_array_equal(*resets)
    np.testing.assert_array_equal(pubs[0][:,:3],pubs[1][:,:3])
    guesses = records(logs[1],"RAR_QUMOND_REGRID_GUESS_V1",2)
    np.testing.assert_array_equal(guesses,records(logs[0],"RAR_QUMOND_REGRID_GUESS_V1",2))
    np.testing.assert_array_equal(guesses,resets[0][:,:2])
    assert len(guesses) >= 2 and np.any(resets[0][:,2]!=resets[0][:,3])
    for a in pubs:
        assert np.isfinite(a).all() and a[-1,0]==7 and a[:,5:7].max()<=1.e-9
        assert a[:,7].max()<=1.e-12
    ids = []
    for prefix,(step,t,old,n) in zip(logs[1].split("RAR_QUMOND_REGRID_GUESS_V1")[:-1],resets[0],strict=True):
        idx = prefix.count("RAR_QUMOND_PUBLICATION_V1") + (ids[-1] if ids else 0)
        np.testing.assert_array_equal(pubs[1][idx,:3],[step,t,n])
        assert pubs[0][idx-1,2]==old
        ids.append(idx)
    key = "RAR_QUMOND_REGRID_SECANT_V1"
    updates = records(logs[1],key,4)
    follow = [logs[1][:m.start()].count("RAR_QUMOND_PUBLICATION_V1")
              for m in re.finditer(key,logs[1])]
    if stellar:
        assert not follow
        for log in logs:
            flags = [s.split()[3] for s in log.split("RAR_QUMOND_SOURCE_GENERATION_V1")[1:]]
            assert len(flags)==len(pubs[0])
            assert all(flags[i+1]=="T" and pubs[0][i+1,1]==pubs[0][i,1] for i in ids)
    else:
        assert len(follow)>=2
        assert follow==[i+1 for i in ids if i+1<len(pubs[0])]
    for idx,(step,t,previous,ratio) in zip(follow,updates,strict=True):
        np.testing.assert_allclose(pubs[1][idx,:2],[step,t],rtol=0.,atol=1.e-11)
        assert 0.<ratio<=2. and t>previous
        np.testing.assert_allclose(ratio,1.,rtol=1.e-10)
        assert idx>0 and abs(pubs[1][idx-1,1]-previous)<1.e-11
        assert any(i<idx and abs(pubs[1][i,1]-previous)<1.e-11 for i in ids)
    rows = []
    for i in range(len(pubs[0])):
        a,b = fields(control,i),fields(candidate,i)
        np.testing.assert_array_equal(a[:,1:6],b[:,1:6])
        assert len(a)==pubs[0][i,2]
        vol = a[:,5]**3
        np.testing.assert_allclose(vol.sum(),1.,rtol=1.e-12,atol=0.)
        diff = {k:relative(a[:,lo:hi],b[:,lo:hi],vol) for k,lo,hi in
                (("density",6,7),("newtonian",7,8),("qumond",8,9),("phantom",9,10),("force",10,13))}
        rows.append(dict(epoch=i,step=int(pubs[0][i,0]),leaves=len(a),rebuild=i in ids,predicted=i in follow,
                         iterations=[list(map(int,p[i,3:5])) for p in pubs],**diff))
    peak = {k:max(r[k] for r in rows) for k in diff}
    result = dict(epochs=rows,maximum_relative_l2=peak,
                  peak_residual=[p[:,5:7].max() for p in pubs],
                  predictor_iterations=[int(p[follow,3:5].sum()) for p in pubs],
                  total_iterations=[int(p[:,3:5].sum()) for p in pubs],
                  regrid_iterations=[int(p[ids,3:5].sum()) for p in pubs])
    Path("stellar_guard.json" if stellar else "comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    assert peak["force"]<1.e-6 and peak["density"]<1.e-7
    if stellar:
        assert max(peak.values())==0.
    print("STELLAR_GUARD_VERIFIED" if stellar else "DELTA_PAIR_VERIFIED")


if __name__=="__main__":
    audit(Path("stellar"),stellar=True)
    audit()
