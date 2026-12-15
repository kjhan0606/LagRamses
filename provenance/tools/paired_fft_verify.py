"""Compare the accelerated composite solver with archived full-operator solutions."""
import json
from pathlib import Path
import sys
import numpy as np
from paired_growth import load, norm
from paired_sonic import ledger, entropy
from paired_mesh_audit import entropy_change
from paired_harmonics import average, reconstruct, modes, shells, BANDS


def publication(path):
    log=(path/"run/run.log").read_text()
    return np.array([line.split()[:10] for line in log.split("RAR_QUMOND_PUBLICATION_V1")[1:]],float)


def verify(folder,parent,branch,n):
    state,a,_=load(folder,branch,n,.02,base=6,targets=() if n==2 else (48.75,48.5,48.,47.))
    log=(folder/"run/run.log").read_text()
    assert log.count("RAR_QUMOND_FFT_PRECOND_V1")==n+1
    stats,entry=ledger(log,n,True,base=6)
    assert stats["hits"]==0
    cells=np.fromfile(folder/"run/entropy.bin","<f8").reshape(-1,5)
    state.update(stats,**entropy(cells,n,entry,base=6),**entropy_change(cells,n))
    if state["max_abs_mass_drift"]>2.e-12 or state["min_T_over_mu"]<=0:
        raise ValueError("Gas mass or thermal state")
    other=parent/branch
    pub=publication(folder)
    ref=publication(other)[:n+1]
    np.testing.assert_array_equal(pub[:,:3],ref[:,:3])
    if not np.all(pub[:,3]>0) or np.any((pub[:,4]>0)!=(branch=="qumond")):
        raise ValueError("Wrong solver stages")
    delta=np.max(np.abs(pub[:,9]/ref[:,9]-1))
    if delta>1.e-6:
        raise ValueError("Force scale differs")
    history=np.fromfile(folder/"run/gas_base.bin","<f8").reshape(n+1,4105)
    original=np.fromfile(other/"run/gas_base.bin","<f8").reshape(69,4105)[:n+1]
    np.testing.assert_array_equal(history[:,:4],original[:,:4])
    np.testing.assert_array_equal(history[0],original[0])
    diff=np.max(abs(history[:,9:]-original[:,9:]))
    if diff>1.e-9:
        raise ValueError("Common-mesh density drift")
    def pair(raw):
        return [reconstruct(raw[raw[:,0]==t],64) for t in (0,n)]
    old=np.fromfile(other/"run/entropy.bin","<f8").reshape(-1,5)
    np.testing.assert_array_equal(old[old[:,0]==0],cells[cells[:,0]==0])
    init,final=pair(cells)
    if n==68:
        first,baseline=pair(old)
        np.testing.assert_array_equal(first,init)
        state["max_final_absolute_density_change"]=float(np.max(abs(final-baseline)))
        if state["max_final_absolute_density_change"]>1.e-8:
            raise ValueError("Base-grid density drift")
        np.savez_compressed(folder/"density.npz",initial=init,final=final,clock=history[:,:4])
    state.update(max_relative_acceleration_change=float(delta),
                 max_history_density_change=float(diff),
                 iterations=pub[:,3:5].sum(0).tolist(),reference_iterations=ref[:,3:5].sum(0).tolist(),
                 iteration_max=pub[:,3:5].max(0).tolist(),peak_phantom_imbalance=float(abs(pub[:,7]).max()))
    print(json.dumps(state,allow_nan=False,indent=2))


def compare(root,reference):
    result={}
    with np.load(reference/"extended_64.npz") as ref, np.load(reference/"dense_64.npz") as cut:
        def domain(values):
            return modes(average(values,32))
        for model in ("newtonian","qumond"):
            with np.load(root/model/"density.npz") as trial:
                np.testing.assert_array_equal(trial["initial"],ref["initial"])
                np.testing.assert_array_equal(trial["clock"],ref["clock"])
                np.testing.assert_array_equal(trial["clock"],cut["clock"])
                result[model]=(domain(trial["final"]),domain(ref[model]),domain(cut[model]))
        d,old,prior=[u-v for u,v in zip(result["qumond"],result["newtonian"])]
    records=[]
    for lo,hi in BANDS:
        v=(shells(32)>lo**2)&(shells(32)<=hi**2)
        err=norm((d-old)[v])
        restored=norm((old-prior)[v])
        if not 0<=err<restored:
            raise ValueError("Change exceeds the measured initial cutoff effect")
        rows=dict(band=[lo,hi],count=int(v.sum()),old=norm(old[v]),new=norm(d[v]),
                  absolute=err,relative=err/norm(old[v]),cutoff=restored/norm(old[v]),
                  relative_to_cutoff=err/restored)
        for model,(new,original,_) in result.items():
            rows[model]=norm((new-original)[v])/norm(original[v])
        records.append(rows)
    print(json.dumps(records,allow_nan=False,indent=2))


if __name__=="__main__":
    if sys.argv[1]=="compare":
        compare(Path(sys.argv[2]),Path(sys.argv[3]))
    else:
        verify(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
