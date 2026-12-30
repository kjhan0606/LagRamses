"""Partition frozen AMR face geometry and compare the compiled operator by leaf ID."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from paired_composite import topology


def small():
    path = Path("native/leaf.tsv")
    data = np.loadtxt(path)
    assert data.shape==(1016,13)
    coeff = np.asarray(path.read_text().splitlines()[0].split()[2:],dtype=float)
    face = np.loadtxt("native/faces.tsv")
    l,r,axis = face[:,:3].T.astype(int)-1
    np.testing.assert_equal(face[:,:3].T,[l+1,r+1,axis+1])
    shape = (l,r,axis,face[:,3],face[:,4])
    return data[:,1:10],coeff,shape


def large():
    # Reuse the terminal leaf densities of the completed HLLC gas run.
    raw = np.fromfile("native/entropy.bin","<f8").reshape(-1,5)
    end = raw[raw[:,0]==68]
    assert len(end)==290816 and min(end[:,3])>0.
    level = end[:,1].astype(int)
    n = 2**level
    key = end[:,2].astype(int)
    assert len(np.unique(level.astype(np.int64)*(2**24)+key))==len(end)
    x,y,z = (((key//step)%n+.5)/n for step in (1,n,n*n))
    phase = 2*np.pi*np.stack((x,y,z))
    p = 1.e-7*((.4*np.sin(phase[0]+phase[1]))+np.cos(phase[1]-2*phase[2]))
    q = 2*p + 5.e-8*np.sin(phase[0]-phase[2])
    data = np.column_stack((level,x,y,z,1./n,end[:,3],p,q,np.zeros_like(p)))
    l,r,axis,area = topology(np.column_stack((np.arange(len(data)),data)))
    dist = .5*(data[l,4]+data[r,4])
    return data,np.array([.0015,.0004,0.,.0002,0.]),(l,r,axis,area,dist)


def write_model(label, nproc, full=False):
    data,coeff,faces = (small if label=="native" else large)()
    if full and label=="gas64":
        src=json.loads(Path("native/audit.json").read_text())
        a=src["a_end"]
        h0=float(np.float32(67.36))
        box_mpc=float(np.float32(25/.6736))
        mom=float(np.float32(.0493017))
        # The header length is in Mpc. Match the native cgs time and length
        # conversions before converting the MOND acceleration to code units.
        seconds_per_code_time=a**2/(h0*1.e5/3.08e24)
        cm_per_code_length=a*box_mpc*3.08e24
        a0_code=1.2e-8*seconds_per_code_time**2/cm_per_code_length
        coeff=np.array([1.5*mom*a,a0_code,0.,0.,0.])
    l,r,axis,area,dist = faces
    axes = np.arange(len(l)),axis
    displacement = data[r,1:4]-data[l,1:4]
    wrapped = abs(displacement[axes])>.5
    np.testing.assert_array_equal((displacement-np.rint(displacement))[axes],dist)
    np.testing.assert_array_equal(area,np.minimum(data[l,4],data[r,4])**2)
    np.testing.assert_equal((data[:,4]**3).sum(),1.)
    mixed = data[l,0]!=data[r,0]
    if nproc==1:
        owner=np.zeros(len(data),dtype=int)
    elif nproc==3:
        # Exercise uneven FFT slabs and sums over several subdomains of one parent.
        fine = np.floor(data[:,1:4]/data[:,4].min()).astype(int)
        owner = fine.sum(axis=1) % nproc
        base = np.floor(data[:,1:4]/data[:,4].max()).astype(int)
        pairs = np.unique(np.column_stack([base,owner]),axis=0)
        assert len(pairs)>len(np.unique(base,axis=0))
    else:
        # Choose a plane between the two centres of a nonperiodic
        # coarse/fine x face. A central cut may miss the actual interface.
        ids = np.flatnonzero(mixed & (axis==0) & ~wrapped)
        mid = .5*(data[l[ids],1]+data[r[ids],1])
        cut = mid[np.argmin(abs(mid-.375))]
        cuts = {2:[cut],4:[cut/2,cut,(1.+cut)/2]}[nproc]
        owner=np.searchsorted(cuts,data[:,1])
        assert len(np.unique(owner))==nproc
    shared = owner[l]!=owner[r]
    split = dict(leaves=len(data),faces=len(l),shared=int(shared.sum()),
                 shared_refinement=int((shared&mixed).sum()),shared_periodic=int((shared&wrapped).sum()))
    if nproc>1:
        assert min(split[k] for k in ("shared","shared_refinement","shared_periodic"))>0
    print(label,nproc,split,flush=True)
    Path(f"{label}.{nproc}.json").write_text(json.dumps(split))
    local_index = np.empty(len(data),dtype=int)
    for rank in range(nproc):
        local_index[owner==rank] = np.arange(int(sum(owner==rank)))+1
    for rank in range(nproc):
        local = np.flatnonzero(owner==rank)
        faces_at_rank = (owner[l]==rank)|(owner[r]==rank)
        ll,rr = l[faces_at_rank],r[faces_at_rank]
        ghosts = np.unique(np.r_[ll[owner[ll]!=rank],rr[owner[rr]!=rank]])
        slots = np.r_[local,ghosts]
        lookup = np.full(len(data),-1)
        lookup[slots] = np.arange(len(slots))+1
        integer = lambda x: np.asarray(x,dtype="<i4")
        real = lambda x: np.asarray(x,dtype="<f8")
        with Path(f"{label}.{nproc}.{rank}.bin").open("xb") as output:
            integer([len(local),len(slots),len(ll),label=="native" or full]).tofile(output)
            real(coeff).tofile(output)
            integer(local+1).tofile(output)
            integer(owner[ghosts]).tofile(output)
            integer(local_index[ghosts]).tofile(output)
            real(data[slots,1:4]).tofile(output)
            real(data[slots,4]).tofile(output)
            real(data[local,5:]).tofile(output)
            integer(np.column_stack((lookup[ll],lookup[rr],axis[faces_at_rank]+1))).tofile(output)
            real(np.column_stack((area[faces_at_rank],dist[faces_at_rank]))).tofile(output)


def compare(full=False):
    rows=[]
    for label in (("gas64",) if full else ("native","gas64")):
        data,_,faces = (small if label=="native" else large)()
        weights=data[:,4]**3
        nvalue = 13 if (label=="native" or full) else 7
        def read(count):
            ref = np.empty((len(data),nvalue))
            seen = np.zeros(len(data),dtype=int)
            for rank in range(count):
                path = Path(f"{label}.{count}.{rank}.out")
                with path.open("rb") as f:
                    n = np.fromfile(f,count=1,dtype="<i4").item()
                    ids = np.fromfile(f,count=n,dtype="<i4")-1
                    assert len(np.unique(ids))==n and ids.min()>=0 and ids.max()<len(seen)
                    seen[ids]+=1
                    ref[ids]=np.fromfile(f,dtype="<f8").reshape(n,nvalue)
                meta = json.loads(Path(f"{label}.{count}.{rank}.metrics").read_text())
                assert meta["leaves"]==n
                if label=="native" or full:
                    assert max(meta["residual_newton"],meta["residual_qumond"])<=1.e-9
            np.testing.assert_array_equal(seen,1)
            assert np.isfinite(ref).all()
            return ref
        ref=read(1)
        # The saved fields provide an independent oracle for slopes and phantom
        # density only in the physically solved native case.
        if label=="native":
            np.testing.assert_allclose(ref[:,2],data[:,8],atol=1.e-11*np.max(abs(data[:,8])),rtol=0.)
            source=np.loadtxt("native/leaf.tsv")
            np.testing.assert_allclose(ref[:,4:7],-source[:,10:13],atol=1.e-11*np.max(abs(source[:,10:13])),rtol=0.)
        if full:
            rms=np.sqrt(weights@np.sum(ref[:,10:13]**2,axis=1))
            txt=Path("native/publication.txt").read_text().split()
            expected=float(txt[-1])
            assert int(txt[3])==len(data)
            discrepancy=abs(rms/expected-1.)
            assert discrepancy<2.e-7,(rms,expected,discrepancy)
            print("QUMOND acceleration RMS, replay and native",rms,expected,"relative difference",discrepancy)
        for ranks in ((1,4) if full else (1,2,4)):
            got=read(ranks)
            absolute=abs(got-ref)
            peak=abs(ref).max(axis=0)
            scale=np.maximum(peak,np.finfo(float).tiny)
            relative=absolute.max(axis=0)/scale
            frozen_error=max(relative[:7])
            solved_error=max(relative[7:]) if (label=="native" or full) else 0.
            assert frozen_error<2.e-12 and solved_error<5.e-8, (label,ranks,relative)
            defects = abs(weights@got[:,:3])/(weights@abs(got[:,:3]))
            assert np.max(defects)<2.e-13
            print(label,ranks,"frozen max relative",frozen_error,"solved",solved_error,
                  "maximum integrated defect",np.max(defects),flush=True)
            rows.append(dict(model=label,ranks=ranks,**json.loads(Path(f"{label}.{ranks}.json").read_text()),
                             frozen_max_relative=frozen_error,solved_max_relative=solved_error,
                             integrated_defect=float(np.max(defects))))
    with Path("comparison.csv").open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1]=="prepare":
        for name in ("native","gas64"):
            for ranks in (1,2,4):
                write_model(name,ranks)
    elif sys.argv[1]=="compare":
        compare()
    elif sys.argv[1]=="solve-prepare":
        for ranks in (1,4):
            write_model("gas64",ranks,full=True)
    elif sys.argv[1]=="solve-compare":
        compare(full=True)
    else:
        raise ValueError("Choose prepare or compare")
