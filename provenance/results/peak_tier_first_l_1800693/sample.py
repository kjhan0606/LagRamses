"""Read the L14 force on the same set of GRAFIC cells in either gravity model."""
from pathlib import Path
import json
import sys
import numpy as np
from lcdm_g434_trace_density import grid

def sample(root,model,ranks):
    dtype = np.dtype([("xyz","<i4",3),("gas","<f8"),("g","<f8",3)])
    data = []
    for rank in range(1,ranks+1):
        name = root/f"initial_force_{rank:05d}.bin"
        assert (name.stat().st_size-24)%(8*dtype.itemsize)==0
        head = np.fromfile(name,"<f8",3)
        if rank==1:
            units = head
        np.testing.assert_array_equal(units,head)
        data.append(np.fromfile(name,dtype,offset=24))
    a,L,T = units
    assert np.isfinite(units).all() and L>0 and T>0
    np.testing.assert_allclose(a,float(np.float32(.01)),atol=0,rtol=1.e-8)
    u = np.concatenate(data)
    xyz = u["xyz"].astype(np.int64)
    assert ((xyz>=0)&(xyz<16384)).all()
    assert np.all((xyz//2)%4==[1,2,0])
    assert np.isfinite(u["gas"]).all() and np.isfinite(u["g"]).all() and u["gas"].min()>0
    assert np.all((xyz.reshape(-1,8,3)//2)==(xyz[::8,None,:]//2))
    np.testing.assert_array_equal(xyz.reshape(-1,8,3)%2,
        np.broadcast_to((np.arange(8)[:,None]>>np.arange(3))%2,(len(xyz)//8,8,3)))
    q = model in ("q","n")
    om = .0493017 if q else .315
    mask,o = grid(root/"ic13/ic_refmap",99,13,box_mpc_h=100.,omega_m=om)
    # Derive all requested positions independently, including the IC patch offset.
    r = ([1,2,0]-o)%4
    sl = tuple(slice(i,None,4) for i in r)
    expected = np.argwhere(mask.T[sl])*4+r+o
    code = lambda p:np.ravel_multi_index(p.T,(8192,)*3)
    ids = code(xyz[::8]//2)
    assert len(np.unique(ids))==len(ids)
    order = np.argsort(ids)
    key = code(expected)
    idx = np.searchsorted(ids[order],key)
    np.testing.assert_array_equal(ids[order[idx]],key)
    if q:
        assert len(ids)==len(idx)
    take = (8*order[idx,None]+np.arange(8)).ravel()
    cells = xyz[take]
    rho,off = grid(root/"ic14/ic_deltab",99,14,box_mpc_h=100.,omega_m=om)
    p = cells-off
    assert (p>=0).all() and (p<rho.shape[::-1]).all()
    delta = rho[tuple(p.T[::-1])].astype(float)
    fgas = 1. if q else .04930169880390167/.3149999976158142
    ratio = u["gas"][take]/fgas
    err = np.max(np.abs(ratio-(1+delta)))
    np.testing.assert_allclose(ratio,1+delta,rtol=2.e-6,atol=0)
    g = u["g"][take]*(L/100/T**2)
    assert np.isfinite(g).all() and np.std(g,axis=0).min()>0
    record = dict(a=a,length_cm=L,time_s=T,raw_cells=len(u),sampled_cells=len(g),
                  excluded_buffer_cells=len(u)-len(g),max_density_discrepancy=err,
                  rms_peculiar_ms2=np.sqrt(np.mean(np.sum(g*g,axis=1))))
    return cells,delta,g,record

if __name__=="__main__":
    _,_,_,record=sample(Path("."),sys.argv[1],int(sys.argv[2]))
    print(json.dumps(record,indent=2,allow_nan=False))
