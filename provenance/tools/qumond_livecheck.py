"""Compare three compiled trajectories, with field tests at common positions."""
from pathlib import Path
import sys
import json
import numpy as np
from qumond_fresh_edges import reference, owner

parent,live=map(Path,sys.argv[1:])
sys.path.insert(0,str(parent/'tests'))
from check_qumond_cosmo_step import records

norm=np.linalg.norm
close=np.testing.assert_allclose
initial=None
report={}
probe=np.loadtxt(parent/'seed/sinks_epoch_00006.tsv')[4:7]


def field(rows,c,a0,pos):
    h=rows[:,5,None]/2
    x=rows[:,2:5]
    w=np.maximum(0,np.minimum(x+h,pos+.0625)-np.maximum(x-h,pos-.0625)).prod(1)/.125**3
    close(w.sum(),1,rtol=0,atol=1e-13)
    g=w@rows[:,10:13]
    mid,fine=[reference(rows,n,c,a0,pos,.125)[1] for n in (128,256)]
    return dict(compiled=g.tolist(),direct=fine.tolist(),delta=norm(g-fine)/norm(fine),
                reference_shift=norm(fine-mid)/norm(fine))


for name,folder in [('original',parent),('extended',live/'l5'),('nested',live/'l6')]:
    folder=folder/'seed'
    log=(folder/'run.log').read_text()
    steps=np.arange(8)
    end=records(log,'RAR_GLOBAL_INVENTORY_V1after_native_birth',33)
    start=records(log,'RAR_GLOBAL_INVENTORY_V1before_native_return',33)
    elapsed=records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
    for tab in (start,end,elapsed):
        np.testing.assert_array_equal(tab[:,0],steps)
    if initial is None:
        times=elapsed[:,:4]
        scales=end[:,1]
    np.testing.assert_array_equal(elapsed[:,:4],times)
    np.testing.assert_array_equal(end[:,1],scales)
    birth,=np.flatnonzero(end[:,32]-start[:,32]).tolist()
    np.testing.assert_array_equal(end[:,32],steps>=birth)
    acc=records(log,'RAR_NATIVE_SINK_ACCRETION_V1',50)
    debit=np.array([acc[acc[:,0]==j,7].sum() for j in steps])
    np.testing.assert_array_equal(debit>0,steps>birth)
    close(end[:,27],end[:,28],rtol=1e-10,atol=0)
    close(end[:,28],(steps>=birth)*end[birth,28]+.9*debit.cumsum(),rtol=1e-10,atol=0)
    total=end[:,3]+end[:,25]+end[:,28]+.1*debit.cumsum()
    drift=max(abs(total-start[0,3]))
    assert drift<1e-12
    result=dict(birth_step=birth,birth_a=scales[birth],star_counts=end[:,24].tolist(),
                stellar_mass=end[:,25].tolist(),sink_mass=end[:,28].tolist(),mass_drift=drift)
    for j in (0,16):
        with (folder/f'composite_epoch_{j:05d}_leaf.tsv').open() as stream:
            coeff,a0,*ext=map(float,next(stream).split()[2:])
            assert not any(ext)
            rows=np.loadtxt(stream)
        if not j:
            rho=rows[owner(rows,64),6]
            if initial is None:
                initial=rho
            result["max_initial_density_difference"]=float(abs(rho-initial).max())
            close(rho,initial,rtol=1e-12,atol=0)
        result[f'probe_{j}']=field(rows,coeff,a0,probe)
        if j:
            sink=np.loadtxt(folder/'sinks_epoch_00016.tsv')
            result['position']=sink[4:7].tolist()
            result['body']=field(rows,coeff,a0,sink[4:7])
            close(result['body']['compiled'],sink[10:13],atol=1e-15,rtol=1e-12)
    report[name]=result
    print(name,birth,drift,file=sys.stderr)
print(json.dumps(dict(probe=probe.tolist(),scales=scales.tolist(),runs=report),indent=2,allow_nan=False))
