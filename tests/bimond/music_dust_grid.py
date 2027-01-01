"""Compare both evolved G451 dust meshes with independent lagCAMB amplitudes."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import test_chart_fft
from test_dust_grid import bind
from music_modes import decompose, read_periodic
from verify_music_modes import START, END, basis, units
from bimond_shared_dust import SharedDust


def transfer(shell):
    with mp.workdps(260):
        box,mass = units()
        k = 2*mp.pi*mp.sqrt(int(shell))/box
        model = SharedDust(mass,0,k)
        common,relative = basis(shell,False),basis(shell,True)
        initial = common[0]+relative[0]
        a = mp.mpf(START)
        projected = model.ordinary_volume_chart(a,[initial])
        x,v = (sum(projected[s+key][0] for s in ("ordinary","twin"))/2
               for key in ("_count","_dz_dtau"))
        q = np.array([-x/(k*box),a*a*v/box,-initial[2]/(k*box),initial[3]/box],float)
        exact = common[2]+relative[2]
        final = relative[1]
        diff = np.array([-final[2]/(k*box),final[3]/box],float)
        return int(shell),q,exact,diff,relative[3]


def relative(a,b):
    # Normalize separately for each sector and field.
    u = a.reshape(-1,2,10)
    v = b.reshape(-1,2,10)
    return np.linalg.norm(u-v,axis=0)/np.linalg.norm(v,axis=0)


def verify(modes,tables):
    box,mass = map(float,units())
    lo,hi = float(START),float(END)
    n = 32
    xyz,phase,initial = modes.attach({s:q for s,q,*_ in tables})
    shells,index = np.unique(modes.shell,return_inverse=True)
    np.testing.assert_array_equal(shells,[t[0] for t in tables])
    scale = 2*abs(modes.coefficient[:,None])
    ref = np.stack([t[2] for t in tables])[index]*scale[:,:,None]
    difference = np.stack([t[3] for t in tables])[index]*scale
    if np.any(abs(initial[:,2:]) < np.finfo(float).tiny):
        raise ArithmeticError("Underflow at input")
    _,evolve = bind()
    project,_,_,direct = test_chart_fft.bind()
    expected,actual,replay = np.empty((3,n,n,n,2,10))
    y,split = initial.copy(),initial.copy()

    def advance(a,b,state,field):
        rc = evolve(a,b,mass,box,n,len(xyz),xyz,phase,state,field)
        if rc:
            raise ValueError(f"Failed native mesh evolution {rc}")

    advance(lo,hi,y,actual)
    mid = np.sqrt(lo*hi)
    advance(lo,mid,split,replay)
    advance(mid,hi,split,replay)
    if project(n,len(xyz),xyz,phase,ref,expected):
        raise ValueError("Invalid lagCAMB reference")
    sites = np.random.default_rng(451).integers(0,n,size=(61,3),dtype=np.int32)
    check = np.empty((len(sites),2,10))
    if direct(n,len(sites),len(xyz),sites,xyz,phase,ref,check):
        raise ValueError("Invalid direct projection")
    divergence = sum(n*(actual[...,1+i]-np.roll(actual[...,1+i],1,axis=2-i)) for i in range(3))
    stats = dict(full_mesh_rms=relative(actual,expected).max(),
                 direct_sum_rms=relative(actual[tuple(sites[:,::-1].T)],check).max(),
                 split_mesh_rms=relative(replay,actual).max(),
                 split_state_max=np.max(abs(split/y-1)),
                 final_difference_max=np.max(abs(y[:,2:]/difference-1)),
                 continuity_max=np.max(abs(actual[...,0]+divergence))/np.max(abs(actual[...,0])))
    gain = [t[-1] for t in tables]
    return dict(modes=len(xyz),shells=len(tables),mesh=n,aexp=[lo,mid,hi],
                normalization="regular common and relative endpoint counts 1e-14 per unit noise",
                vacuum=0.,log10_relative_growth=[min(gain),max(gain)],
                ordinary_twin_relative_rms=relative(actual,expected).tolist(),
                errors=stats)


if __name__ == "__main__":
    modes = decompose(read_periodic(sys.argv[1],256),32,8)
    if len(modes.xyz)!=1054 or np.any(modes.coefficient==0):
        raise ValueError("Incomplete G451 harmonics")
    with ProcessPoolExecutor(max_workers=2) as pool:
        result = verify(modes,list(pool.map(transfer,np.unique(modes.shell))))
    print(json.dumps(result,indent=2,allow_nan=False),flush=True)
    if max(result["errors"].values()) > 1.e-9:
        raise ArithmeticError("Failed G451 dust mesh comparison")
