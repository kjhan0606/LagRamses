"""Prepare registered velocity-only inputs in the original baryonic centre-of-mass frame."""
import hashlib,json,struct,sys
from pathlib import Path
import h5py,numpy as np
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates, CHILD_BITS

base=Path('/gpfs/kjhan/RAR_QUMOND')
q=base/'runs/peak_dual_series_1782177'
ic=base/'initial_conditions/peak_reference_zoom_1781057'
pilot=base/'runs/peak_dual_series_1776625/output_00001/data_00001.h5'
levels=range(8,15)
names=['ic_velb'+x for x in 'xyz']
grids=[2097152,1251,3600,15783,84689,534766,3764250]

def header(p):
    with p.open('rb') as f:
        raw=f.read(56)
    a,*h,b=struct.unpack('<i3i9fi',raw)
    assert a==b==48
    return raw,h

def data(p,h):
    raw,actual=header(p)
    assert actual==h,p
    x,y,z=h[:3]
    assert p.stat().st_size==56+z*(8+x*y*4)
    record=np.memmap(p,mode='r',offset=56,dtype='<f4',shape=(z,x*y+2))
    assert (record[:,[0,-1]].view('<i4')==4*x*y).all()
    cube=record[:,1:-1].reshape(z,y,x)
    assert np.isfinite(cube).all()
    return cube

def leaves(file,lev,h):
    g=file[f'amr/level_{lev}']
    p=grid_parent_coordinates(np.column_stack([g[f'xg_{i}'][:] for i in (1,2,3)]),lev)
    assert len(p)==grids[lev-8]
    o=np.array(h[4:7])/h[3]
    np.testing.assert_allclose(o,np.rint(o),atol=.002,rtol=0)
    o=np.rint(o).astype(int)
    keep=np.zeros(h[:3][::-1],bool)
    flags=g['son_flag'][:]
    assert len(flags)==8*len(p)
    for s in range(0,len(p),65536):
        ix=np.flatnonzero(flags[s*8:(s+65536)*8]==0)
        xyz=2*p[s+ix//8]+CHILD_BITS[ix%8]-o
        assert (xyz>=0).all() and (xyz<h[:3]).all()
        keep[tuple(xyz.T[::-1])]=True
    assert keep.sum()==(flags==0).sum()
    return keep

def topology(keep):
    return hashlib.sha256(np.packbits(keep).tobytes()).hexdigest()

def prepare():
    meta=json.loads((ic/'summary.json').read_text())
    prior=json.loads((q/'baseline.json').read_text())
    original=np.zeros(3)
    donor=original.copy()
    written=original.copy()
    mass=volume=maskmass=tagmass=nleaf=0
    info={}
    cache=[]
    for lev in levels:
        folder=Path('ic'+str(lev))
        folder.mkdir()
        src=q/folder
        l=ic/f'l/ics/level_{lev:03d}'
        raw,h=header(src/'ic_deltab')
        _,other=header(l/names[0])
        assert h[:8]==other[:8] and h[10:]==other[10:]
        np.testing.assert_allclose(h[7:],[.01,.0493017,.9506983,67.36,.0493017],rtol=1e-6)
        np.testing.assert_allclose(other[8:10],[.315,.685],rtol=1e-6)
        length=h[3]*2**lev
        np.testing.assert_allclose(length*h[10]/100,100,rtol=1e-6)
        if lev==8:
            box=length
            unit=h[10]*box/h[7]
        assert box==length and h[10]*box/h[7]==unit
        expected=set(names+['ic_deltab','ic_refmap']+[f'ic_pvar_{i:05d}' for i in (1,2,3,13,14)])
        assert {x.name for x in src.iterdir()}==expected
        for k in expected-set(names):
            assert header(src/k)[1]==h
            (folder/k).symlink_to(src/k)
        mask=data(src/'ic_refmap',h)
        assert np.array_equal(mask,data(l/'ic_refmap',other))
        assert np.array_equal(mask,data(src/'ic_pvar_00014',h))
        assert (data(src/'ic_pvar_00013',h)==lev/128).all()
        with h5py.File(pilot) as f:
            keep=leaves(f,lev,h)
        assert int(mask.sum(dtype=float))==meta['levels'][str(lev)]['marked']
        # init_time takes omega_m from float32 header, omega_b from the double namelist.
        rho=(1.+data(src/'ic_deltab',h)[keep].astype(float))*.0493017/h[8]
        assert rho.min()>.1
        w=rho/8**lev
        mass+=w.sum()
        maskmass+=w@mask[keep].astype(float)
        tagmass+=w.sum()*lev/128
        volume+=len(w)/8**lev
        nleaf+=len(w)
        info[lev]=dict(header=h,donor_header=other,leaves=len(w),leaf_hash=topology(keep),mass=w.sum())
        for j,k in enumerate(names):
            original[j]+=w@data(src/k,h)[keep].astype(float)
            donor[j]+=w@data(l/k,other)[keep].astype(float)
        cache.append((folder,l,h,other,raw,keep,w))
    assert nleaf==prior['leaves']==47607589 and volume==1
    np.testing.assert_allclose([mass,maskmass,tagmass],[prior[k] for k in ('gas_mass','mask_mass','level_tag_mass')],rtol=1e-8,atol=0)
    shift=(original-donor)/mass
    for folder,l,h,other,raw,keep,w in cache:
        for j,k in enumerate(names):
            v=data(base/"analysis/peak_velocity_swap_1782392"/folder/k,h)
            assert np.array_equal(v,data(l/k,other))
            with (folder/k).open('xb') as out:
                out.write(raw)
                marker=struct.pack('<i',h[0]*h[1]*4)
                for plane in v:
                    out.write(marker)
                    out.write((plane.astype(float)+shift[j]).astype('<f4').tobytes())
                    out.write(marker)
            saved=data(folder/k,h)
            for i,plane in enumerate(v):
                assert np.array_equal(saved[i],(plane.astype(float)+shift[j]).astype('<f4'))
            written[j]+=w@saved[keep].astype(float)
    np.testing.assert_allclose(written,original,atol=1e-6*mass,rtol=0)
    print(json.dumps(dict(levels=info,leaves=nleaf,mass=mass,tag_mass=tagmass,mask_mass=maskmass,
            kms_per_code=unit,original_kms=(original/mass).tolist(),donor_kms=(donor/mass).tolist(),
            shift_kms=shift.tolist(),saved_kms=(written/mass).tolist(),
            residual_momentum_code=((written-original)/unit).tolist()),indent=2,allow_nan=False))

def verify(path):
    info=json.loads(Path('swap.json').read_text())
    with h5py.File(path) as f:
        for lev in levels:
            row=info['levels'][str(lev)]
            assert topology(leaves(f,lev,row['header']))==row['leaf_hash']

if __name__=='__main__':
    if len(sys.argv)==1:prepare()
    else:verify(sys.argv[1])
