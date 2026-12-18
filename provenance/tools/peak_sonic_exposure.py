"""Local minmod velocity jumps relative to sound speed in a saved state."""
from pathlib import Path
import json
import sys
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC


def extract(mode):
    zoom=mode in ('early','qzoom','zoom')
    lcdm=mode in ('l','early','zoom')
    level=14 if zoom else 8
    n=2**level
    meta=json.loads(Path('target.json').read_text())
    assert meta["site"]=="l_PP"
    centre=np.array(meta["shifted_box"])*n if zoom else np.array(meta["original_xyz"])+.5
    radius=64 if zoom else 32
    width=radius+3
    shape=(2*width+1,)*3
    data=np.full((5 if lcdm else 8,)+shape,np.nan)
    count=np.zeros(shape,dtype=int)
    path=Path("run/output_00001/data_00001.h5")
    with h5py.File(path) as h:
        def attr(k):
            return np.asarray(h["header"].attrs[k]).item()
        a,box,h0,om=map(attr,("aexp","boxlen_ini","h0","omega_m"))
        np.testing.assert_allclose([box,h0,om],[100.,67.36,.315 if lcdm else .0493017],rtol=1e-6)
        epoch=.01007596192292711 if mode in ("early","qzoom") else .020007157295234
        np.testing.assert_allclose(a,epoch,rtol=1e-9,atol=0)
        units=physical_units(path,a,box,h0,om)
        key=f"level_{level}"
        grid=h["amr"][key]
        fields=[h["hydro"][key][f"uold_{i}"] for i in range(1,6)]
        if not lcdm:
            fields.extend(h["gravity"][key][f"f_{i}"] for i in range(1,4))
        for start in range(0,len(grid["xg_1"]),32768):
            sl=slice(start,start+32768)
            block=slice(8*start,8*sl.stop)
            xyz=np.column_stack([grid[f"xg_{k}"][sl] for k in (1,2,3)])
            cells=(grid_parent_coordinates(xyz,level)[:,None,:]*2+CHILD_BITS).reshape(-1,3)
            off=(cells-np.floor(centre).astype(int)+n//2)%n-n//2
            keep=(np.abs(off)<=width).all(1)&(grid["son_flag"][block]==0)
            if not keep.any():continue
            idx=tuple((off[keep]+width).T)
            np.add.at(count,idx,1)
            for dest,source in zip(data,fields):
                dest[idx]=source[block][keep]
    assert count.max()==1
    return data,centre%1,units,a,level,radius


def slopes(v):
    dv2=0.
    divergence=0.
    for k in range(3):
        left=v-np.roll(v,1,k+1)
        right=np.roll(v,-1,k+1)-v
        slope=np.where(left*right>0,np.sign(left)*np.minimum(abs(left),abs(right)),0.)
        dv2=dv2+(slope**2).sum(0)
        divergence=divergence+slope[k]
    return np.sqrt(dv2),divergence


def measure(mode):
    fields,offset,units,a,level,radius=extract(mode)
    rho=fields[0]
    velocity=units.box_kpc*M_PER_KPC/units.time_seconds/1000
    v=fields[1:4]/rho
    cs2=(5/3)*(2/3)*(fields[4]/rho-.5*(v*v).sum(0))
    good=np.isfinite(rho)
    assert np.isfinite(fields[:,good]).all() and rho[good].min()>0 and cs2[good].min()>1.e-20
    valid=good.copy()
    for axis in range(3):
        for step in (-1,1):
            valid&=np.roll(good,step,axis)
    dv,div=slopes(v)
    alpha=np.sqrt(cs2)/np.maximum(dv,1e-100)
    hit=alpha<1.
    x=np.indices(rho.shape,dtype=float)-(radius+3)+(.5-offset)[:,None,None,None]
    r2=np.sum(x*x,axis=0)
    report=dict(mode=mode,aexp=a,dx_kpc=units.box_kpc/2**level,level=level)
    for rad in (radius//4,radius//2,radius):
        sphere=r2<rad**2
        use=sphere&valid
        assert use.any()
        m=rho[use]
        w=m/m.sum()
        f=np.minimum(1.,alpha[use])
        d=div[use]*velocity
        s=dv[use]*velocity
        rms=lambda y:float(np.sqrt(np.sum(w*y**2)))
        t=dict(covered=int(use.sum()),missing=int((sphere&~use).sum()),hit=int(hit[use].sum()),
               mass_fraction=float(w@hit[use]),slope_rms_kms=rms(s),limited_rms_kms=rms(s*f),
               sonic_rms_kms=rms(np.sqrt(cs2[use])*velocity),divergence_rms_kms_per_cell=rms(d),
               divergence_change_rms_kms_per_cell=rms(d*(1-f)))
        if len(fields)==8:
            g=np.linalg.norm(fields[5:,use],axis=0)*units.box_kpc*M_PER_KPC/units.time_seconds**2
            t.update(acceleration_rms_ms2=rms(g),hit_force_power_fraction=float(w@(hit[use]*g*g)/(w@(g*g))))
        report[str(rad)]=t
    return report


if __name__=="__main__":
    x=np.indices((5,)*3,dtype=float)
    v=np.stack([2*x[0]-x[1],x[1],-3*x[2]])
    d,t=slopes(v+20.)
    np.testing.assert_allclose(d[1:-1,1:-1,1:-1],np.sqrt(15.))
    np.testing.assert_allclose(t[1:-1,1:-1,1:-1],0.)
    print(json.dumps(measure(sys.argv[1]),indent=2,allow_nan=False))
