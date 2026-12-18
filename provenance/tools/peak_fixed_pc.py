"""Compensated accelerations on a common mesh at fixed proper radii."""
import json
from pathlib import Path
import h5py
import numpy as np
from peak_cut13_compare import read, physical_units, M_PER_KPC

centres=(np.indices((7,)*3).reshape(3,-1).T-3)*16
j=np.indices((16,)*3).reshape(3,-1).T-8
d2=np.sum(((j+.5)*2)**2,axis=1)
def measure(g,r,outer):
    assert 0 < r < outer < 17
    def weight(t):
        w=np.maximum(0,1-d2/t**2)**3
        assert w.sum()>0
        return w/w.sum()
    w=weight(r)-weight(outer)
    np.testing.assert_allclose(w.sum(),0,atol=1e-14)
    np.testing.assert_allclose(w@j,0,atol=1e-13)
    return np.array([g[(slice(None),)+tuple((j+p//2+48).T)]@w for p in centres])

epoch=float(Path('epoch.txt').read_text())
early=Path('reference.csv').exists()
if early:
    ref=np.genfromtxt('reference.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
    assert epoch==.01007596192292711
else:
    assert .01007596192292711<epoch<.02
models='lqn' if early else 'l'
fields={}
units={}
radii=(365,729,1000)
for b in models:
    for level in (13,14):
        file=Path(f'{b}{level}/output_00001/data_00001.h5')
        assert file.with_name('info_00001.txt').is_file()
        with h5py.File(file) as h:
            def attr(k):
                return np.asarray(h['header'].attrs[k]).item()
            a=attr('aexp')
            np.testing.assert_allclose(a,epoch,rtol=1e-10,atol=0)
            u=physical_units(file,a,attr('boxlen_ini'),attr('h0'),attr('omega_m'))
            dx=u.box_kpc*1000/16384
            # Check the actual patch's cgs scales independently of the SI parsec.
            mpc_cm=3.08e24  # patch/cuRamses/units.f90
            np.testing.assert_allclose(u.box_kpc*M_PER_KPC*100,
                a*attr('boxlen_ini')*mpc_cm/(attr('h0')/100),rtol=1e-12,atol=0)
            np.testing.assert_allclose(u.time_seconds,a*a*mpc_cm/(attr('h0')*1e5),rtol=1e-12,atol=0)
        units[b+str(level)]=dx
        g=read(b,level,expected_epoch=epoch)
        if early and b=='l':
            for r in (4,8):
                rows=ref[(ref['level']==level)&(ref['radius']==r)&(ref['method']=='amr')]
                np.testing.assert_array_equal(centres,np.stack([rows[k] for k in 'ijk'],1))
                np.testing.assert_allclose(measure(g,r,16),np.stack([rows[k] for k in ('gx','gy','gz')],1),
                                           rtol=1e-10,atol=1e-24)
        for r in radii:
            fields[b,level,r]=measure(g,r/dx,1458/dx)
        del g
np.testing.assert_allclose(list(units.values()),units['l14'],rtol=1e-7,atol=0)
norm=np.linalg.norm
out={}
for r in radii:
    row=out[r]=dict(cells_across_radius_l13=r/(2*units['l13']))
    for b in models:
        x,y=[fields[b,k,r] for k in (13,14)]
        row[b]=dict(relative=norm(x-y)/norm(y),cosine=np.vdot(x,y)/norm(x)/norm(y),
                    rms13=norm(x)/np.sqrt(len(x)),rms14=norm(y)/np.sqrt(len(y)))
    if early:
        for k in (13,14):
            x,y=[fields[b,k,r] for b in 'qn']
            row['qn'+str(k)]=dict(ratio=norm(x)/norm(y),cosine=np.vdot(x,y)/norm(x)/norm(y))
        row['ratio_change']=row['qn13']['ratio']/row['qn14']['ratio']-1
np.savez_compressed('vectors.npz',centres=centres,**{f'{b}{k}_{r}':v for (b,k,r),v in fields.items()})
print(json.dumps(dict(epoch=epoch,dx14_pc=units,outer_pc=1458,inner_pc=out),indent=2,allow_nan=False))
