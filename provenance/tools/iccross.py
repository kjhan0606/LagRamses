"""Vary force mesh origin independently of the centre used to place the six rings."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from ic5152 import (maps,project,fields,position,read,save,ROOT,R,RAYS,SCALE,positions,ROT,
                    dm_v2,halo_parameters,M_PER_KPC,empirical_rar)
from icjoint import maxgap

def main(folder,parent):
    lv = position(next(r for r in read(ROOT/'lvhis_1759922/screen.csv') if r['id']=='78'))
    s4 = position(read(folder/'ic5152.csv')[0])
    centres = dict(LVHIS=lv,S4G=s4)
    theta = RAYS*np.pi/32
    unit = np.stack([np.cos(theta),np.sin(theta)])[:,None,None,:,:]
    base = unit*R[None,:,:,None,None]*SCALE
    out = []
    box,n = 16,256
    delta = positions(s4,lv,ROT)*SCALE
    np.testing.assert_allclose(delta,-positions(lv,s4,ROT)*SCALE,atol=1e-5)
    print('S4G relative to LVHIS, kpc',delta)
    origins = dict(LVHIS=np.zeros(2),S4G=delta)
    with np.load(parent/'fields.npz') as saved:
        for grid,star,gas,f in maps(folder,4):
            s,g = project(star,box,n),project(gas,box,n)
            for ml in (.5,.7):
                mass = s*(ml/.5)
                bn,qn = fields(mass,g,box,n,return_planes=True)
                halo = halo_parameters(mass.sum(),0.,0.)
                for name in centres:
                    xy = base+(origins[name]-origins[grid])[:,None,None,None,None]
                    coord = (n-1)/2+xy*n/box
                    assert coord.min()>0 and coord.max()<n-1
                    def radial(field):
                        values = np.stack([map_coordinates(plane,coord,order=1) for plane in field])
                        return -(values*unit).sum(axis=0)
                    b,q = radial(bn),radial(qn)
                    if grid==name:
                        for k,arr in [('b',b),('q',q)]:
                            np.testing.assert_allclose(saved[f'{grid}_{ml}_{k}'],arr,atol=1e-23,rtol=1e-10)
                    assert np.min(b)>0
                    for anchor in centres:
                        dr = base+(origins[name]-origins[anchor])[:,None,None,None,None]
                        dist = np.linalg.norm(dr,axis=0)
                        h = dm_v2(dist,*halo)*1e6/(dist*M_PER_KPC)*(unit*dr).sum(axis=0)/dist
                        for j,r in enumerate(R):
                            a,t,c = np.log(r)
                            w = np.array([(t-c)/(c-a),1,(a-t)/(c-a)])
                            def bend(y):
                                return w@(y[j,:,0]-y[j,:,1]).mean(axis=1)
                            if anchor==name:
                                np.testing.assert_allclose(bend(h),0,atol=1.e-23)
                            out.append(dict(grid=grid,ml=ml,ring=name,halo=anchor,mid=r[1],
                                            dex=maxgap(b[j]),gap=bend(q-b-h),halo_odd=bend(h),
                                            excess=bend(q-empirical_rar(b))))
    assert len(out)==32
    save('crossed.csv',out)
    for mid in (168,184):
        for key in centres:
            rows = [v for v in out if v['mid']==mid and v['ring']==key]
            for col in ('dex','gap','excess'):
                vals = [v[col] for v in rows]
                print(mid,key,col,min(vals),max(vals))

if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
