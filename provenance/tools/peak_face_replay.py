"""Reassemble full cells independently from signed face fluxes."""
from pathlib import Path
import json
import numpy as np

def thermal(u):
    assert u[0]>1.e-10 and np.isfinite(u).all()
    return u[4]-0.5*np.dot(u[1:4],u[1:4])/u[0]

def kick(row,dt):
    u=np.asarray(row[:18],float)
    h=0.5*dt*np.asarray(row[18:21],float)
    u[4]+=np.dot(h,u[1:4])+0.5*u[0]*np.dot(h,h)
    u[1:4]+=h*u[0]
    assert thermal(u)>0
    return u

raw=Path("faces.txt").read_text().splitlines()
fluxes=iter(Path("limited.txt").read_text().splitlines())
cells={}
shared={}
pairs=0
for n in range(0,len(raw),7):
    _,i,j,k,t,h,*fields=raw[n].split()
    pos=tuple(map(int,(i,j,k)))
    dt=float(t)
    state=kick(fields,dt)
    final=np.tile(state,(3,1))
    coeff=[]
    max_cfl=0.
    for line in raw[n+1:n+7]:
        _,axis,side,*row=line.split()
        d,s=int(axis),int(side)
        other=kick(row,dt)
        high=np.array(row[21:],float)
        output=next(fluxes).split()
        assert tuple(map(int,output[:5]))==pos+(d,s)
        theta,cfl=map(float,output[5:7])
        assert 0<=theta<=1 and 0<cfl<1
        max_cfl=max(cfl,max_cfl)
        coeff.append(theta)
        low,limited=np.array(output[7:],float).reshape(2,18)
        np.testing.assert_allclose(limited,theta*high+(1-theta)*low,rtol=1e-12,atol=1e-30)
        shift=np.eye(3,dtype=int)[d-1]*s
        neighbour=tuple(map(int,np.asarray(pos)+shift))
        key=tuple(sorted((pos,neighbour)))
        flux=np.stack((high,low,limited))
        final-=s*flux
        if key in shared:
            left,right,sign,weight,previous=shared.pop(key)
            assert sign==-s and weight==theta
            np.testing.assert_array_equal(left,other)
            np.testing.assert_array_equal(right,state)
            np.testing.assert_array_equal(previous,flux)
            pairs+=1
        else:
            shared[key]=(state,other,s,theta,flux)
    energies=list(map(thermal,final))
    assert min(energies[1:])>0 and np.min(final[1:,5:])>=0
    cells[str(pos)]=dict(before=thermal(state),high=energies[0],low=energies[1],
                         limited=energies[2],theta=coeff,max_cfl=max_cfl)
assert next(fluxes,None) is None
assert pairs==len(cells)-1 and 4<=len(cells)<=7
assert np.isclose(cells["(0, 0, 0)"]["high"],-1.1749403976822945e-14,rtol=1e-8,atol=0)
print(json.dumps(dict(shared_pairs=pairs,all_six=pairs==6,cells=cells),indent=2,allow_nan=False))
