"""Compare source mass, stellar retention and accelerations at common physical times."""
from pathlib import Path
import csv
import sys
import numpy as np

close=np.testing.assert_allclose
norm=np.linalg.norm

def state(root,step,width):
    folder=root/'l8/seed'
    epoch=2*step
    with (folder/f'composite_epoch_{epoch:05d}_leaf.tsv').open() as f:
        coeff=list(map(float,next(f).split()[2:]))
        a=float(next(f).split()[2])
        header=next(f)
        assert int(header.split()[2])==step-1
        clock=float(header.split()[3])
        m=np.loadtxt(f)
    assert m.shape==(31704,13) and np.isfinite(m).all()
    def particles(tag):
        with (folder/f'{tag}_epoch_{epoch:05d}.tsv').open() as f:
            assert float(next(f).split()[2])==width and next(f)==header
            assert next(f).startswith('# slot')
            first=f.readline()
            if not first:
                return np.empty((0,13))
            f.seek(0)
            p=np.loadtxt(f,ndmin=2)
            assert np.isfinite(p).all() and min(p[:,3])>0 and len(set(p[:,1]))==len(p)
            return p
    stars=particles('particles')
    sinks=particles('sinks')
    assert len(sinks)<=1 and len(stars)>0
    center=np.full(3,.53125)
    def fraction(x):
        offset=abs(x-center)
        overlap=np.clip((.0625+width)/2-offset,0,min(.0625,width))
        return np.prod(overlap/width,axis=1)
    star_mass=stars[:,3].sum()
    deposit=stars[:,3]@fraction(stars[:,4:7])
    sink_deposit=sinks[:,3]@fraction(sinks[:,4:7])
    inside=(abs(m[:,2:5]-center)<.03125).all(1)
    assert inside.sum()==4096 and (m[inside,1]==8).all()
    total=(m[inside,6]*m[inside,5]**3).sum()
    gas=total-deposit-sink_deposit
    assert gas>0 and 0<=deposit<=star_mass
    tagged=(abs(stars[:,4:7]-center)<.03125).all(1)
    local=stars[tagged,3].sum()
    # Independent deposited-mass check using gas density after stellar sources.
    with (folder/f'gravity_kicks_{step:05d}.tsv').open() as f:
        header_line=next(f)
        first=f.readline()
        if first:
            f.seek(0)
            kicks=np.loadtxt(f)
            k=kicks[kicks[:,0]==0]
            k=k[np.argsort(k[:,1])]
            order=np.argsort(m[:,0])
            np.testing.assert_array_equal(k[:,1:3],m[order,:2])
            close(k[:,6:9],m[order,10:13],atol=1e-13,rtol=1e-10)
            close(np.sum(k[inside[order],3])/256**3,gas,atol=1e-12,rtol=0)
    octant=(m[inside,2:5]>center).astype(int)@[4,2,1]
    g=m[inside,10:13]
    vec=np.stack([g[octant==i].mean(0) for i in range(8)])
    entry=dict(a=a,clock=clock,stars=len(stars),stellar_mass=star_mass,local_stars=local,
               stellar_deposit=deposit,sink_deposit=sink_deposit,gas=gas,total=total,
               sinks=len(sinks),width_kpc=width*16000*a,g_rms=norm(vec)/np.sqrt(8))
    return entry,vec,g,sinks[:,4:7],coeff,m[:,:6]

def save(name,rows):
    with open(name,'x') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def compare(settings,steps):
    entries=[]
    deltas=[]
    for step in steps:
        for i,(name,root,mult,width) in enumerate(settings):
            row,vec,g,sink,c,geo=state(root,mult*step,width)
            entries.append(dict(run=name,step=step,**row))
            if i==0:
                ref,v0,g0,s0,c0,geometry=row,vec,g,sink,c,geo
                continue
            np.testing.assert_array_equal(geometry,geo)
            close(c0,c,rtol=1e-9,atol=0)
            close(ref['clock'],row['clock'],atol=1e-11,rtol=0)
            close(ref['a'],row['a'],rtol=1e-10,atol=0)
            diff=dict(run=name,step=step,octants=norm(vec-v0)/norm(v0),cells=norm(g-g0)/norm(g0),
                      stars=row['stellar_mass']/ref['stellar_mass']-1,local=row['local_stars']/ref['local_stars']-1,
                      gas=row['gas']/ref['gas']-1,total=row['total']/ref['total']-1,
                      sink_kpc=norm(sink-s0)*16000*row['a'] if len(sink)==len(s0)==1 else None)
            deltas.append(diff)
            if step==steps[-1]:
                print(name,{k:float(v) if isinstance(v,np.floating) else v for k,v in diff.items()})
    save('states.csv',entries)
    save('changes.csv',deltas)

if __name__=='__main__':
    original,half,flat=map(Path,sys.argv[1:])
    compare([('original',original,1,.125),('half',half,2,.125),('flat',flat,1,.125)],range(1,8))
