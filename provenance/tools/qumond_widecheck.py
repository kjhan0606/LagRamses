"""Match by physical position rather than grid ID after widening two axes."""
import sys
from pathlib import Path
import csv
import numpy as np

def read(root,wide):
    path=root/'l8/seed'
    with (path/'run.log').open() as stream:
        log=''.join(line for line in stream if any(t in line for t in
                    ('RAR_QUMOND_EVOLVE_END_V1','*** DIAG','Run completed')))
    done=log.count('RAR_QUMOND_EVOLVE_END_V1')
    status='incomplete'
    if (root/'COMPLETE').exists():
        assert done==8 and '*** DIAG' not in log and 'Run completed' in log
        assert (root/'COMPLETE').read_text().strip()=='EIGHTWIDE_EXECUTED'
        status='executed'
    mesh=np.loadtxt(path/'composite_epoch_00000_leaf.tsv')
    mesh=mesh[np.argsort(mesh[:,0])]
    assert len(mesh)==(34784 if wide else 31704)
    sel=mesh[:,1]==8
    u=mesh[sel,2:5]*256-.5
    pos=u.astype(int)
    np.testing.assert_array_equal(u,pos)
    lo=np.array([124,124,126] if wide else [126]*3)
    assert (pos.min(0)==lo).all() and (pos.max(0)==271-lo).all()
    assert len(np.unique(pos,axis=0))==len(pos)==(11520 if wide else 8000)
    print('wide',wide,status,'completed',done,flush=True)
    steps=[]
    files=sorted(path.glob('gravity_kicks_*.tsv'))
    count=8
    if status=='executed' and len(files)==count+1:
        last=files.pop()
        assert last.name==f'gravity_kicks_{count:05d}.tsv'
        with files[0].open('rb') as f:
            header=f.readline()
        assert header.startswith(b'# phase cell level ') and last.read_bytes()==header
    for j,file in enumerate(files):
        assert file.name==f'gravity_kicks_{j:05d}.tsv'
        a=np.loadtxt(file)
        a=a[a[:,0]==0]
        a=a[np.argsort(a[:,1])]
        np.testing.assert_array_equal(a[:,1:3],mesh[:,:2])
        assert np.isfinite(a).all() and (a[:,4]>1e-10).all() and (a[:,5]==.025).all()
        e=a[:,12]-(a[:,9:12]**2).sum(1)/2/a[:,4]
        np.testing.assert_allclose(e,a[:,16]-(a[:,13:16]**2).sum(1)/2/a[:,4],atol=1e-15,rtol=0)
        if status=='executed':
            assert min(e)>0
        steps.append((e[sel],int((e<=0).sum()),min(e)))
    assert len(steps)==8 and done in (7,8)
    return pos,mesh[sel,6],steps

x,d,base=read(Path(sys.argv[1]),False)
y,g,test=read(Path(sys.argv[2]),True)
ids={tuple(row):i for i,row in enumerate(y)}
idx=np.array([ids[tuple(row)] for row in x])
np.testing.assert_array_equal(d,g[idx])
target=base[-1][0]<=0
assert target.sum()==43
layers=[]
pairs=[]
for name,p,series,which in [('base',x,base,np.arange(len(x))),('wide',y,test,idx)]:
    dist=np.minimum(p-128,143-p)
    for step,(energy,count,extreme) in enumerate(series,1):
        e=energy[which]
        for zone,mask in [('outside',dist.min(1)<0),('interior',dist.min(1)>0),
                          ('xy_only',(dist[:,:2].min(1)==0)&(dist[:,2]>0)),
                          ('z_only',(dist[:,:2].min(1)>0)&(dist[:,2]==0)),
                          ('xy_and_z',(dist[:,:2].min(1)==0)&(dist[:,2]==0))]:
            layers.append(dict(run=name,step=step,zone=zone,cells=int(mask.sum()),
                               minimum=min(energy[mask]),nonpositive=int((energy[mask]<=0).sum())))
        assert sum(r['cells'] for r in layers[-5:])==len(p)
        row=dict(run=name,step=step,minimum=extreme,nonpositive=count,
                 retained=int((e[target]<=0).sum()),target_min=min(e[target]),
                 changed_mesh_only=int((energy<=0).sum()-(e<=0).sum()))
        pairs.append(row)
        if step==8:
            print(row)
            print([(r['zone'],r['nonpositive']) for r in layers[-5:]])
for file,rows in [('pairs.csv',pairs),('layers.csv',layers)]:
    with open(file,'x') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
