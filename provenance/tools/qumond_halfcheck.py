"""Check the live L8 mass inventory and common-aperture acceleration residual."""
from pathlib import Path
import csv
import json
from itertools import product
import sys
import numpy as np
from qumond_liveparts import owner,measure,close,norm,save

parent,seven,eight=map(Path,sys.argv[1:])
sys.path.insert(0,str(parent/'tests'))
from check_qumond_cosmo_step import records

folder=eight/'l8/seed'
log=(folder/'run.log').read_text()
end=records(log,'RAR_GLOBAL_INVENTORY_V1after_native_birth',33)
start=records(log,'RAR_GLOBAL_INVENTORY_V1before_native_return',33)
elapsed=records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
for tab in (start,end,elapsed):
    np.testing.assert_array_equal(tab[:,0],np.arange(16))
    assert np.isfinite(tab).all()
ref=(seven/'l7/seed/run.log').read_text()
old_time=records(ref,'RAR_QUMOND_EVOLVE_END_V1',5)
close(old_time[:,1],elapsed[::2,1],atol=1e-11,rtol=0)
close(old_time[:,2],elapsed[1::2,2],atol=1e-11,rtol=0)
close(elapsed[:,3],.025,rtol=1e-13,atol=0)
close(end[1::2,1],json.loads(Path('baseline.json').read_text())['scales'],rtol=1e-10,atol=0)
accretion='RAR_NATIVE_SINK_ACCRETION_V1'
debit=np.zeros(16)
if accretion in log:
    acc=records(log,accretion,50)
    debit=np.array([acc[acc[:,0]==j,7].sum() for j in range(16)])
assert min(debit)>=0 and min(end[:,3])>0 and min(end[:,25])>=0
close(end[:,27],end[:,28],rtol=1e-10,atol=0)
total=end[:,3]+end[:,25]+end[:,28]+.1*debit.cumsum()
drift=max(abs(total-start[0,3]))
assert drift<1e-12
print('mass_drift',drift,'stars',end[:,24].tolist(),'sinks',end[:,32].tolist(),flush=True)
with open('prior.csv') as f:
    prior=list(csv.DictReader(f))
center=np.full(3,.53125)
boxes={'pool':(center,.0625)}
for i,offset in enumerate(product((-.015625,.015625),repeat=3)):
    boxes[str(i)]=(center+offset,.03125)
vectors=[]
summary=[]
for j in (0,6,16):
    file=f'composite_epoch_{j:05d}_leaf.tsv'
    with (folder/f'composite_epoch_{2*j:05d}_leaf.tsv').open() as f:
        c,a0,*ext=map(float,next(f).split()[2:])
        assert not any(ext)
        scale=float(next(f).split()[2])
        clock=next(f)
        rows=np.loadtxt(f)
    with (seven/'l7/seed'/file).open() as f:
        close(list(map(float,next(f).split()[2:])),[c,a0,*ext],rtol=1e-10,atol=0)
        close(float(next(f).split()[2]),scale,rtol=1e-10,atol=0)
        check=next(f).split()
        assert int(clock.split()[2])==max(0,j-1) and int(check[2])==max(0,j//2-1)
        close(float(check[3]),float(clock.split()[3]),atol=1e-11,rtol=0)
        if not j:
            old=np.loadtxt(f)
            np.testing.assert_array_equal(rows[owner(rows,256),6],old[owner(old,256),6])
    assert np.all(np.isfinite(rows)) and (rows[:,1]==8).sum()==1000*8
    def previous(name,k):
        matches=[a for a in prior if a['mesh']==name and a['box'].isdigit()
                 and int(a['n'])==256 and int(a['epoch'])==j]
        assert [int(a['box']) for a in matches]==list(range(8))
        return np.array([[float(a[k+i]) for i in 'xyz'] for a in matches])
    scale_g=norm(previous('original','direct'))
    data=[]
    for n in (256,512):
        fields=measure(rows,n,c,a0,boxes)
        for name,matrix in fields.items():
            row=dict(epoch=j,box=name,n=n)
            for key,val in zip(('compiled','projected','direct'),matrix):
                row.update({key+axis:v for axis,v in zip('xyz',val)})
            vectors.append(row)
        data.append(np.stack([fields[str(i)] for i in range(8)],axis=1))
    compiled,proj,direct=data[1]
    close(proj,direct,atol=1e-14,rtol=0)
    if j==0:
        close(data[0][2],previous('original','direct'),atol=1e-15,rtol=0)
    err=compiled-direct
    with open('old.csv') as f:
        old=np.array([[float(a[k]) for k in 'xyz'] for a in csv.DictReader(f) if int(a['epoch'])==j])
    assert old.shape==(8,3)
    if not j:
        close(old,direct,atol=1e-15,rtol=0)
    result=dict(epoch=j,bulk=np.sqrt(8)*norm(err.mean(0))/scale_g,
                differential=norm(err-err.mean(0))/scale_g,total=norm(err)/scale_g,
                shift=norm(direct-data[0][2])/scale_g,source_change=norm(direct-old)/scale_g,
                max_local=max(norm(x)/norm(y) for x,y in zip(err,direct)))
    print(result,flush=True)
    summary.append(result)
save('vectors.csv',vectors)
save('rms.csv',summary)
