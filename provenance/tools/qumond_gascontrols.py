"""Compare recorded pre-kick states, retaining failures explicitly."""
import csv
import sys
from pathlib import Path
import numpy as np

original,half,flat=map(Path,sys.argv[1:])
nml='l8/seed/effective.nml'
baseline=(original/nml).read_text()
assert (half/nml).read_text()==baseline.replace('nstepmax=8','nstepmax=16')
assert (flat/nml).read_text()==baseline.replace('&HYDRO_PARAMS','&HYDRO_PARAMS\n slope_type=0')
rows=[]
for root,name,count in ((original,'original',8),(half,'half',16),(flat,'flat',8)):
    path=root/'l8/seed'
    mesh=np.loadtxt(path/'composite_epoch_00000_leaf.tsv')
    mesh=mesh[np.argsort(mesh[:,0])]
    if root==original:
        reference=mesh
    np.testing.assert_array_equal(mesh,reference)
    status='incomplete'
    if (root/'COMPLETE').exists():
        assert (root/'COMPLETE').read_text().strip()=='EIGHT'+name.upper()+'_EXECUTED'
        status='executed'
    with (path/'run.log').open() as stream:
        log=''.join(line for line in stream if any(t in line for t in
                    ('RAR_QUMOND_EVOLVE_END_V1','*** DIAG','Run completed')))
    completed=log.count('RAR_QUMOND_EVOLVE_END_V1')
    files=sorted(path.glob('gravity_kicks_*.tsv'))
    if status=='executed' and len(files)==count+1:
        last=files.pop()
        assert last.name==f'gravity_kicks_{count:05d}.tsv'
        with files[0].open('rb') as f:
            header=f.readline()
        assert header.startswith(b'# phase cell level ') and last.read_bytes()==header
    assert len(files) in (completed,completed+1) and 0<len(files)<=count
    if status=='executed':
        assert completed==count and '*** DIAG' not in log and 'Run completed' in log
    for j,file in enumerate(files):
        assert file.name==f'gravity_kicks_{j:05d}.tsv'
        a=np.loadtxt(file)
        a=a[a[:,0]==0]
        a=a[np.argsort(a[:,1])]
        np.testing.assert_array_equal(a[:,1:3],mesh[:,:2])
        assert a.shape==(31704,17) and np.isfinite(a).all()
        assert (a[:,4]>1e-10).all() and (a[:,5]==.2/count).all()
        def eint(k):
            return a[:,k+3]-(a[:,k:k+3]**2).sum(1)/2/a[:,4]
        e=eint(9)
        np.testing.assert_allclose(e,eint(13),rtol=0,atol=1e-15)
        if root==original:
            if j!=7:
                assert min(e)>0
                continue
            target=e<=0
            assert target.sum()==43
        if status=='executed':
            assert min(e)>0
        rows.append(dict(run=name,status=status,completed=completed,step=j+1,
                         elapsed=.4*(j+1)/count,min_all=min(e),min_target=min(e[target]),
                         min_other=min(e[~target]),negative=int((e<=0).sum()),
                         negative_target=int((e[target]<=0).sum()),cell=int(a[e.argmin(),1])))
    print(rows[-1],flush=True)
with open('controls.csv','x') as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
