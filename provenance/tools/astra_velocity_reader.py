"""Validate owner cells and all refinement boundaries before evolution."""
from pathlib import Path
import json,sys,subprocess,shlex
import numpy as np
from astra_velocity_swap import levels,topology,grids,names,data,base

def compile_probe(b):
    src=b/'source/patch/lagRamses'
    s=(src/'qumond_composite_runtime.f90').read_text()
    key='    if(.not.qh_publish)call clean_stop'
    assert s.count(key)==1
    Path('probe.f90').write_text(s.replace(key,Path('astra_velocity_reader.inc').read_text()+key))
    lines=(b/'make.log').read_text().splitlines()
    c,=[shlex.split(x) for x in lines if x.startswith('mpiifx ') and x.endswith(' -o qumond_composite_runtime.o')]
    link,=[shlex.split(x) for x in lines if x.startswith('mpiifx ') and ' -o ramses_final3d ' in x]
    assert link.count('qumond_composite_runtime.o')==1 and not Path('probe.o').is_symlink()
    subprocess.run(c[:c.index('-c')]+['-I'+str(src),'-c','probe.f90','-o','probe.o'],check=True)
    subprocess.run([{'qumond_composite_runtime.o':'probe.o','ramses_final3d':'probe'}.get(x,x) for x in link],check=True)

def audit():
    info=json.loads(Path('swap.json').read_text())
    results={}
    for case in ('original','swap'):
        root=Path(case)
        metrics=[]
        for cpu in range(1,17):
            text=(root/f'rank_{cpu-1}.log').read_text()
            assert 'RAR_QUMOND_PUBLICATION_V1' not in text and 'RAR_QUMOND_EVOLVE_END' not in text
            x=np.array([list(map(float,s.split()[1:])) for s in text.splitlines() if s.startswith('SWAP_READER')])
            assert x.shape==(7,15) and np.isfinite(x).all() and (x[:,0]==cpu).all()
            np.testing.assert_array_equal(x[:,1],list(levels))
            metrics.append(x)
        x=np.asarray(metrics)
        np.testing.assert_allclose(x[:,:,2],info['levels']['8']['header'][7],rtol=1e-12)
        np.testing.assert_allclose(x[:,:,4],info['kms_per_code'],rtol=1e-11)
        np.testing.assert_allclose(x[:,:,3],-76.8464181093036,rtol=1e-13)
        r=x[:,:,5:13].sum((0,1))
        np.testing.assert_allclose(r[[0,5,6,7]],[info['mass'],info['tag_mass'],info['mask_mass'],1],rtol=1e-9,atol=0)
        velocity=r[1:4]*x[0,0,4]/r[0]
        np.testing.assert_allclose(velocity,info['original_kms' if case=='original' else 'saved_kms'],rtol=0,atol=1e-9)
        tmin=x[:,:,13][x[:,:,12]>0].min()
        tmax=x[:,:,14].max()
        assert tmin>0
        np.testing.assert_allclose([tmin,tmax],r[4]/r[0],rtol=1e-7,atol=0)
        results[case]=dict(t=x[0,0,3],a=x[0,0,2],kms_per_code=x[0,0,4],velocity=velocity.tolist(),
                           thermal=[tmin,r[4]/r[0],tmax],moments=r.tolist())
    np.testing.assert_allclose(results['original']['thermal'],results['swap']['thermal'],rtol=1e-7,atol=0)
    refined=None
    max_error=0.
    for lev in levels:
        row=info['levels'][str(lev)]
        h=row['header']
        side=2**lev
        origin=np.rint(np.array(h[4:7])/h[3]).astype(int)
        keep=np.zeros(h[:3][::-1],np.uint8)
        for cpu in range(1,17):
            key=f'keys_{lev:02}_{cpu:02}'
            a=np.fromfile(Path('original')/key,'<i8')
            b=np.fromfile(Path('swap')/key,'<i8')
            np.testing.assert_array_equal(a,b)
            for i in range(0,len(a),262144):
                v=a[i:i+262144]
                j=abs(v)-1
                xyz=np.column_stack((j%side,j//side%side,j//side**2))
                if lev>8:
                    parent=xyz//2-last_origin
                    assert (parent>=0).all() and (parent<refined.shape[::-1]).all()
                    assert refined[tuple(parent.T[::-1])].all()
                xyz-=origin
                assert (xyz>=0).all() and (xyz<h[:3]).all()
                keep[tuple(xyz.T[::-1])]=np.where(v>0,1,2)
        total=8*grids[lev-8]
        assert np.count_nonzero(keep)==total==sum((Path('swap')/f'keys_{lev:02}_{cpu:02}').stat().st_size//8 for cpu in range(1,17))
        assert total==(side**3 if lev==8 else refined.sum()*8)
        refined=keep==2
        last_origin=origin
        assert topology(keep==1)==row['leaf_hash']
        # Bound the change in any coarse-fine velocity jump by twice the
        # maximum pointwise float32 offset error, including buffer cells.
        for j,k in enumerate(names):
            path=Path(f'ic{lev}')/k
            u=data('swap'/path,h)
            v=data(base/'analysis/peak_velocity_swap_1782392'/path,h)
            for sl in range(len(u)):
                max_error=max(max_error,float(np.max(np.abs(u[sl].astype(float)-v[sl]-info['shift_kms'][j]))))
    assert not refined.any() and max_error<2e-5
    results['max_added_interface_jump_bound_kms']=2*max_error
    print(json.dumps(results,indent=2,allow_nan=False))

if len(sys.argv)>1:compile_probe(Path(sys.argv[1]))
else:audit()
