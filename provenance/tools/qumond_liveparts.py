"""Separate same-aperture acceleration differences into source, mesh and averaging."""
import csv
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np
from qumond_remap_fft import owner,uniform

norm=np.linalg.norm
close=np.testing.assert_allclose


def measure(rows,n,c,a0,boxes):
    ids=owner(rows,n)
    field=uniform(rows[ids,6],c,a0)[1]
    count=(rows[:,5]*n)**3
    proj=np.column_stack([-np.bincount(ids.ravel(),weights=f.ravel())/count for f in field])
    result={}
    for label,(pos,width) in boxes.items():
        h=rows[:,5,None]/2
        x=rows[:,2:5]
        weight=np.maximum(0,np.minimum(x+h,pos+width/2)-np.maximum(x-h,pos-width/2)).prod(1)/width**3
        close(weight.sum(),1,rtol=0,atol=1e-13)
        limits=n*np.stack([pos-width/2,pos+width/2])
        np.testing.assert_array_equal(limits,limits.astype(int))
        sl=tuple(slice(int(i),int(j)) for i,j in limits.T)
        direct=np.array([-f[sl].mean() for f in field])
        result[label]=np.stack([weight@rows[:,10:13],weight@proj,direct])
    for k in (0,1,2):
        close(result['pool'][k],np.mean([result[str(i)][k] for i in range(8)],axis=0),
              rtol=1e-11,atol=1e-16)
    return result


def save(name,rows):
    with open(name,'x') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main(parent,live):
    baseline=json.loads(Path('baseline.json').read_text())
    center=np.full(3,.53125)
    boxes={'probe':(np.array(baseline['probe']),.125),'pool':(center,.0625)}
    for i,offset in enumerate(product((-.015625,.015625),repeat=3)):
        boxes[str(i)]=(center+offset,.03125)
    vectors=[]
    pairs=[]
    for j in range(0,17,2):
        ref=None
        for name,root in [('original',parent),('extended',live/'l5'),('nested',live/'l6')]:
            with (root/'seed'/f'composite_epoch_{j:05d}_leaf.tsv').open() as f:
                c,a0,*ext=map(float,next(f).split()[2:])
                assert not any(ext)
                scale=float(next(f).split()[2])
                clock=next(f)
                rows=np.loadtxt(f)
            if ref is None:
                timing=(c,a0,scale,clock)
            assert timing==(c,a0,scale,clock)
            if j:
                close(scale,baseline['scales'][j//2-1],rtol=1e-13)
            data={n:measure(rows,n,c,a0,boxes) for n in ((64,128,256) if j in (0,6,16) else (64,128))}
            if j in (0,16):
                old=baseline['runs'][name][f'probe_{j}']
                close(data[256]['probe'][[0,2]],[old['compiled'],old['direct']],rtol=1e-10,atol=1e-16)
            if ref is None:
                ref=data
            for n in sorted(data.keys()-{64}):
                for box,matrix in data[n].items():
                    compiled,projected,direct=matrix
                    scale_g=norm(direct)
                    assert scale_g>0
                    meta=dict(epoch=j,mesh=name,n=n,box=box)
                    vals=dict(field=norm(compiled-projected)/scale_g,average=norm(projected-direct)/scale_g,
                              total=norm(compiled-direct)/scale_g,shift=norm(direct-data[n//2][box][2])/scale_g)
                    for key,val in zip(('compiled','projected','direct'),matrix):
                        vals.update({key+axis:v for axis,v in zip('xyz',val)})
                    vectors.append(dict(**meta,**vals))
                    if name=='original':
                        continue
                    orig=ref[n][box]
                    delta=matrix-orig
                    source=delta[2]
                    average=delta[1]-delta[2]
                    field=delta[0]-delta[1]
                    close(field+average+source,delta[0],atol=1e-16)
                    if j==0:
                        close(source,0,atol=1e-16)
                    pairs.append(dict(**meta,**{k:norm(y)/norm(orig[2]) for k,y in
                                      zip(('net','source','field','average'),(delta[0],source,field,average))}))
            print(j,name,flush=True,file=sys.stderr)
    save('vectors.csv',vectors)
    save('pairs.csv',pairs)
    for j in (0,6,16):
        for name in ('original','extended','nested'):
            group=[a for a in vectors if a['epoch']==j and a['n']==256 and a['mesh']==name]
            pool=next(a for a in group if a['box']=='pool')
            small=[a for a in group if a['box'].isdigit()]
            assert len(small)==8
            print(j,name,'pool',*(round(pool[k],7) for k in ('total','field','average','shift')),
                  'max_child',*(round(max(a[k] for a in small),7) for k in ('total','field','average','shift')))
        for a in pairs:
            if a['epoch']==j and a['n']==256 and a['box']=='pool':
                print(j,a['mesh'],'vs_original',*(round(a[k],7) for k in ('net','source','field','average')))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
