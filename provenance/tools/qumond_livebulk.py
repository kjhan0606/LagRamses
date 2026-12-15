"""Bulk and differential field errors, plus a fixed-star gravity kick budget."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from qumond_liveparts import save,close,norm


def rms():
    with open('vectors.csv') as f:
        data=list(csv.DictReader(f))
    def fields(j,name,n):
        group=[a for a in data if int(a['epoch'])==j and a['mesh']==name
               and int(a['n'])==n and a['box'].isdigit()]
        assert [int(a['box']) for a in group]==list(range(8))
        return np.array([[[float(a[k+i]) for i in 'xyz'] for a in group]
                         for k in ('compiled','projected','direct')])
    def diff(x):
        return x-x.mean(0)
    rows=[]
    for j in (0,6,16):
        base=fields(j,'original',256)
        scale=norm(base[2])
        for name in ('original','extended','nested'):
            c,p,u=fields(j,name,256)
            mid=fields(j,name,128)[2]
            error=c-u
            close(p,u,atol=1e-14,rtol=0)
            bulk=norm(error.mean(0))*np.sqrt(8)/scale
            relative=norm(diff(error))/scale
            close(bulk**2+relative**2,(norm(error)/scale)**2,rtol=1e-12)
            row=dict(epoch=j,mesh=name,bulk=bulk,differential=relative,
                     total=norm(error)/scale,reference_shift=norm(u-mid)/scale,
                     mean_reference=norm(u.mean(0))*np.sqrt(8)/scale,
                     source_difference=norm(diff(u-base[2]))/scale,
                     solver_difference=norm(diff(error-(base[0]-base[2])))/scale,
                     net_difference=norm(diff(c-base[0]))/scale)
            rows.append(row)
            print(j,name,*(round(a,7) for a in list(row.values())[2:]))
    save('rms.csv',rows)


def stars():
    parent,live=map(Path,sys.argv[1:])
    old=json.loads(Path('aperture.json').read_text())
    rows=[]
    for name,root in [('original',parent),('extended',live/'l5'),('nested',live/'l6')]:
        folder=root/'seed'
        index={}
        for step in (1,2):
            a=np.loadtxt(folder/f'particle_step_{step:05d}.tsv',ndmin=2)
            close(a[:,23:26]-a[:,8:11],.5*a[:,4,None]*(a[:,11:14]+a[:,20:23]),atol=1e-15)
            index[step]={int(x[1]):x for x in a}
            assert len(index[step])==len(a)
        final=np.loadtxt(folder/'particles_epoch_00006.tsv')
        ids=[int(x[1]) for x in final if int(x[1]) in index[2] and np.all((x[4:7]>=.5)&(x[4:7]<.5625))]
        assert len(ids)==len(set(ids))==old[name]['particles']
        endpoint={int(x[1]):x for x in final}
        selected=np.array([endpoint[i] for i in ids])
        close(selected[:,3].sum(),old[name]['mass'])
        factor=16*float(np.float32(67.36))/old[name]['a']
        initial=[]
        for i in ids:
            a=index[2][i]
            close(a[23:26],endpoint[i][7:10],atol=1e-14,rtol=0)
            if i in index[1]:
                close(index[1][i][23:26],a[8:11],atol=1e-14,rtol=0)
            initial.append(index[1].get(i,a)[8:11])
        v0=np.array(initial)*factor
        v=selected[:,7:10]*factor
        group=(np.floor(selected[:,4:7]*32)-16)@np.array([1,2,4])
        for k in ([-1]+list(range(8)) if name=='nested' else [-1]):
            sel=group==k if k>=0 else group>=0
            def sigma(x):
                w=selected[sel,3]
                dv=x[sel]-np.average(x[sel],axis=0,weights=w)
                return np.sqrt(np.average(dv**2,axis=0,weights=w))
            if k==-1:
                close(sigma(v),old[name]['pooled_sigma'])
            for axis,start,end,kick in zip('xyz',sigma(v0),sigma(v),sigma(v-v0)):
                assert abs(end-start)<=kick+1e-9
                rows.append(dict(mesh=name,group=k,axis=axis,start=start,end=end,kick=kick))
            print(name,k,max(sigma(v0)),max(sigma(v)),max(sigma(v-v0)))
    save('stars.csv',rows)


if __name__=='__main__':
    rms()
    stars()
