"""Quantify lost angular momentum and shape information in L10 block means."""
import json
from pathlib import Path
import sys
import numpy as np
from g480_pair import field
from g480_torque import lattice, angle, moment, read, write

norm = np.linalg.norm


def shape(x):
    a = x.reshape(-1,3)
    a = a-a.mean(0)
    s = a.T@a/len(a)
    return s-np.eye(3)*np.trace(s)/3


def assess(x,v):
    a,b = x.mean(2),v.mean(2)
    j = moment(x,v)
    sub = np.cross(x-a[:,:,None],v-b[:,:,None]).mean((0,1,2))
    np.testing.assert_allclose(j,moment(a,b)+sub,rtol=1e-9,atol=1e-15)
    q = shape(x)
    np.testing.assert_allclose(q,shape(a)+shape(x-a[:,:,None]),rtol=1e-9,atol=1e-15)
    return j,q,moment(a,b),shape(a)


def test():
    x = np.random.default_rng(480).normal(size=(3,5,8,3))
    v = np.cross([0.,0.,1.],x)
    j,q,*_ = assess(x,v)
    np.testing.assert_allclose(j[2],np.var(x.reshape(-1,3)[:,:2],axis=0).sum())
    np.testing.assert_allclose(assess(x+7,v-5)[1],q,atol=1e-14)
    np.testing.assert_allclose(q.trace(),0,atol=1e-14)


def main(base,labels):
    with np.load(labels) as f:
        cells = f['xyz']
        masks = dict(virial_all=f['virial_votes']==5,inner_any=f['inner_votes']>0)
    keep = masks['virial_all']|masks['inner_any']
    results = {}
    for level,icid,fid in [(11,1758457,1759063),(12,1758504,1759091)]:
        root = base/'initial_conditions'/f'dmo_g480_l{level}_{icid}'
        shift = np.array(json.loads((root/'audit.json').read_text())['shift_xyz'])
        np.testing.assert_array_equal(np.loadtxt(root/'points.txt'),(cells+.5)/256)
        w = 2**(level-10)
        offsets = (np.indices((w,w,w))[::-1].reshape(3,-1).T-(w-1)/2)/2**level
        x = lattice(cells)[keep,:,None,:]+offsets
        v = np.empty_like(x)
        for j,axis in enumerate('xyz'):
            for name,out in [('ic_posc',x),('ic_velc',v)]:
                values = field(root,shift,cells[keep],level,name+axis)
                a = values.reshape(-1,4,w,4,w,4,w).transpose(0,1,3,5,2,4,6).reshape(-1,64,w**3)
                if name=='ic_posc':
                    out[...,j]+=(a/25.).astype('f4')
                else:
                    out[...,j]=a
        actual = read(base/'runs'/f'g480_force_l{level}_{fid}'/'forces.bin',level)[keep,:,7:]
        avg = v.mean(2)
        gain = (actual*avg).sum()/(avg*avg).sum()
        assert gain>0 and norm(actual-gain*avg)<1e-6*norm(actual)
        for key,mask in masks.items():
            take = mask[keep]
            results[level,key] = assess(x[take],v[take])
    rows = []
    for key in masks:
        a,b = results[11,key],results[12,key]
        for idx,kind in enumerate(('spin','shape')):
            low,high = a[idx],b[idx]
            gap = high-low
            compressed = b[idx+2]-a[idx+2]
            rows.append(dict(region=key,kind=kind,relative=norm(gap)/norm(low),
                compressed=norm(compressed)/norm(low),bias_to_gap=norm(compressed-gap)/norm(gap),
                loss11=norm(a[idx+2]-low)/norm(low),loss12=norm(b[idx+2]-high)/norm(high),
                angle_deg=angle(low,high) if idx==0 else None,
                compressed_angle_deg=angle(a[2],b[2]) if idx==0 else None))
    write(Path('shape.csv'),rows)


if __name__=='__main__':
    test()
    main(*map(Path,sys.argv[1:]))
