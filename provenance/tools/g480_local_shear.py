"""Track shear within L9 octets on the initial mass lattice."""
from pathlib import Path
import sys
import numpy as np
from g480_octets import split, check
from g480_match import samples, interpolate, write

norm = np.linalg.norm


def flags(root,k):
    raw = np.fromfile(root/f'forces_{k+1:04d}.bin',dtype='<f8')[1:].reshape(2930,64,10)
    assert np.all((raw[:,:,1:3]>=0)&(raw[:,:,1:3]<=raw[:,:,:1]))
    tagged = np.any(raw[:,:,1:3]>0,axis=2)
    return tagged.reshape(-1,2,2,2,2,2,2).any(axis=(2,4,6)).reshape(-1,8)


def stats(ref,d,initial,mask):
    energy = (d*d).sum((1,2))
    power = energy.sum()
    assert power>0
    out = dict(relative_rms=np.sqrt(power)/norm(ref),octets=len(mask),
               flagged=mask.sum(),flagged_power=energy[mask].sum()/power,
               clean_rms=norm(d[~mask])/norm(ref[~mask]) if np.any(~mask) else None)
    if initial is not None:
        gain = (d*initial).sum()/np.sum(initial**2)
        rem = norm(d-gain*initial)/norm(ref)
        corr = (d*initial).sum()/(norm(initial)*np.sqrt(power))
        np.testing.assert_allclose((rem/out['relative_rms'])**2+corr**2,1,atol=1e-12,rtol=0)
        out.update(initial_alignment=corr,after_initial_rms=rem)
    return out


def main(labels,low,control,high=None):
    t,x = samples(low,11)
    s,y = samples(control,11)
    np.testing.assert_array_equal(t,s)
    np.testing.assert_allclose(x[0],y[0],atol=1e-18,rtol=1e-12)
    if high:
        h,z = samples(high,12)
        assert h[0]==t[0]
    with np.load(labels) as f:
        v,i = f['virial_votes'],f['inner_votes']
    rows = []
    for region,take in dict(virial_all=v==5,inner_any=i>0).items():
        def shear(field):
            return split(field[take])['shear']
        initial = shear(z[0]-x[0]) if high else None
        for k,a in enumerate(t):
            if not k or (high and a>h[-1]):
                continue
            ref = shear(x[k])
            mask = flags(low,k)|flags(control,k)
            d = shear(y[k]-x[k])
            if high:
                fine,l,r,w = interpolate(h,z,a)
                mask |= flags(high,l)|flags(high,r)
            use = mask[take].ravel()
            row = dict(region=region,step=k,a=a,**stats(ref,d,None,use))
            if high:
                q = shear(fine-x[k])
                row.update(left=h[l],right=h[r],weight=w,
                           control_to_fine_ratio=norm(q-d)/norm(q),
                           **{'paired_'+key:value for key,value in stats(ref,q,initial,use).items()})
            rows.append(row)
    assert rows
    write(Path('history.csv'),rows)


if __name__=='__main__':
    check()
    p = np.eye(3)[None].repeat(2,0)
    test = stats(p,p*[1.,2.,3.],p,np.array([True,False]))
    np.testing.assert_allclose([test['flagged_power'],test['after_initial_rms'],test['clean_rms']],
                               [.5,np.sqrt(2/3),np.sqrt(14/3)])
    main(*map(Path,sys.argv[1:]))
