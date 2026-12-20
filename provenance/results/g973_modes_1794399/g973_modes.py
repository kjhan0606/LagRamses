"""Separate inherited and newly sampled modes in two registered MUSIC zooms."""
from pathlib import Path
import json
import re
import sys
import numpy as np
from scipy.fft import rfftn

sys.path.insert(0,str(Path.cwd()))
from g973_phase import old, base, noise, stats

new = base/'g973_tf9_1794390'


def read(root, first):
    log = (root/'g973/music.conf_log.txt').read_text().split('Grid structure for density convolution:')[1]
    shift = np.fromstring(re.search(r'Domain shifted by\s*\(([^)]+)\)',log)[1],sep=',',dtype=int)
    np.testing.assert_array_equal(shift, [-56,91,34])
    rows = re.findall(r'Level\s+(\d+) :\s+offset = \(([^)]+)\).*?size = \(([^)]+)\)',
                      log.split('Computing white noise')[0], re.S)
    assert list(map(lambda row:int(row[0]),rows))==list(range(first,13))
    origin = np.zeros(3,dtype=int)
    caches = {}
    for l, offset, size in rows:
        level = int(l)
        origin = 2*(origin+np.fromstring(offset,sep=',',dtype=int))
        dims = np.fromstring(size,sep=',',dtype=int)
        assert np.all(dims==dims[0])
        side = int(dims[0])*(1 if first==level else 2)
        start = origin if first==level else origin-side//4
        caches[level] = (start,noise(root/f'g973/wnoise_{level:04}.bin',side))
    return caches


def subset(cache, origin, n):
    offset, data = cache
    left = origin-offset
    assert (left>=0).all() and (left+n<=len(data)).all()
    return data[tuple(slice(i,i+n) for i in left)]


def decompose(change, inherited):
    # With unitary transforms the sqrt(8) factor in MUSIC cancels the
    # different sizes of the fine and coarse FFTs. Keep the Nyquist
    # surfaces out of the replaced cube, as in random.cc at 4b81ae9.
    n = len(change)
    m = n//2
    assert n%4==0 and inherited.shape==(m,)*3 and change.shape==(n,)*3
    fine = rfftn(change,norm='ortho',workers=1)
    coarse = rfftn(inherited,norm='ortho',workers=1)
    w = np.arange(1-m//2,m//2)
    z = np.arange(m//2)
    phase = np.exp(-.5j*np.pi*(w[:,None]+z)/m)
    low_resid = low_total = other = 0.
    for ix in range(n):
        k = ix if ix <= n//2 else ix-n
        slab = fine[ix]
        if abs(k)<m//2:
            a = slab[w,:m//2]
            prediction = coarse[k,w,:m//2]*phase*np.exp(-.5j*np.pi*k/m)
            diff = np.abs(a-prediction)**2
            low_resid += diff[:,0].sum()+2*diff[:,1:].sum()
            sq = np.abs(a)**2
            low_total += sq[:,0].sum()+2*sq[:,1:].sum()
            slab[w,:m//2] = 0
        sq = np.abs(slab)**2
        other += sq[:,0].sum()+sq[:,-1].sum()+2*sq[:,1:-1].sum()
    power = np.einsum('ijk,ijk->',change,change)
    np.testing.assert_allclose(low_total+other,power,rtol=1e-11,atol=1e-20)
    assert power>0
    return dict(inherited_modes=(m-1)**3, other_modes=n**3-(m-1)**3,
                rms_change=np.sqrt(power/n**3), rms_new_band_change=np.sqrt(other/(n**3-(m-1)**3)),
                relative_inherited_error=np.sqrt(low_resid/power),
                relative_unexplained=np.sqrt((low_resid+other)/power))


def check():
    # Cell-centred cosine with one low wave and an injected Nyquist signal.
    def wave(n):
        return np.broadcast_to(np.cos(2*np.pi*(np.arange(n)+.5)/n)[:,None,None],(n,)*3).copy()
    a = wave(16)
    b = wave(8)*np.sqrt(8.)
    assert decompose(a,b)['relative_unexplained'] < 1e-12
    assert decompose(a,np.roll(b,1,axis=0))['relative_inherited_error'] > .1
    a += (-1.)**np.arange(16)
    assert decompose(a,b)['relative_unexplained'] > .5


def main():
    check()
    ref = read(old,8)
    trial = read(new,9)
    cells = (np.floor(256*np.loadtxt(old/'points.txt')).astype(int)+[-56,91,34])%256
    out = {}
    for l in (10,11,12):
        start, cube = trial[l]
        before, original = ref[l]
        np.testing.assert_array_equal(start,before)
        assert cube.shape==original.shape and (start%2==0).all()
        width = 2**(l-8)
        child = np.indices((width,)*3).reshape(3,-1).T
        xyz = cells[:,None,:]*width+child-start
        assert (xyz>=0).all() and (xyz<len(cube)).all()
        indices = tuple(np.moveaxis(xyz,-1,0))
        traced = stats(cube[indices],original[indices])
        coarse = [subset(c[l-1],start//2,len(cube)//2) for c in (trial,ref)]
        result = decompose(cube-original,coarse[0]-coarse[1])
        out[l] = dict(result,shape=list(cube.shape),start=start.tolist(),trace=traced)
        Path('modes.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    assert all(r['relative_unexplained']<1e-10 for r in out.values())


if __name__=='__main__':
    main()
