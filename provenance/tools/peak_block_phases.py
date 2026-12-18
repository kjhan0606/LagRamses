"""Evaluate fixed periodic long waves on every fine cell of the selected mask."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import fftn
from peak_seed_blocks import read, coarsen


def load(name):
    return json.loads(Path(name + ".json").read_text())


site = load("target")
obs = load("blocks")
pred = load("transfer")["rows"]
origin = np.array(site["original_xyz"])[::-1]
np.testing.assert_array_equal(origin + site["shift_xyz"][::-1], [128]*3)
hm, mask = read("q/ic14/ic_pvar_00014")
assert mask.shape == (408,)*3 and mask.sum(dtype=float) == obs["cells"]
np.testing.assert_array_equal(site["levels"]["14"]["local_xyz"], [204]*3)
dx, x, y, z = hm[12:28].view("<f4")
np.testing.assert_allclose(np.array([x,y,z])/dx + 204, np.array(site["shifted_box"])*16384, atol=.002)
offset = (np.arange(408) + .5 - 204)/64
positions = origin[:, None] + offset


def project(ft, cut):
    m = np.arange(-cut, cut+1)
    k2 = m[:,None,None]**2 + m[None,:,None]**2 + m[None,None,:]**2
    modes = ft[np.ix_(m,m,m)] * ((k2 > 0) & (k2 <= cut**2))
    phases = np.exp(2j*np.pi*positions[:,:,None]*m/256)
    yz = np.einsum("ai,bj,ijk->abk", phases[0], phases[1], modes, optimize=True)
    out = np.empty(mask.shape)
    for start in range(0,408,24):
        sl = slice(start, start+24)
        values = yz[sl] @ phases[2].T
        assert np.max(abs(values.imag)) < 1e-12
        out[sl] = values.real
    for index in ((0,3,17),(209,197,245),(401,382,303)):
        p = np.array([positions[i,j] for i,j in enumerate(index)])
        arg = m[:,None,None]*p[0] + m[None,:,None]*p[1] + m[None,None,:]*p[2]
        direct = np.sum(modes*np.exp(2j*np.pi*arg/256))
        np.testing.assert_allclose(out[index], direct, atol=1e-14, rtol=1e-12)
    return out


def compare(original, field, model):
    w = mask.astype(float)
    # Centre before subtracting adjacent second moments to avoid cancellation.
    u = (original.astype(float) - obs["means_ql"]["ql".index(model)])*w
    v = (field - np.sum(field*w)/obs["cells"])*w
    rows = []
    for i in range(5):
        valid = w > 0
        root = np.sqrt(w[valid])
        a, b = u[valid]/root, v[valid]/root
        d = a-b
        sums = np.array([a@a, b@b, a@b, d@d])/obs["cells"]
        if i:
            aa, bb, ab, dd = prev-sums
            expected = obs["bands"][i-1]["rms_"+model]
            np.testing.assert_allclose(np.sqrt(aa), expected, rtol=1e-6)
            assert min(aa,bb,dd)>0 and ab**2 <= aa*bb*(1+1e-7)
            rows.append(dict(cells=2**i, projected_over_zoom=np.sqrt(bb/aa),
                             cosine=ab/np.sqrt(aa*bb), relative_error=np.sqrt(dd/aa),
                             projected_over_ensemble=np.sqrt(bb)/pred[i-1]["rms_"+model]))
        prev = sums
        del a,b,d,root
        if i<4:
            w,u,v = coarsen(w),coarsen(u),coarsen(v)
    return rows


results = {}
for key in "ql":
    h, zoom = read(key+"/ic14/ic_deltab")
    np.testing.assert_array_equal(h[:32], hm[:32])
    header, base = read("music/"+key+"/ics/level_008/ic_deltab")
    assert base.shape == (256,)*3
    np.testing.assert_array_equal(header[16:28].view("<f4"), [0]*3)
    ft = fftn(base.astype(float))/256**3
    results[key] = {cut:compare(zoom, project(ft,cut), key) for cut in (8,32)}
print(json.dumps(results, indent=2, allow_nan=False))
