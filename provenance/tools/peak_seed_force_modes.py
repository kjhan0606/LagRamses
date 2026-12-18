"""Reconstruct the signed large-scale component directly from the L14 input tables."""
from configparser import ConfigParser
import json
from pathlib import Path

import numpy as np
from scipy.fft import fftn
from peak_seed_force_audit import read, evaluate, weights, radii, norm
from qumond_parent_spectra import spline

site = json.loads(Path("target.json").read_text())
origin = np.array(site["original_xyz"])
np.testing.assert_array_equal(origin + site["shift_xyz"], [128]*3)
np.testing.assert_array_equal(np.array(site["shifted_box"])*16384, [8224]*3)
noise = Path("zoom/parent/wnoise_0008.bin")
np.testing.assert_array_equal(np.fromfile(noise, "<i4", count=3), [256]*3)
white = np.fromfile(noise,"<f8",offset=12).reshape((256,)*3)
np.testing.assert_array_equal(white, np.random.default_rng([20261218,293,0]).standard_normal(white.shape))
m = np.arange(-32,33)
w = fftn(white)[np.ix_(m,m,m)] / 256**1.5
dk = 2*np.pi/100
r2 = m[:,None,None]**2+m[None,:,None]**2+m[None,None,:]**2
valid = (r2>0)&(r2<=32**2)
k = dk*np.sqrt(r2[valid])
pos = origin[:,None]+(np.arange(128)+.5-64)/64
phase = np.exp(2j*np.pi*pos[:,:,None]*m/256)
mat = weights(1)
ref = json.loads(Path("reference.json").read_text())
out = {}
for b in "ql":
    config = ConfigParser(interpolation=None)
    assert config.read(f"zoom/{b}/work/music.conf")
    setup = config["setup"]
    assert [setup.getfloat(x) for x in ("boxlength","zstart","levelmin","levelmax")]==[100,99,8,14]
    ns = config.getfloat("cosmology","nspec")
    h = config.getfloat("cosmology","H0")/100
    p = setup.getfloat("force_pnorm")
    assert ns==.965 and p==3.02318319258e-11
    # CAMB density transfer divides delta by physical k^2. MUSIC k is in h/Mpc.
    pivot = .05
    target = 2.1e-9*h**4*(h/pivot)**(ns-1)/(4*np.pi)
    tab = np.loadtxt(f"zoom/{b}/transfer_z99.dat")
    if b=="q":
        np.testing.assert_array_equal(tab[:,2],tab[:,6])
    signed = spline(tab,2,k)
    primordial = 2*np.pi**2*2.1e-9*(k*h/pivot)**(ns-1)/k**3
    np.testing.assert_allclose(np.sqrt(primordial/100**3)*(k*h)**2,
                               np.sqrt(target*dk**3*k**ns),rtol=2e-14,atol=0)
    modes = np.zeros_like(w)
    modes[valid] = w[valid]*np.sqrt(p*dk**3*k**ns)*signed
    actual = evaluate(read(b),mat)[0]
    for i,r in enumerate(radii):
        np.testing.assert_allclose(norm(actual[:,i])/np.sqrt(343),ref["1"][str(r)][b]["rms"],rtol=1e-11,atol=0)
    rows = {}
    for cut in (4,8,16,32):
        spectrum = modes*(r2<=cut**2)
        density = np.einsum("ai,bj,ck,ijk->abc",*phase,spectrum,optimize=True)
        assert abs(density.imag).max()<1e-13
        for ijk in ((0,1,2),(64,60,70),(127,125,123)):
            f,g,j = [phase[t,index] for t,index in enumerate(ijk)]
            np.testing.assert_allclose(density[ijk],(spectrum*f[:,None,None]*g[None,:,None]*j).sum(),atol=1e-15)
        projected = evaluate(density.real,mat)[0]
        rows[cut] = {}
        for i,r in enumerate(radii):
            x,y = actual[:,i], projected[:,i]
            rows[cut][r] = dict(ratio=norm(y)/norm(x),cosine=np.vdot(x,y)/norm(x)/norm(y),
                               relative_error=norm(x-y)/norm(x),
                               target_As_error=norm(x-y*np.sqrt(target/p))/norm(x))
    out[b] = dict(pnorm=p,pnorm_at_reference_As=target,effective_As=2.1e-9*p/target,
                  amplitude_factor=np.sqrt(p/target),rows=rows)
print(json.dumps(out,indent=2,allow_nan=False))
