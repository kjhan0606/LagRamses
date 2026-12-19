"""Test the origin of the measured density dispersion in the calibrated GRAFIC inputs."""
from configparser import ConfigParser
import json
from pathlib import Path

import numpy as np
from scipy.fft import fftn
from peak_seed_force_audit import read
from qumond_parent_spectra import spline

ref = json.loads(Path("overlap.json").read_text())[0]
assert ref["field"] == "contrast" and ref["blocks"] == 32**3
noise = Path("zoom/parent/wnoise_0008.bin")
np.testing.assert_array_equal(np.fromfile(noise, "<i4", count=3), [256]*3)
white = np.fromfile(noise, "<f8", offset=12).reshape((256,)*3)
np.testing.assert_array_equal(white, np.random.default_rng([20261218,293,0]).standard_normal(white.shape))
m = np.arange(-64,65)
w = fftn(white)[np.ix_(m,m,m)] / 256**1.5
dk = 2*np.pi/100
r2 = m[:,None,None]**2+m[None,:,None]**2+m[None,None,:]**2
valid = (r2>0)&(r2<=64**2)
k = dk*np.sqrt(r2[valid])
site = json.loads(Path("target.json").read_text())
origin = np.array(site["original_xyz"])
np.testing.assert_array_equal(origin + site["shift_xyz"], [128]*3)
pos = origin[:,None]+(np.arange(128)+.5-64)/64
phase = np.exp(2j*np.pi*pos[:,:,None]*m/256).reshape(3,32,4,len(m)).mean(axis=2)
coord = np.indices((32,)*3).reshape(3,-1).T
basis = np.linalg.qr(np.column_stack((np.ones(len(coord)),coord-15.5)), mode="reduced")[0]


def project(x):
    x = x-x.mean()
    return {"centered":x, "residual":x-basis@(basis.T@x)}


def blocks(x):
    return x.astype(float).reshape(32,4,32,4,32,4).mean((1,3,5)).ravel()


report = {}
fields = {}
for model in "ql":
    cfg = ConfigParser(interpolation=None)
    assert cfg.read(f"zoom/{model}/work/music.conf")
    p = cfg.getfloat("setup","force_pnorm")
    ns = cfg.getfloat("cosmology","nspec")
    np.testing.assert_allclose(p, 2.1e-9*.6736**4*(.6736/.05)**(ns-1)/(4*np.pi), rtol=1e-10, atol=0)
    assert ns == .965
    table = np.loadtxt(f"zoom/{model}/transfer_z99.dat")
    modes = np.zeros_like(w)
    modes[valid] = w[valid]*np.sqrt(p*dk**3*k**ns)*spline(table,2,k)
    raw = read(model)
    x = raw.astype(float)
    half = .5*np.maximum(np.nextafter(raw,np.float32(np.inf))-x, x-np.nextafter(raw,np.float32(-np.inf)))
    # The centering and residual projections have operator norm one.
    bound = np.linalg.norm(blocks(half))
    actual = project(blocks(raw))
    fields[model] = actual
    row = report[model] = {}
    for key, v in actual.items():
        row[key] = dict(sigma=np.std(v), relative_rounding_bound=bound/np.linalg.norm(v), cuts={})
    for cut in (4,8,16,32,64):
        wave = np.einsum("ai,bj,ck,ijk->abc",*phase,modes*(r2<=cut**2),optimize=True)
        assert abs(wave.imag).max() < 1e-13
        for key, v in project(wave.real.ravel()).items():
            truth = actual[key]
            row[key]["cuts"][cut] = dict(relative_error=np.linalg.norm(v-truth)/np.linalg.norm(truth),
                                         sigma_ratio=np.std(v)/np.std(truth), r=np.corrcoef(v,truth)[0,1])
    if model == "q":
        row["alternative"] = {}
        for case in ("coarse_fixed", "fine", "fine_tighter"):
            with np.load(Path("prior",case,"samples.npz"),allow_pickle=False) as f:
                assert f["redshift"].item()==99
                alt = np.column_stack((f["q_Mpc_inv"].astype(float)/.6736, f["transfer"][:,0]))
            coef = np.zeros_like(w)
            coef[valid] = w[valid]*np.sqrt(p*dk**3*k**ns)*spline(alt,1,k)
            trial = np.einsum("ai,bj,ck,ijk->abc",*phase,coef,optimize=True)
            assert abs(trial.imag).max() < 1e-13
            row["alternative"][case] = {}
            for key, v in project(trial.real.ravel()).items():
                truth = actual[key]
                baseline = project(wave.real.ravel())[key]
                row["alternative"][case][key] = dict(
                    relative_error=np.linalg.norm(v-truth)/np.linalg.norm(truth),
                    change_over_zoom_norm=np.linalg.norm(v-baseline)/np.linalg.norm(truth))
    # Unwindowed continuum power per ln k. This is not a patch variance.
    row["bands"] = []
    for left,right in zip([dk,8*dk,64*dk,32,128],[8*dk,64*dk,32,128,16384*dk/2]):
        u = np.geomspace(left,right,16385)
        power = 4*np.pi*p*u**(3+ns)*spline(table,2,u)**2
        def rms(step):
            y = power[::step]
            return np.sqrt(np.sum((y[1:]+y[:-1])*.5*np.diff(np.log(u[::step]))))
        row["bands"].append(dict(k=[left,right],sigma=rms(1),relative_change=abs(rms(2)/rms(1)-1)))
for key, name in (("centered","L14"),("residual","residual_L14")):
    q,l = fields["q"][key], fields["l"][key]
    np.testing.assert_allclose([np.std(q)/np.std(l), np.corrcoef(q,l)[0,1]],
                               [ref[name]["rms_ratio"],ref[name]["pearson"]],rtol=1e-9,atol=0)
print(json.dumps(report,indent=2,allow_nan=False))
