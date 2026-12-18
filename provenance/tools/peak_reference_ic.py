"""Generate common-As parent configs and audit changes against the archived pilot."""
from configparser import ConfigParser
import json
from pathlib import Path
import sys

import numpy as np

old = Path("pilot")
pilot = json.loads((old/"normalization.json").read_text())
keys = {"l":"lcdm_velocity_factor", "q":"velocity_factor_km_s_per_Mpc_h"}


def prepare():
    import camb
    ref = json.loads(Path("reference.json").read_text())
    meta = pilot.copy()
    h = meta["h"]
    assert h == .6736 and meta["redshift"] == 99 and meta["nspec"] == .965
    power = 2.1e-9*h**4*(h/.05)**(.965-1)/(4*np.pi)
    meta.update(force_pnorm=power, As=2.1e-9, pivot_Mpc_inv=.05, factors={})
    for b, om in (("q",.0493017), ("l",.315)):
        np.testing.assert_allclose(ref[b]["median"], power, rtol=1e-7, atol=0)
        pars = camb.CAMBparams()
        pars.set_cosmology(H0=100*h,ombh2=.0493017*h**2,omch2=(om-.0493017)*h**2,
                           mnu=0.,num_massive_neutrinos=0,nnu=3.046,TCMB=2.7255,tau=.0544,omk=0.)
        H = camb.get_background(pars,no_thermo=True).hubble_parameter(99.)
        v = H/(100*h)
        key = keys[b]
        if b == "q":
            np.testing.assert_allclose(v,pilot[key],rtol=1e-8)
        cfg = ConfigParser(interpolation=None)
        cfg.optionxform = str
        assert cfg.read(old/b/"work/music.conf")
        s = cfg["setup"]
        assert s.getfloat("force_pnorm")==pilot["force_pnorm"]
        assert s.getint("zstart")==99 and s.getint("boxlength")==100 and s.getint("levelmax")==8
        assert cfg["cosmology"].getfloat("Omega_m")==om and cfg["cosmology"].getfloat("nspec")==.965
        fac = v/pilot[key]
        scale = s.getfloat("vfact_scale",fallback=1.)*fac
        s.update(force_pnorm=f"{power:.17e}", vfact_scale=f"{scale:.17e}")
        meta[key] = v
        meta["factors"][b] = dict(H_km_s_Mpc=H,velocity_conversion_ratio=fac,vfact_scale=scale)
        if b=="q":
            meta["velocity_factor_scale"] = scale
        with Path(b,"work/music.conf").open("x") as f:
            cfg.write(f)
    Path("normalization.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")


def field(path):
    a = np.memmap(path,dtype="<f4",mode="r",offset=56,shape=(256,256**2+2))
    assert np.all(a[:,[0,-1]].view("<i4")==256**2*4)
    return a[:,1:-1].astype(float)


def compare():
    meta = json.loads(Path("normalization.json").read_text())
    ratio = np.sqrt(meta["force_pnorm"]/pilot["force_pnorm"])
    results = {}
    for b in "ql":
        folder = Path(b,"ics/level_008")
        log = Path(b,"work/music.conf_log.txt").read_text().splitlines()
        for label,expected in [("pnorm",meta["force_pnorm"]),("vfact",meta[keys[b]])]:
            val, = [float(line.split("=")[-1]) for line in log if f"cosmology/{label} =" in line]
            np.testing.assert_allclose(val,expected,rtol=1e-8,atol=0)
        assert sorted(p.name for p in folder.glob("ic_*"))==sorted(p.name for p in (old/folder).glob("ic_*"))
        for path in sorted(folder.glob("ic_*")):
            with path.open("rb") as f, (old/path).open("rb") as g:
                assert f.read(56)==g.read(56)
            x,y = field(old/path),field(path)
            factor = ratio*(meta["factors"][b]["velocity_conversion_ratio"] if path.name.startswith("ic_vel") else 1.)
            err = np.linalg.norm(y-factor*x)/np.linalg.norm(y)
            assert err < 1e-6, (path,err)
            results[b+"/"+path.name] = dict(expected=factor,measured=np.linalg.norm(y)/np.linalg.norm(x),error=err)
    assert len(results)==14
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__=="__main__":
    {"prepare":prepare,"compare":compare}[sys.argv[1]]()
