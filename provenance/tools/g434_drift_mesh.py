"""Compare translated homogeneous gas with a fixed cosine at three resolutions."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from check_qumond_cosmo_step import HEADER, BOX_MPC, H0, OMEGA, record, read_epoch, records


def prepare(level, mesh, wave):
    path = Path(f"q{level}_{mesh}_{wave}")
    path.mkdir()
    amr = mesh != "uniform"
    template = Path("tests/qumond_cosmo_step.nml.in").read_text()
    text = template.replace("@STEPS@", "32").replace("@MOND@", ".true.")
    text = text.replace("0.,6d-9,0.", "0.,0.,0.").replace("riemann='llf'", "riemann='hllc'\n slope_type=2")
    text = text.replace("levelmin=3",f"levelmin={level}").replace("levelmax=5",f"levelmax={level+1+amr}")
    text = text.replace("ngridtot=15000","ngridtot=60000").replace("nexpand=5*0","nexpand=7*0")
    text = text.replace("m_refine=5*-1.","m_refine=7*-1.")
    text = text.replace("&REFINE_PARAMS", f"&REFINE_PARAMS\n interpol_var=0\n interpol_type={int(mesh=='minmod')}")
    if not amr:
        text = text.replace("ic_refmap_fixed=.true.","ic_refmap_fixed=.false.").replace("nsubcycle=3*1","nsubcycle=2*1")
    for offset in range(3):
        lev = level+offset
        line = f" initfile({offset+1})='../ic{offset+3}'"
        assert line in text
        if not amr and offset:
            text = text.replace(line,"")
            continue
        text = text.replace(line,f" initfile({offset+1})='ic{lev}'")
        out = path/f"ic{lev}"
        out.mkdir()
        n = 2**lev
        header = record(HEADER.pack(n,n,n,BOX_MPC/n,0.,0.,0.,.02,OMEGA,1.-OMEGA,H0,OMEGA))
        x = (np.arange(n)+.5)/n
        delta = wave*1.e-8*np.cos(2*np.pi*x)*np.sinc(1/n)
        side = abs(x-.5)<(.125,.0625,0.)[offset]
        for name in ("deltab","velbx","velby","velbz","tempb","refmap"):
            if name=="refmap" and not amr:
                continue
            with (out/f"ic_{name}").open("xb") as stream:
                stream.write(header)
                plane = np.zeros((n,n),dtype="<f4")
                if name=="velbx":
                    plane[:]=8.
                if name=="deltab":
                    plane[:]=delta
                for k in range(n):
                    if name=="refmap":
                        plane[:]=side[k]&side[:,None]&side
                    stream.write(record(plane.tobytes()))
    (path/"effective.nml").write_text(text)


def read(path):
    level,mesh,wave = path.name[1:].split("_")
    level,wave = int(level),int(wave)
    log = (path/"run.log").read_text()
    assert "Run completed" in log and "IC/namelist omega_b consistent" in log
    steps = records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
    assert len(steps)==32
    np.testing.assert_allclose(steps[:,3],.02,atol=1e-14,rtol=0)
    files = sorted(path.glob("composite_epoch_*_leaf.tsv"))
    assert len(files)==33
    result = dict(level=level,mesh=mesh,wave=wave)
    for i in (0,1,32):
        a,t,_,s = read_epoch(files[i])
        if i==0:
            initial = s[:,:6]
            start = t
            w = s[:,5]**3
            mass = w@s[:,6]
            assert set(s[:,1])==({level} if mesh=="uniform" else set(range(level,level+3)))
            np.testing.assert_allclose(w.sum(),1.,rtol=0,atol=1e-14)
            idx = np.ravel_multi_index(np.floor(s[:,2:5]*8).astype(int).T,(8,)*3)
            np.testing.assert_allclose(np.bincount(idx,weights=w)*512,1.,rtol=0,atol=1e-14)
            result["leaves"]=len(s)
        np.testing.assert_array_equal(initial,s[:,:6])
        np.testing.assert_allclose(t-start,i*.02,atol=2e-12,rtol=0)
        np.testing.assert_allclose(w@s[:,6],mass,atol=1e-12,rtol=0)
        d = (s[:,6]-s[0,6])/mass
        d -= w@d
        if i==0:
            np.testing.assert_allclose(d,wave*1e-8*np.cos(2*np.pi*s[:,2])*np.sinc(s[:,5]),atol=5e-14,rtol=0)
            if not wave:
                assert not d.any() and not s[:,9:].any()
        result[f"native_{i}"] = np.sqrt(w@(d*d))
        coarse = np.bincount(idx,weights=w*d)*512
        result[f"common_{i}"] = np.sqrt(np.mean(coarse**2))
        if not i:
            expected = wave*1e-8*np.cos(2*np.pi*(np.arange(8)+.5)/8)*np.sinc(1/8)
            np.testing.assert_allclose(coarse,np.repeat(expected,64),rtol=0,atol=5e-14)
    result["final_a"] = a
    np.save(path/"common.npy",coarse)
    (path/"row.json").write_text(json.dumps(result,allow_nan=False))


def summarize():
    rows = []
    for level in (3,4,5):
        for mesh in ("uniform","amr","minmod"):
            paths = [Path(f"q{level}_{mesh}_{w}") for w in (0,1)]
            pair = [json.loads((p/"row.json").read_text()) for p in paths]
            d,v = [np.load(p/"common.npy") for p in paths]
            assert pair[0]["leaves"] == pair[1]["leaves"]
            np.testing.assert_allclose(pair[0]["final_a"],pair[1]["final_a"],atol=1e-13,rtol=0)
            amp = lambda x: abs(np.fft.rfft(x.reshape(8,8,8).mean(axis=(1,2)))[1])/4
            rms = lambda x: np.sqrt(np.mean(x*x))
            if mesh=="uniform":
                control = v
            rows.append(dict(level=level,mesh=mesh,leaves=pair[0]["leaves"],
                             bulk_native=pair[0]["native_32"],weak_native=pair[1]["native_32"],
                             bulk_common=rms(d),weak_common=rms(v),ratio=rms(d)/rms(v),
                             bulk_mode=amp(d),weak_mode=amp(v),mode_ratio=amp(d)/amp(v),
                             weak_mesh_gap=rms(v-control)/rms(control)))
    with open("scales.csv","x") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps([json.loads(f.read_text()) for f in sorted(Path(".").glob("q*_*_?/row.json"))],
                     indent=2,allow_nan=False))


if sys.argv[1]=="prepare":
    for level in (3,4,5):
        for mesh in ("uniform","amr","minmod"):
            for wave in (0,1):
                prepare(level,mesh,wave)
elif sys.argv[1]=="read":
    read(Path(sys.argv[2]))
else:
    summarize()
