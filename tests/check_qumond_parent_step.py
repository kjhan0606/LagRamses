"""Paired short evolution from the same low-pass GR gas realization."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.io import FortranFile

from check_grafic_zoom_reader import HEADER, record
from check_qumond_cosmo_step import OMEGA,H0,check_case,paired_gap

CASES = dict(newtonian=(2,.02),qumond=(2,.02),newtonian_half=(4,.01),qumond_half=(4,.01))
BOX = float(np.float32(25/.6736))
FIELDS = ("deltab","velbx","velby","velbz")


def restrict(cube,limit=7):
    """Filter once, then average aligned parent cells including their half-cell offsets."""
    n = len(cube)
    if cube.shape!=(n,n,n) or n%32 or not 0<limit<8 or not np.isfinite(cube).all():
        raise ValueError("Invalid parent")
    k = np.rint(np.fft.fftfreq(n)*n)**2
    spectrum = rfftn(cube.astype(float),workers=1)
    spectrum[0,0,0] = 0
    spectrum[k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1]>limit**2] = 0
    filtered = irfftn(spectrum,workers=1)
    fine = filtered.reshape(32,n//32,32,n//32,32,n//32).mean(axis=(1,3,5))
    return {5:fine,4:fine.reshape(16,2,16,2,16,2).mean(axis=(1,3,5))}


def read(path,n):
    with FortranFile(path,"r") as f:
        header = HEADER.unpack(f.read_record("u1").tobytes())
        if header[:3]!=(n,n,n) or header[3:]!=tuple(np.float32([BOX/n,0,0,0,.02,OMEGA,1-OMEGA,H0,OMEGA])):
            raise ValueError("Unexpected header")
        data = np.stack([f.read_reals("<f4").reshape(n,n) for _ in range(n)])
    if path.stat().st_size!=56+n*(8+4*n*n) or not np.isfinite(data).all():
        raise ValueError("Invalid GRAFIC records")
    return data


def namelist(case):
    s = Path(__file__).with_name("qumond_cosmo_step.nml.in").read_text()
    for old,new in [(" initfile(1)='../ic3'\n",""),("initfile(2)","initfile(1)"),("initfile(3)","initfile(2)"),
                    ("levelmin=3","levelmin=4"),("6d-9","0."),("@STEPS@",str(CASES[case][0])),
                    ("@MOND@",".true." if case.startswith("qumond") else ".false.")]:
        if s.count(old)!=1:
            raise ValueError(old)
        s = s.replace(old,new)
    return s


def prepare(archive):
    norm = json.loads(Path("normalization.json").read_text())
    q = norm["qumond_baryon_only_gr"]
    amp = np.sqrt(norm["reference"]["force_pnorm"]/q["music_pnorm"])
    for level in (4,5):
        Path(f"ic{level}").mkdir()
    for field in (*FIELDS,"refmap"):
        if field!="refmap":
            scale = amp if field=="deltab" else amp*q["vfact_scale"]
            levels = restrict(read(archive/("ic_"+field),256))
        for level in (4,5):
            n = 2**level
            if field=="refmap":
                values = np.zeros((n,n,n))
                if level==4:
                    values[6:10,6:10,6:10] = 1
            else:
                values = levels[level]*scale
                if field=="deltab" and values.min()<=-.9:
                    raise ValueError("Density floor would modify source")
            path = Path(f"ic{level}/ic_{field}")
            with path.open("xb") as f:
                f.write(record(HEADER.pack(n,n,n,BOX/n,0,0,0,.02,OMEGA,1-OMEGA,H0,OMEGA)))
                for plane in values.astype("<f4"):
                    f.write(record(plane.tobytes()))
            np.testing.assert_array_equal(read(path,n),values.astype("<f4"))
    for case in CASES:
        Path(case).mkdir()
        path = Path(case)/"effective.nml"
        path.write_text(namelist(case))
        print(path.resolve())


def initial(init):
    cover = np.zeros((32,)*3,int)
    for level in (4,5):
        n = 2**level
        rows = init[init[:,1]==level]
        xyz = rows[:,2:5]*n
        idx = np.floor(xyz).astype(int)
        if (idx<0).any() or (idx>=n).any():
            raise ValueError("Outside box")
        np.testing.assert_array_equal(xyz,idx+.5)
        np.testing.assert_array_equal(rows[:,5],1/n)
        count = np.zeros((n,)*3,int)
        cells = tuple(idx[:,::-1].T)
        np.add.at(count,cells,1)
        cover += count if level==5 else np.kron(count,np.ones((2,)*3,int))
        delta = read(Path(f"ic{level}/ic_deltab"),n)[cells].astype(float)
        np.testing.assert_allclose(rows[:,6],(1+delta)*OMEGA/float(np.float32(OMEGA)),rtol=2.e-13,atol=0)
    np.testing.assert_array_equal(cover,1)
    return BOX


def verify():
    reports,ends = {},{}
    first = None
    for case,(steps,dt) in CASES.items():
        path = Path(case)
        if (path/"effective.nml").read_text()!=namelist(case):
            raise ValueError("Namelist changed")
        report,states,ends[case] = check_case(path,steps,dt,parent=initial,external_y=0.)
        if first is None:
            first = states[0]
        np.testing.assert_array_equal(first[:,:8],states[0][:,:8])
        reports[case] = report
        np.testing.assert_allclose(report["a"][-1],reports["newtonian"]["a"][-1],rtol=1.e-11,atol=0)
    weights = first[:,5]**3
    gaps = {key:paired_gap(weights,*(ends[c][key] for c in ("qumond","newtonian","qumond_half","newtonian_half")))
            for key in ends["qumond"]}
    return dict(cases=reports,gaps=gaps,cutoff_h_Mpc=7*2*np.pi/25,
                scope="Adiabatic gas only, no external field. GR seed, fixed AMR, no CDM or galaxy formation.")


if __name__=="__main__":
    if len(sys.argv)==2:
        prepare(Path(sys.argv[1]))
    else:
        print(json.dumps(verify(),indent=2,allow_nan=False))
