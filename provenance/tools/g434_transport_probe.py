"""Single-step gas transport in the verified L3-L5 periodic cosmology fixture."""
import json
from pathlib import Path
import sys
import numpy as np
from check_qumond_cosmo_step import write_fields, read_epoch, record, records

cases = ("constant","sine","boost","reverse","linear","flat","qconstant","weak","qweak")
if sys.argv[1] == "prepare":
    template = Path("tests/qumond_cosmo_step.nml.in").read_text()
    for case in cases:
        root = Path(case)
        root.mkdir()
        write_fields(root,0.)
        for level in (3,4,5):
            n = 2**level
            x = (np.arange(n)+.5)/n
            wave = 8*np.sin(2*np.pi*x)*np.sinc(1/n)
            vx = dict(constant=8+0*x, sine=wave, boost=wave+16, reverse=wave-16,
                      linear=wave, flat=wave).get(case,8+0*x)
            for name in ("deltab","velbx","velby","velbz"):
                path = root/f"ic{level}/ic_{name}"
                header = path.read_bytes()[:56]
                value = vx if name=="velbx" else 0*x
                if name=="deltab" and case in ("weak","qweak"):
                    value = 1.e-8*np.cos(2*np.pi*x)*np.sinc(1/n)
                plane = np.tile(value,(n,1)).astype("<f4")
                path.write_bytes(header+record(plane.tobytes())*n)
        nml = template.replace("@STEPS@","1").replace("@MOND@",".true." if case.startswith("q") else ".false.")
        nml = nml.replace("../ic","ic").replace("0.,6d-9,0.","0.,0.,0.")
        nml = nml.replace("riemann='llf'", "riemann='hllc'\n slope_type=2")
        interp = 1 if case=="linear" else 0
        nml = nml.replace("&REFINE_PARAMS",f"&REFINE_PARAMS\n interpol_var=0\n interpol_type={interp}")
        if case=="flat":
            nml = nml.replace("slope_type=2","slope_type=0")
        (root/"effective.nml").write_text(nml)
    sys.exit()

results = {}
for case in cases:
    path = Path(case)
    log = (path/"run.log").read_text()
    assert "Run completed" in log and "IC/namelist omega_b consistent" in log
    assert len(records(log,"RAR_QUMOND_EVOLVE_END_V1",5))==1
    files = sorted(path.glob("composite_epoch_*_leaf.tsv"))
    assert len(files)==2
    a,t,_,s = read_epoch(files[0])
    b,v,_,e = read_epoch(files[1])
    assert b>a and set(s[:,1])=={3,4,5}
    np.testing.assert_array_equal(s[:,:6],e[:,:6])
    np.testing.assert_allclose(v-t,.02,rtol=1e-10)
    volume = s[:,5]**3
    rho = s[:,6]
    np.testing.assert_allclose(volume@(e[:,6]-rho),0.,atol=1e-13)
    if case in ("weak","qweak"):
        want = 1.e-8*np.cos(2*np.pi*s[:,2])*np.sinc(s[:,5])
        np.testing.assert_allclose(rho/(volume@rho)-1,want,atol=5e-14,rtol=0)
        force = float(abs(s[:,10:13]).max())
        phantom = float(abs(s[:,9]).max())
        assert force>0 and ((phantom>0) if case=="qweak" else (phantom==0))
        results[case] = dict(max_initial_force=force,max_phantom=phantom)
        continue
    np.testing.assert_allclose(rho,rho[0],rtol=0,atol=1e-14)
    assert not s[:,9:13].any()
    np.testing.assert_allclose(volume.sum(),1.,atol=1e-14,rtol=0)
    # GRAFIC peculiar velocities are in km/s, v_code = v*a/(100 box_Mpc_h).
    h0 = float(np.float32(67.36))
    amp = 0 if case in ("constant","qconstant") else 8*a/(16*h0)
    expected = -amp*2*np.pi*np.cos(2*np.pi*s[:,2])*np.sinc(s[:,5])*(v-t)
    observed = e[:,6]/rho-1
    def rms(y):
        return np.sqrt(volume@(y*y))
    results[case] = dict(max_initial_force=float(abs(s[:,10:13]).max()),
                         rms=rms(observed), expected_rms=rms(expected),
                         error=rms(observed-expected), max_error=max(abs(observed-expected)))
    if case in ("constant","qconstant"):
        assert max(abs(observed)) < 1e-13
    if case=="sine":
        base = observed
        coords = s[:,:6]
    if case in ("boost","reverse"):
        np.testing.assert_array_equal(coords,s[:,:6])
        results[case]["boost_change"] = rms(observed-base)
assert results["qweak"]["max_initial_force"] > results["weak"]["max_initial_force"]
print(json.dumps(results,indent=2,allow_nan=False))
