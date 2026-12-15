"""Short synthetic HDF5 histories for testing source and clock alignment."""
import json
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from check_fdm_refresh import refresh
from check_fdm_wave_step import propagate
from test_fdm_clock import record
from test_fdm_grafic_phase import stage_fixture
from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force, read_uniform_gravity_fields


def history(root, *, freeze=None, same_dt=False):
    first, _ = stage_fixture(root)
    (root/"summary.json").write_text(json.dumps(dict(mesh=8,hbar_code=.2)))
    with h5py.File(first,"r+") as h:
        h["header"].attrs.update(nstep_coarse=0,dtold=np.zeros(3),dtnew=np.zeros(3))
        idx = tuple((np.repeat(h[f"amr/level_3/xg_{i+1}"][:]*8-1,8)
                     + (np.arange(512)>>i)%2).astype(int) for i in range(3))
    fields = read_uniform_gravity_fields(first,("psi_re","psi_im"))[0]
    wave = fields[0]+1j*fields[1]
    gas = read_uniform_gravity_fields(first,("uold_1",),group="hydro")[0][0]
    old_gas, old_wave = gas, wave
    log = []
    time, previous, scale = -1., 0., .5
    for k, dt in enumerate((.015625,.015625 if same_dt else .03125)):
        log.append(record(k,3,1,0,time,dt))
        rho = (old_gas if freeze=="gas" else gas)+abs(old_wave if freeze=="wave" else wave)**2
        phi = periodic_poisson(rho,.125)*(1.5*.3125*scale/(4*np.pi))
        forces = fourth_order_force(phi,.125)
        wave = propagate(wave,phi,dt,.2)
        if freeze!="unchanged":
            gas = np.roll(gas,1,axis=0)
        output = root/f"output_{k+2:05d}"
        output.mkdir()
        time += dt
        scale += .001
        with h5py.File(first) as src, h5py.File(output/f"data_{k+2:05d}.h5","w") as h:
            src.copy("header",h)
            src.copy("amr",h)
            h["header"].attrs.update(nstep_coarse=k+1,time=time,aexp=scale,
                                     dtold=[0.,0.,previous],dtnew=[0.,0.,dt])
            g = h.create_group("gravity/level_3")
            g["psi_re"],g["psi_im"],g["phi"] = wave.real[idx],wave.imag[idx],phi[idx]
            for i,f in enumerate(forces,1):
                g[f"f_{i}"] = f[idx]
            h["hydro/level_3/uold_1"] = gas[idx]
        previous = dt
    (root/"run.log").write_text("\n".join(log))


class Refresh(unittest.TestCase):
    def test_changing_and_equal_intervals(self):
        for same in (True,False):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                history(root,same_dt=same)
                report = refresh(root)
                json.dumps(report,allow_nan=False)
                self.assertTrue(report["both_source_updates_resolved"])
                self.assertEqual(report["wave"][1]["clock"],"equal_intervals" if same else "elapsed_interval")

    def test_stale_single_component(self):
        for key in ("gas","wave"):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                history(root,freeze=key)
                with self.assertRaisesRegex(ValueError,"gravity solve"):
                    refresh(root)

    def test_unresolved_and_shifted_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            history(root,freeze="unchanged")
            self.assertFalse(refresh(root)["both_source_updates_resolved"])
            (root/"run.log").write_text("\n".join([record(0,3,1,0,0.,.015625),
                                                   record(1,3,1,0,.015625,.03125)]))
            with self.assertRaisesRegex(ValueError,"snapshot time"):
                refresh(root)

    def test_wave_force_budget(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            history(root)
            row = refresh(root)["force"][1]
            terms = row["wave_response"]
            self.assertAlmostEqual(np.sum(terms["relative_force_gram"]),
                                   row["wave_update"]["force_shift_relative_l2"]**2)
            self.assertLess(terms["relative_l2"][-1],1.e-10)
            self.assertGreater(terms["relative_l2"][1],0.)

    def test_uniform_densities_and_interaction(self):
        from check_fdm_refresh import split_response
        x = np.indices((8,)*3)[0]
        gas = 1+.4*np.cos(2*np.pi*x/8)
        psi = np.sqrt(gas)
        def split(b,w):
            return split_response(w,b,abs(w)**2,1.,2.,.1,.02,1.)
        uniform = np.ones_like(gas)
        np.testing.assert_allclose(split(uniform,psi)["relative_l2"][1:4:2],0.,atol=1.e-14)
        np.testing.assert_allclose(split(gas,uniform)["relative_l2"][2:4],0.,atol=1.e-14)
        result = split(gas,psi)
        self.assertGreater(result["relative_l2"][3],1.e-10)
        self.assertAlmostEqual(result["relative_l2"][1],result["relative_l2"][2])
        self.assertEqual(result["total_relative_l2"],0.)
        self.assertLess(result["relative_force_gram"][1][-1],0.)
