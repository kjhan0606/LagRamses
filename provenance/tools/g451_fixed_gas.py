"""G451 gas-only control at the first common step of the composite integrator."""
import json
from pathlib import Path
import shutil
import sys

import h5py
import numpy as np

from g451_energy_audit import audit
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates, cell_keys
from peak_qpp_p3_epoch import particle_inventory
from ramses_snapshot_units import M_PER_KPC, physical_units
from zoom_gravity_control import publications


def read(path):
    return json.loads(path.read_text())


def write(path, result):
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def prepare(q, first):
    info = read(q/"summary.json")
    assert info["model"] == "q" and info["step"] == 160
    assert info["checkpoint_bytes"] == (q/"output_00001/data_00001.h5").stat().st_size
    src = (q/"effective.nml").read_text()
    text = src.replace(" use_mond=.true.\n", " use_mond=.false.\n")
    test = (first/"effective.nml").read_text()
    assert src != text and text == test.replace(" nstepmax=1\n"," nstepmax=161\n").replace(
        " foutput=1000000000\n"," foutput=160\n")
    nml = Path("effective.nml")
    with nml.open("x") as stream:
        stream.write(text)
    keys = {s.strip() for s in nml.read_text().splitlines()}
    assert {"hydro=.true.", "cosmo=.true.", "poisson=.true.", "pic=.true.",
            "use_mond=.false.", "use_fftw=.true.", "abort_on_mg_nonconvergence=.true.",
            "omega_m=0.0493017", "omega_b=0.0493017", "omega_l=0.9506983",
            "levelmin=8", "levelmax=20", "rar_birth_level=20", "rar_composite_birth=.true.",
            "rar_early_gas_refine=.true.", "cooling=.true.", "haardt_madau=.true.", "metal=.true.",
            "sink_AGN=.true.", "agn=.true.", "smbh=.true.", "eps_star=0.01",
            "dust_mass_enabled=.false.", "rt=.false.", "radiation_transport='none'",
            "nrestart=0", "nstepmax=161", "noutput=1", "tout=1.0d100", "aout=1.1",
            "foutput=160", "fbackup=1000000000", "outformat='hdf5'"} <= keys
    assert "feedback_mode='channel_resolved'" in text and "use_snii=.true." in text
    free = shutil.disk_usage(".").free
    assert free > 2*info["checkpoint_bytes"] + 4*1024**3
    policy = dict(namelist=str(nml.resolve()), model="newton_baryons", start_z=99,
                  noutput=1, aout=1.1, tout=1.e100, foutput=160, fbackup=10**9, nstepmax=161,
                  output_step=160, target_a=info["aexp"], target_z=info["redshift"],
                  estimated_dump_bytes=info["checkpoint_bytes"], expected_dumps=1,
                  expected_backups=0, free_bytes=free)
    write(Path("policy.json"), policy)
    print(json.dumps(policy), flush=True)


def sample(run, force, first):
    path = run/"output_00001/data_00001.h5"
    assert (path.parent/"COMPLETE").is_file() and not path.is_symlink()
    policy = read(Path("policy.json"))
    initial = read(first/"summary.json")
    # Binary source mask bit 64 encodes sequential sink seeding, unavailable
    # in Newtonian mode. Reject the comparison if either branch forms sources.
    with h5py.File(path) as f:
        h = f["header"].attrs
        assert h["qumond_force_enabled"].item() == int(force)
        assert h["qumond_source_mode"].item() == (127 if force else 63)
        assert h["qumond_source_generation"].item() == h["nstep_coarse"].item() == 160
        assert h["levelmin"].item() == 8 and h["nlevelmax"].item() == 20
        assert h["qumond_particle_cloud_width"].item() == h["qumond_sink_cloud_width"].item() == 2**-19
        inv = particle_inventory(f)
        assert not any(inv[k] for k in ("particles", "active_stars", "sinks", "cumulative_births"))
        a, om, ob, h0, width = [h[k].item() for k in ("aexp","omega_m","omega_b","h0","boxlen_ini")]
        np.testing.assert_allclose(a, policy["target_a"], atol=0, rtol=1.e-12)
        np.testing.assert_allclose([om,ob,h0,width],[.0493017,.0493017,67.36,25], rtol=1.e-6)
        units = physical_units(path, a, width, h0, om)
        speed = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        reference = h["const"].item()
        saved_time = h["time"].item()
        volume, mass = np.zeros((2,256**3))
        # Tracer density weights the entire initially tagged gas, including
        # material transported outside the original refinement mask.
        moments = np.zeros(8)
        energy = 0.
        leaves = 0
        for key, gas in f["hydro"].items():
            lev = int(key.split("_")[-1])
            assert 1 <= lev <= 20
            mesh = f["amr"][key]
            # RAMSES also stores the fully refined tree below levelmin.
            if lev < 8:
                assert np.all(mesh["son_flag"][:] == 1)
                continue
            for i in range(0, len(mesh["xg_1"]), 32768):
                sl = slice(8*i, 8*(i+32768))
                flags = mesh["son_flag"][sl]
                assert ((flags == 0) | (flags == 1)).all()
                leaf = np.flatnonzero(flags == 0)
                if leaf.size == 0:
                    continue
                leaves += leaf.size
                xyz = np.column_stack([mesh[f"xg_{j}"][i:i+32768] for j in (1,2,3)])
                pos = 2*grid_parent_coordinates(xyz,lev)[leaf//8]+CHILD_BITS[leaf%8]
                index = cell_keys(pos >> (lev-8),256)
                rho, x, y, z, e, tag = (gas[f"uold_{n}"][sl][leaf] for n in (1,2,3,4,5,19))
                assert np.all((rho>0) & (tag >= -1.e-7*rho) & (tag <= (1+1.e-7)*rho))
                v2 = (x*x+y*y+z*z)/rho**2
                assert np.all(np.isfinite(e) & (e > .5*rho*v2))
                dv = 8.**(8-lev)
                np.add.at(volume,index,dv)
                np.add.at(mass,index,dv*rho)
                energy += e.sum()/8**lev
                delta = rho*(om/ob)-1
                for n, field in enumerate((tag, tag*delta, tag*delta**2, tag*x/rho, tag*y/rho,
                                           tag*z/rho, tag*v2, tag*(delta>0))):
                    moments[n] += field.sum()/8**lev
    assert (volume == 1).all()
    mean = mass.mean()
    np.testing.assert_allclose(mean, initial["initial_gas_mass_box"], rtol=1.e-10, atol=0)
    np.testing.assert_allclose(moments[0], initial["tagged_gas"]["measured_mass_box"], rtol=1.e-10, atol=0)
    ledger = audit(run,0,160,reference,dict(mass=mean,energy=reference))
    np.testing.assert_allclose([energy,1/a-1], [ledger["energy_code"],ledger["z"]], rtol=1.e-10, atol=0)
    pub = publications(run,"T" if force else "F")
    # Step 160 is written before the extra update. Use the publication at
    # the stored clock, not the last force in the job.
    hits = np.flatnonzero((pub[:,0]==159) & (abs(pub[:,1]-saved_time)<1.e-10))
    assert hits.size >= 1
    p = pub[hits[-1]]
    assert p[2] == leaves
    _, avg, square, vx, vy, vz, v2, above = moments/moments[0]
    variance = v2-(vx*vx+vy*vy+vz*vz)
    assert variance>0 and square>=avg**2
    contrast = mass/mean-1
    row = dict(model="qumond" if force else "newton_baryons", aexp=a, z=1/a-1, step=160,
               leaves=leaves, checkpoint_bytes=path.stat().st_size, gas_mass_code=mean,
               tag_mass_code=moments[0], tagged_mean_delta=avg, tagged_std_delta=np.sqrt(square-avg**2),
               tagged_mass_fraction_above_mean=above, tagged_rms_relative_kms=speed*np.sqrt(variance),
               base_grid_std_delta=contrast.std(), field_rms_code=p[9], ledger=ledger, **inv)
    return row, contrast, pub[:hits[-1]+1]


def run(mode, q, first):
    if mode == "prepare":
        prepare(q,first)
        return
    qrow, qd, qp = sample(q, True, first)
    if mode == "check":
        write(Path("reference.json"), qrow)
        return
    assert mode == "compare"
    assert read(Path("reference.json")) == qrow
    nrow, nd, npub = sample(Path.cwd(), False, first)
    np.testing.assert_array_equal(qp[:,0],npub[:,0])
    np.testing.assert_allclose(qp[:,1],npub[:,1],rtol=0,atol=1.e-11)
    assert qp[0,2] == npub[0,2] and (npub[:,4]==0).all()
    np.testing.assert_allclose([qp[0,9], npub[0,9]], list(read(first/"gravity.json")["records"][0][k]
                               for k in ("qumond_rms","newton_rms")), rtol=1.e-6, atol=0)
    write(Path("summary.json"),nrow)
    write(Path("comparison.json"),dict(qumond=qrow,newton=nrow,matched_publications=len(qp),
          rms_base_grid_difference=np.sqrt(np.mean((qd-nd)**2)),
          base_grid_correlation=np.dot(qd,nd)/np.linalg.norm(qd)/np.linalg.norm(nd),
          rms_acceleration_ratio=qrow["field_rms_code"]/nrow["field_rms_code"],
          tagged_mean_delta_difference=qrow["tagged_mean_delta"]-nrow["tagged_mean_delta"]))


if __name__ == "__main__":
    run(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]))
