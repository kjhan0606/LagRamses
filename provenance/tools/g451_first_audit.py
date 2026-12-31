"""Check the first zoom hydro step and the model-specific gravity records."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from check_qumond_cosmo_step import records
from lcdm_g434_trace_density import grid


def tagged_gas(root, model, finest, box):
    """Integrate the tagged gas at the common IC epoch, including the GRAFIC density floor."""
    folder = root / f"ic{finest}"
    omega_m = .315 if model == "l" else .0493017
    options = dict(box_mpc_h=box, omega_m=omega_m)
    mask, origin = grid(folder / "ic_refmap", 99, finest, **options)
    density, gas_origin = grid(folder / "ic_deltab", 99, finest, **options)
    np.testing.assert_array_equal(origin, gas_origin)
    if density.shape != mask.shape:
        raise ValueError("Mismatched density and mask extents")
    marked = floored = 0
    raw_mass = correction = 0.
    for tag, delta in zip(mask, density, strict=True):
        if not np.all((tag == 0) | (tag == 1)):
            raise ValueError("Nonbinary GRAFIC mask")
        rho = 1. + delta[tag == 1].astype(float)
        if not np.isfinite(rho).all():
            raise ValueError("Nonfinite density in tagged cells")
        marked += rho.size
        raw_mass += rho.sum()
        floored += np.count_nonzero(rho < .1)
        correction += np.maximum(.1 - rho, 0).sum()
    if marked == 0:
        raise ValueError("No tagged cells")
    unit = (.0493017 / omega_m) / 8**finest
    return dict(cells=marked, floored_cells=int(floored), raw_mass_box=raw_mass*unit,
                floor_added_mass_box=correction*unit, expected_mass_box=(raw_mass+correction)*unit)


def reader_finest(folder):
    levels = json.loads((folder/"capacity.json").read_text())["initial_ic_levels"]
    if levels not in ([8, 12], [8, 13]):
        raise ValueError(f"Unexpected initial GRAFIC levels {levels}")
    return levels[1]


def check_reader_memory(capacity, model, ranks, mem_per_cpu_mib):
    """Scale the measured aggregate RSS of the G451 L12 first-step runs."""
    leaves = 1 + 7 * capacity["initial_lcdm_hierarchy"]["octs"]
    references = {"l": (1801736, 51_043_042, 51.0), "q": (1801737, 48_444_026, 153.0)}
    reference_job, reference_leaves, peak_gib = references[model]
    estimated_gib = peak_gib * max(1.0, leaves / reference_leaves)
    extra_bytes = 0
    recovery = capacity.get("fixed_capacity_recovery")
    if recovery is not None:
        old, new = recovery["previous_reader_capacity"][model], capacity["reader_capacity"][model]
        # Allow for the larger preallocated AMR, hydro and gravity arrays and
        # the particle bundles in addition to the leaf-based RSS estimate.
        extra_bytes = 6144 * (new["ngridtot"] - old["ngridtot"]) + 256 * (new["nparttot"] - old["nparttot"])
        if extra_bytes <= 0:
            raise ValueError("Expected a larger fixed capacity for the L13 retry")
    estimated_gib += extra_bytes / 1024**3
    minimum_gib = 1.25 * estimated_gib
    requested_gib = ranks * mem_per_cpu_mib / 1024
    if requested_gib < minimum_gib:
        raise ValueError(f"Memory request {requested_gib:.1f} GiB is below the first-step forecast "
                         f"with headroom {minimum_gib:.1f} GiB")
    return dict(predicted_mesh_leaves=leaves, reference_leaves=reference_leaves,
                reference_peak_gib=peak_gib, expected_peak_gib=estimated_gib,
                requested_gib=requested_gib, minimum_gib_with_headroom=minimum_gib,
                reference_job=reference_job, fixed_capacity_allowance_gib=extra_bytes / 1024**3)


def check_reader_deck(path, *, finest=None):
    # Check the effective reader deck after staging, before the MPI run.
    text = path.read_text().lower()
    entries = [row.strip() for row in text.splitlines()]
    for line in ("hydro=.true.", "sink=.true.", "smbh=.true.", "agn=.true.", "create_sinks=.true.",
                 "eps_star=0.01", "metal=.true.", "cooling=.true.", "haardt_madau=.true.",
                 "rt=.false.", "radiation_transport='none'", "dust_mass_enabled=.false.",
                 "nstepmax=1", "noutput=1", "aout=1.1", "tout=1.0d100",
                 "foutput=1000000000", "fbackup=1000000000"):
        assert entries.count(line) == 1, line
    if finest is not None:
        inputs = re.findall(r"""(?m)^\s*initfile\((\d+)\)\s*=\s*['"]ic(\d+)['"]\s*$""",text)
        assert inputs == [(str(level - 7), str(level)) for level in range(8, finest + 1)]
    assert re.findall(r"\bfeedback_mode\s*=\s*'([^']+)'", text) == ["channel_resolved"]
    for channel in ("use_wind","use_agb","use_snii","use_snia","use_pisn"):
        assert re.findall(r"\b"+channel+r"\s*=\s*([.a-z]+)", text) == [".true."], channel


def audit(model, control=None, *, run=Path(".")):
    finest_run = reader_finest(run) if (run/"capacity.json").exists() else None
    if control is not None:
        check_reader_deck(run/"effective.nml", finest=finest_run)
    finest = 14 if control is not None else (finest_run or 12)
    label = model
    if model == "newton":
        model = "q"  # Same baryon-only reader, inventory and composite Poisson diagnostics.
    root = run if control is None else control
    level = 20 if control is None else 22
    log = (root/"rank_0.log").read_text()
    assert "Run completed" in log and "FFTW3 CPU direct Poisson solver enabled" in log
    assert log.count("IC/namelist omega_b consistent:")>=5
    slot = 19 if model=="q" else 18
    assert re.search(rf"RAR_BIRTH_MASK slot={slot} min_level=\s*{level}\s+cut=\s*0\.500",log)
    assert re.search(r"Main step=\s*1\b",log)
    prefix = "before_native_return" if model=="q" else "before_agn"
    size = 34 if model=="q" else 33
    normalized = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1",log)
    begin = records(normalized,"RAR_GLOBAL_INVENTORY_V1"+prefix,size)
    assert len(begin) and np.isfinite(begin).all() and begin[0,0]==0
    assert np.all(begin[:,2]==slot) and np.all(begin[:,3]>0) and np.all(begin[:,7]>0)
    np.testing.assert_allclose(begin[:,9]/begin[:,3],.76,atol=1e-6,rtol=0)
    np.testing.assert_allclose(begin[:,10]/begin[:,3],.24,atol=1e-6,rtol=0)
    assert np.all(begin[:,8]==0) and np.all(begin[:,slot+2]>0)
    result=dict(model=label,initial_gas_mass_box=float(begin[0,3]),
                inventory_epoch=float(begin[0,1]),inventory_leaves=int(begin[0,slot+3]),
                hydrogen_fraction=float(begin[0,9]/begin[0,3]),helium_fraction=float(begin[0,10]/begin[0,3]))
    budget = tagged_gas(root, model, finest, 25 if control is None else 100)
    budget["measured_mass_box"] = float(begin[0,slot+2])
    budget["relative_difference"] = budget["measured_mass_box"]/budget["expected_mass_box"] - 1
    np.testing.assert_allclose(budget["measured_mass_box"], budget["expected_mass_box"], rtol=1e-5, atol=0)
    result["tagged_gas"] = budget
    if model=="l":
        if control is None:
            expected=json.loads((root/"capacity.json").read_text())["initial_lcdm_hierarchy"]["cdm"]
        else:
            expected=json.loads((control/"summary.json").read_text())["total_cdm"]
        assert int(begin[0,22])==expected
        assert "FFT direct solve DONE" in log
        np.testing.assert_allclose(begin[0,23],1-.0493017/.315,rtol=1e-7)
        result.update(initial_cdm=expected,cdm_mass_box=float(begin[0,23]))
    else:
        if np.any(begin[0,slot+4:slot+6] != 0):
            raise ValueError("Collisionless dark matter found in the baryon-only QUMOND run")
        result["initial_cdm"] = 0
        pub=records(log,"RAR_QUMOND_PUBLICATION_V1",10)
        end=records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
        assert len(pub)>=2 and len(end)>=1 and np.isfinite(pub).all() and np.isfinite(end).all()
        assert np.max(abs(pub[:,5:7]))<=1e-9 and np.max(abs(pub[:,7]))<=1e-12
        assert np.all(pub[:,9]>0) and end[0,0]==0 and end[0,2]>end[0,1]
        result.update(force_rms_code=pub[:,9].tolist(),max_relative_solver_residual=float(np.max(abs(pub[:,5:7]))))
    if finest == 13:
        endpoint = "after_native_birth" if model == "q" else "after_cooling"
        final = records(normalized, "RAR_GLOBAL_INVENTORY_V1"+endpoint, size)[-1]
        assert np.isfinite(final).all() and final[0] == 0 and final[2] == slot
        assert final[1] > .01 and final[3] > 0 and final[7] > 0
        assert final[slot+4] == begin[0,slot+4]
        # Native sink masses already include the associated cloud representation.
        baryon_columns = [3, slot+7, slot+10]
        original = begin[0, baryon_columns].sum()
        updated = final[baryon_columns].sum()
        np.testing.assert_allclose(updated, original, rtol=1e-9, atol=0)
        result.update(finest_ic_level=finest, final_aexp=float(final[1]),
                      final_gas_mass_box=float(final[3]),
                      relative_baryon_mass_change=float((updated-original)/original),
                      final_stars=int(final[slot+6]), final_sinks=int(final[slot+14]))
    return result


if __name__=="__main__":
    print(json.dumps(audit(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)==3 else None),indent=2,allow_nan=False))
