import json
import sys
from pathlib import Path
import h5py
import numpy as np
with h5py.File("continuous/output_00001/data_00001.h5") as checkpoint, \
     h5py.File("continuous/output_00002/data_00002.h5") as uninterrupted, \
     h5py.File("resume/output_00002/data_00002.h5") as resumed:
    for field in ("bound_key", "bound_key_middle", "bound_key_low"):
        np.testing.assert_array_equal(checkpoint["domain"][field][:], resumed["domain"][field][:])
    for field in ("aexp", "time", "nstep_coarse"):
        np.testing.assert_allclose(uninterrupted["header"].attrs[field], resumed["header"].attrs[field], rtol=1e-12)
    errors = {}
    for level in uninterrupted["hydro"]:
        mesh_ref, mesh_res = (file["amr"][level] for file in (uninterrupted, resumed))
        np.testing.assert_array_equal(mesh_ref["ngrid_per_cpu"][:], mesh_res["ngrid_per_cpu"][:])
        order = [np.lexsort([mesh[f"xg_{i}"][:] for i in (3, 2, 1)]) for mesh in (mesh_ref, mesh_res)]
        for field in ("xg_1", "xg_2", "xg_3"):
            np.testing.assert_array_equal(mesh_ref[field][:][order[0]], mesh_res[field][:][order[1]])
        for field in uninterrupted["hydro"][level]:
            ref, res = [file["hydro"][level][field][:].reshape(-1, 8)[idx]
                        for file, idx in zip((uninterrupted, resumed), order)]
            errors[f"{level}/{field}"] = float(np.max(abs(ref-res)) / max(np.max(abs(ref)), 1e-30))
    if not errors or max(errors.values()) > 5e-8:
        raise ValueError(errors)
    output = dict(max_relative_hydro_difference=max(errors.values()), field_differences=errors)
    if sys.argv[1] == "zoom-tracer":
        checkpoints = (checkpoint, uninterrupted, resumed)
        for hdf in checkpoints:
            mode = int(np.asarray(hdf["header"].attrs["qumond_source_mode"]).item())
            if not mode & 16:
                raise ValueError("Missing checkpoint zoom-tracer source bit")
        ratios = []
        tracer_mass = 0.
        for name, group in uninterrupted["hydro"].items():
            level = int(name.removeprefix("level_"))
            if level < 3:
                continue
            leaves = uninterrupted["amr"][name]["son_flag"][:] == 0
            tracer = group["uold_18"][:][leaves]
            ratios.extend(tracer / group["uold_1"][:][leaves])
            tracer_mass += tracer.sum() * 8.**(-level)
        low, high = min(ratios), max(ratios)
        if not (0. < low < high < 1.) or tracer_mass <= 0.:
            raise ValueError(f"Missing or invalid advected level tag: {low}, {high}")
        if "ic_pvar_00013" not in Path("continuous/run.log").read_text():
            raise ValueError("Missing initialization read receipt for the level tag")
        output.update(tracer_mass=tracer_mass, tracer_fraction_range=[low, high],
                      checkpoint_tracer_bit=16)
    if sys.argv[1] in ("stellar", "adaptive", "zoom-tracer"):
        stars = checkpoint["particles"]["identity"][:] > 0
        nsink = int(np.asarray(checkpoint["sinks"].attrs["nsink"]).item())
        if not stars.any() or nsink < 1:
            raise ValueError("The checkpoint must contain stars and a live black hole")
        particles = uninterrupted["particles"], resumed["particles"]
        indices = [np.flatnonzero(p["identity"][:] > 0) for p in particles]
        indices = [idx[np.argsort(p["identity"][:][idx])] for p, idx in zip(particles, indices)]
        for field in ("identity", "ptypep", "tpp", "indtab", "mp0"):
            np.testing.assert_array_equal(*(p[field][:][idx] for p, idx in zip(particles, indices)))
        particle_errors = {}
        for field in ("x_1", "x_2", "x_3", "v_1", "v_2", "v_3", "mass", "metallicity"):
            ref, res = [p[field][:][idx] for p, idx in zip(particles, indices)]
            particle_errors[field] = float(np.max(abs(ref-res)) / max(np.max(abs(ref)), 1e-30))
        if max(particle_errors.values()) > 5e-8:
            raise ValueError(particle_errors)
        sink_ref, sink_res = uninterrupted["sinks"], resumed["sinks"]
        np.testing.assert_array_equal(sink_ref["idsink"][:], sink_res["idsink"][:])
        for field in sink_ref.keys():
            ref, res = sink_ref[field][:], sink_res[field][:]
            np.testing.assert_allclose(res, ref, atol=1e-12*max(float(np.max(abs(ref))),1e-30), rtol=5e-8)
        growth = sink_ref["msink"][:] - checkpoint["sinks"]["msink"][:]
        if not np.all(growth > 0.):
            raise ValueError("The split run must include active black hole growth")
        sys.path.insert(0, "tests")
        from check_qumond_cosmo_step import records

        split = int(sys.argv[2])
        final = 2 * split
        receipt_sums = {}
        regrids = {}
        for run in ("continuous", "resume"):
            logs = [path.read_text() for path in sorted(Path(run).glob("rank_*.log"))]
            accretion = np.concatenate([records(log, "RAR_NATIVE_SINK_ACCRETION_V1", 50) for log in logs])
            feedback = np.concatenate([records(log.replace("RAR_NATIVE_PARTICLE_END_V1", "RAR_QUMOND_EVOLVE_END_V1"),
                                                "RAR_AGN_COMMIT_V1", 27, True) for log in logs])
            events = records(logs[0], "RAR_QUMOND_MPI_REGRID_V1", 4)
            regrids[run] = events[(events[:, 0] >= split) & (events[:, 0] < final)][:, [0, 2, 3]]
            if sys.argv[1] == "adaptive" and run == "continuous" and not np.any(events[:, 0] < split):
                raise ValueError("The checkpoint must follow an actual change of refinement")
            accreted = accretion[(accretion[:, 0] >= split) & (accretion[:, 0] < final), 8].sum()
            heat = feedback[(feedback[:, 0] >= split) & (feedback[:, 0] < final), 14].sum()
            if accreted <= 0. or heat <= 0.:
                raise ValueError(f"Missing active post-checkpoint accretion or heating in {run}")
            np.testing.assert_allclose(accreted, growth.sum(), rtol=5e-8)
            receipt_sums[run] = dict(sink_growth=float(accreted), agn_heat=float(heat))
        if sys.argv[1] == "adaptive":
            if len(regrids["resume"]) == 0:
                raise ValueError("The restart must be followed by an actual change of refinement")
            np.testing.assert_array_equal(regrids["resume"], regrids["continuous"])
            output.update(post_checkpoint_regrids=regrids["resume"].tolist())
        for quantity in ("sink_growth", "agn_heat"):
            np.testing.assert_allclose(receipt_sums["continuous"][quantity], receipt_sums["resume"][quantity], rtol=5e-8)
        output.update(stars_at_checkpoint=int(stars.sum()), black_holes_at_checkpoint=nsink,
                      post_checkpoint_mass_growth=growth.tolist(), final_stars=len(indices[0]),
                      maximum_relative_stellar_difference=max(particle_errors.values()), receipt_sums=receipt_sums)
    print(json.dumps(output, indent=2))
