#!/bin/bash
#SBATCH --job-name=rar-hilbert-restore
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_hilbert_restore_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_hilbert_restore_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
model=${2:-newton}
fft_artifact=${3:-}
extension=${4:-}
[[ "$model" == newton || "$model" == qumond || "$model" == stellar || "$model" == adaptive || "$model" == zoom-tracer ]]
if [[ -n "$extension" ]]; then
    [[ "$model" == zoom-tracer && -n "$fft_artifact" ]]
    [[ "$extension" == --extend-level || "$extension" == --extend-refine ]]
fi
script=provenance/tools/rar_hilbert_restore.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$script")
donor=$base/builds/paired_fft_1760792
verified=$base/runs/qumond_mpi_stellar_1763434
fixture=$base/runs/qumond_cosmo_stellar_1751171
(cd "$donor"; grep -Fxq FFT_BUILD_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256)
(cd "$verified"; grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256 parents.sha256 inherited_objects.sha256)
(cd "$fixture"; grep -Fxq COSMO_STELLAR_TRANSACTIONS_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
out=$base/runs/rar_hilbert_restore_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
mkdir continuous resume
last_step=5
interval=2
ic_source=$fixture
if [[ "$model" == stellar || "$model" == adaptive || "$model" == zoom-tracer ]]; then
    last_step=9
    interval=4
    ic_source=$verified
    sed -e '/ nremap=0/a\ ordering="hilbert"' -e "s/^ nstepmax=8$/ nstepmax=$last_step/" \
        -e "s/^ foutput=1000000000$/ foutput=$interval/" "$verified/ranks_4/run/effective.nml" > continuous/effective.nml
    if [[ "$model" == adaptive || "$model" == zoom-tracer ]]; then
        sed -i -e 's/^ ic_refmap_fixed=.true.$/ ic_refmap_fixed=.false./' \
            -e '/^ ngridtot=15000$/a\ ngridmax_auto=.false.' \
            -e 's/^ m_refine=.*$/ m_refine=60.,7.02,8*1.d9\n interpol_var=0\n interpol_type=0/' continuous/effective.nml
    fi
else
    sed -e '/^&stellar_enrichment_params$/,/^\/$/d' -e '/ nremap=0/a\ ordering="hilbert"' -e 's/ pic=.true./ pic=.false./' \
        -e 's/ use_mond=.true./ use_mond=.false./' -e 's/ cooling=.true./ cooling=.false./' \
        -e 's/ metal=.true./ metal=.false./' -e 's/ eps_star=0.3/ eps_star=0./' -e 's/ nstepmax=4/ nstepmax=5/' -e 's/ foutput=1000000000/ foutput=2/' \
        "$fixture/qumond_zero/effective.nml" > continuous/effective.nml
    if [[ "$model" == qumond ]]; then
        sed -i 's/ use_mond=.false./ use_mond=.true./' continuous/effective.nml
    fi
    git -C "$repo" show "$revision:provenance/tools/qumond_g434_first_step.sbatch" \
        | sed -n '/^&STELLAR_ENRICHMENT_PARAMS$/,/^\/$/p' >> continuous/effective.nml
fi
for level in 3 4 5; do
    if [[ "$model" == zoom-tracer ]]; then
        mkdir "ic$level"
        for field in "$ic_source/ic$level"/ic_*; do
            ln -s "$field" "ic$level/"
        done
    else
        ln -s "$ic_source/ic$level" "ic$level"
    fi
done
ln -s "$fixture/ssp" ssp
if [[ -n "$extension" ]]; then
    grep -Fxq ' levelmax=10' continuous/effective.nml
    # The preserved sink interface needs at least this cap for its
    # Bondi sampling radius. Keep the source switches on before birth.
    sed -i -e 's/^ n_star=0.01$/ n_star=1.d10/' \
        -e '/^ create_sinks=.true.$/a\ n_sink=1.d10' continuous/effective.nml
fi
if [[ "$extension" == --extend-refine ]]; then
    # This fixture exercises newly occupied cells without changing
    # an active Bondi sampler's effective radius.
    sed -i -e 's/^ levelmax=10$/ levelmax=5/' \
        -e 's/^ sink=.true.$/ sink=.false./' \
        -e 's/^ create_sinks=.true.$/ create_sinks=.false./' \
        -e 's/^ m_refine=60\.,7\.02,8\*1\.d9$/ m_refine=60.,7.02,0.9,7*1.d9/' continuous/effective.nml
fi
sed -e '/ outformat='\''hdf5'\''/a\ informat="hdf5"' -e 's/ nrestart=0/ nrestart=1/' \
    -e "s/^ foutput=$interval$/ foutput=$((2*interval))/" continuous/effective.nml > resume/effective.nml
if [[ "$extension" == --extend-level ]]; then
    sed -i -e 's/^ levelmax=10$/ levelmax=11/' -e 's/^ nsubcycle=10\*1$/ nsubcycle=11*1/' resume/effective.nml
elif [[ "$extension" == --extend-refine ]]; then
    sed -i 's/^ levelmax=5$/ levelmax=6/' resume/effective.nml
    grep -Fxq ' m_refine=60.,7.02,0.9,7*1.d9' resume/effective.nml
    grep -Fxq ' sink=.false.' resume/effective.nml
fi
printf '%s checkpoint verification with four CPU ranks. %s/{continuous,resume}/effective.nml. noutput=1 aout=1.1 tout=1e100 fbackup=1e9. Continuous snapshots at steps %s and %s. Resume writes only at step %s. Three dumps, <=64 MiB each, up to 256 MiB total with logs and build. Available bytes %s.\n' \
    "$model" "$out" "$interval" "$((2*interval))" "$((2*interval))" "$free" > storage.txt
cat storage.txt
git -C "$repo" archive "$revision" patch/lagRamses/{backup_hdf5,restore_hdf5,amr_step.jaehyun,qumond_composite_runtime,poisson_commons,flag_utils.kjhan,init_part,init_time.kjhan,qumond_composite_particles}.f90 \
    patch/lagRamses/{amr_index.h,bimond_rational.f90} patch/cuRamses/adaptive_loop.jaehyun.f90 \
    tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py \
    provenance/tools/{qumond_zoom_tracer,lcdm_g434_metal_layout,g434_active_cap_restart}.py | tar xf -
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
while IFS= read -r flag; do unset "$flag"; done < <(compgen -e RAR_ || true)
python=/home/kjhan/miniconda3/bin/python
if [[ -n "$fft_artifact" ]]; then
    test "$model" = zoom-tracer
    [[ "$fft_artifact" =~ ^[0-9]+$ ]]
    fft=$base/builds/qumond_g434_fft_$fft_artifact
    (cd "$fft"
     grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 parents.sha256 reference_objects.sha256)
    cmp "$fft/reference-final3d" "$base/runs/rar_hilbert_restore_1763964/ramses_final3d"
    cp "$fft/ramses_final3d" .
    sha256sum "$fft/artifacts.sha256" ramses_final3d > build.log
    export RAR_QUMOND_MPI_FFT=1
    if [[ -n "$extension" ]]; then
        mv ramses_final3d unchanged-final3d
        "$python" -B - "$donor" "$verified" "$fft" "$base/runs/rar_hilbert_restore_1763964" <<'PY' >> build.log 2>&1
import shlex
import subprocess
import sys
from pathlib import Path

donor, verified, fft, restart = map(Path, sys.argv[1:])
compile_command = shlex.split(next(
    line for line in (donor / "make.log").read_text().splitlines()
    if line.startswith("mpiifx ") and line.endswith(" -o restore_hdf5.o")
))
compile_command[1:1] = [f"-I{restart}", f"-I{verified}", f"-I{donor / 'source/bin'}", "-Ipatch/lagRamses"]
source = compile_command.index("../patch/lagRamses/restore_hdf5.f90")
compile_command[source] = "patch/lagRamses/restore_hdf5.f90"
link = shlex.split(next(
    line for line in (fft / "build.log").read_text().splitlines()
    if line.startswith("mpiifx ") and " -o ramses_final3d " in line
))
for i, arg in enumerate(link):
    if Path(arg).name == "restore_hdf5.o":
        link[i] = "restore_hdf5.o"
    elif arg == "qumond_composite.o":
        link[i] = str(fft / arg)
for command in (compile_command, link):
    print(shlex.join(command), flush=True)
    subprocess.run(command, check=True)
PY
        sha256sum patch/lagRamses/restore_hdf5.f90 unchanged-final3d ramses_final3d >> build.log
    fi
fi
if [[ "$model" == zoom-tracer ]]; then
    env -u LD_LIBRARY_PATH "$python" -B provenance/tools/qumond_zoom_tracer.py . 3 5
fi
if [[ -z "$fft_artifact" ]]; then
"$python" -B - "$donor" "$verified" "$model" <<'PY' > build.log 2>&1
import shlex
import subprocess
import sys
from pathlib import Path
donor, verified = map(Path, sys.argv[1:3])
bin_dir = donor / "source/bin"
commands = [line for path in (donor / "make.log", verified / "build.log")
            for line in path.read_text().splitlines() if line.startswith("mpiifx ")]
replaced = ("poisson_commons.o", "qumond_composite_particles.o", "qumond_composite_runtime.o",
            "init_part.o", "init_time.kjhan.o", "amr_step.jaehyun.o",
            "adaptive_loop.jaehyun.o", "backup_hdf5.o", "restore_hdf5.o")
if sys.argv[3] == "zoom-tracer":
    replaced += ("flag_utils.kjhan.o",)
for obj in replaced:
    template = "poisson_commons.o" if obj == "flag_utils.kjhan.o" else obj
    command = shlex.split(next(line for line in commands if line.endswith(f" -o {template}")))
    command[-1] = obj
    if "-I../patch/lagRamses" in command:
        command[command.index("-I../patch/lagRamses")] = "-Ipatch/lagRamses"
    command[1:1] = [f"-I{verified}", f"-I{bin_dir}"]
    source = next(i for i, arg in enumerate(command) if arg.endswith(".f90"))
    name = "flag_utils.kjhan.f90" if obj == "flag_utils.kjhan.o" else Path(command[source]).name
    source_patch = "cuRamses" if obj == "adaptive_loop.jaehyun.o" else "lagRamses"
    command[source] = f"patch/{source_patch}/{name}"
    subprocess.run(command, check=True)
link = shlex.split(next(line for line in (verified / "build.log").read_text().splitlines()
                        if line.startswith("mpiifx ") and " -o ramses_final3d " in line))
for i, arg in enumerate(link):
    if arg.endswith(".o"):
        link[i] = Path(arg).name if Path(arg).name in replaced else str(verified / arg)
subprocess.run(link, check=True)
PY
fi
if [[ "$model" != newton ]]; then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01
fi
if [[ "$model" == stellar || "$model" == adaptive || "$model" == zoom-tracer ]]; then
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_EVOLVE_DT=0.05
    if [[ "$extension" == --extend-refine ]]; then export RAR_QUMOND_EVOLVE_DT=0.01; fi
    if [[ "$extension" != --extend-refine ]]; then
        export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1
    fi
    export RAR_COOLING_FRW_INTEGRAL=1 PHASE0_STELLAR_ENRICHMENT=1 RAR_AGN_COMMIT_LEDGER=1
    export RAR_SINK_ACCRETION_LEDGER=1
    export PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
fi
if [[ "$model" == adaptive || "$model" == zoom-tracer ]]; then
    export RAR_QUMOND_COMPOSITE_REGRID=1
fi
if [[ "$model" == zoom-tracer ]]; then
    export RAR_QUMOND_ZOOM_TRACER=1
fi
if [[ -n "$fft_artifact" ]]; then
    printf 'Use adaptive MPI FFT build %s.\n' "$fft_artifact" >> storage.txt
fi
for mode in continuous resume; do
    (
        cd "$mode"
        if [[ "$mode" == resume ]]; then
            ln -s ../continuous/output_00001 output_00001
            export RAR_HDF5_PRESERVE_HILBERT=1
        fi
        executable=../ramses_final3d
        if [[ -n "$extension" && "$mode" == continuous ]]; then executable=../unchanged-final3d; fi
        srun --mpi=pmi2 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
            "$executable" effective.nml > launcher.log 2>&1
        cp rank_0.log run.log
        grep -Fq 'Run completed' run.log
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:' run.log; then exit 1; fi
        test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
        test "$(find . -maxdepth 1 -type d -name 'output_*' | wc -l)" -eq "$([[ "$mode" == continuous ]] && echo 2 || echo 1)"
    )
done
grep -Fq 'HDF5: streaming restore with saved Hilbert ownership' resume/run.log
if [[ "$extension" == --extend-level ]]; then
    grep -Eq 'RAR_QUMOND_RESTART_LEVEL_EXTENSION_V1[[:space:]]+10[[:space:]]+11' resume/run.log
elif [[ "$extension" == --extend-refine ]]; then
    grep -Eq 'RAR_QUMOND_RESTART_LEVEL_EXTENSION_V1[[:space:]]+5[[:space:]]+6' resume/run.log
fi
if [[ "$model" != newton ]]; then
    grep -Fq RAR_QUMOND_RESTART_CLOCK_V1 resume/run.log
    test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 continuous/run.log)" -eq "$last_step"
    test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 resume/run.log)" -eq "$((last_step-interval))"
fi
for path in continuous/output_0000{1,2} resume/output_00002; do
    test -f "$path/COMPLETE"
    test "$(stat -c %s "$path"/data_*.h5)" -le 67108864
done
if [[ "$extension" == --extend-refine ]]; then
    env -u LD_LIBRARY_PATH "$python" -B provenance/tools/g434_active_cap_restart.py > summary.json
else
env -u LD_LIBRARY_PATH "$python" -B - "$model" "$interval" "$extension" <<'PY' > summary.json
import json
import sys
from pathlib import Path
import h5py
import numpy as np
with h5py.File("continuous/output_00001/data_00001.h5") as checkpoint, \
     h5py.File("continuous/output_00002/data_00002.h5") as uninterrupted, \
     h5py.File("resume/output_00002/data_00002.h5") as resumed:
    old_cap, new_cap = [int(file["header"].attrs["nlevelmax"].item()) for file in (checkpoint, resumed)]
    if sys.argv[3]:
        np.testing.assert_equal((old_cap, new_cap), (10, 11))
        assert not any(int(name.removeprefix("level_")) > old_cap and len(group["xg_1"])
                       for name, group in resumed["amr"].items())
        for file in (checkpoint, uninterrupted, resumed):
            assert file["sinks"].attrs["nsink"].item() == file["particles"].attrs["npart_total"].item() == 0
        for field in ("qumond_proper_time", "qumond_source_generation"):
            np.testing.assert_allclose(uninterrupted["header"].attrs[field], resumed["header"].attrs[field], rtol=1e-12)
    else:
        np.testing.assert_equal(new_cap, old_cap)
    key_scale = 8 ** (new_cap - old_cap)
    for field in ("bound_key", "bound_key_middle", "bound_key_low"):
        np.testing.assert_array_equal(key_scale * checkpoint["domain"][field][:], resumed["domain"][field][:])
    for field in ("aexp", "time", "nstep_coarse"):
        np.testing.assert_allclose(uninterrupted["header"].attrs[field], resumed["header"].attrs[field], rtol=1e-12)
    errors, gravity_errors = {}, {}
    for level in uninterrupted["hydro"]:
        mesh_ref, mesh_res = (file["amr"][level] for file in (uninterrupted, resumed))
        np.testing.assert_array_equal(mesh_ref["ngrid_per_cpu"][:], mesh_res["ngrid_per_cpu"][:])
        order = [np.lexsort([mesh[f"xg_{i}"][:] for i in (3, 2, 1)]) for mesh in (mesh_ref, mesh_res)]
        for field in ("xg_1", "xg_2", "xg_3"):
            np.testing.assert_array_equal(mesh_ref[field][:][order[0]], mesh_res[field][:][order[1]])
        if sys.argv[3]:
            np.testing.assert_array_equal(*(mesh["son_flag"][:].reshape(-1, 8)[idx]
                                           for mesh, idx in zip((mesh_ref, mesh_res), order)))
            for field in ("phi", "f_1", "f_2", "f_3"):
                ref, res = [file["gravity"][level][field][:].reshape(-1, 8)[idx]
                            for file, idx in zip((uninterrupted, resumed), order)]
                gravity_errors[f"{level}/{field}"] = float(np.max(abs(ref-res)) / max(np.max(abs(ref)), 1e-30))
        for field in uninterrupted["hydro"][level]:
            ref, res = [file["hydro"][level][field][:].reshape(-1, 8)[idx]
                        for file, idx in zip((uninterrupted, resumed), order)]
            errors[f"{level}/{field}"] = float(np.max(abs(ref-res)) / max(np.max(abs(ref)), 1e-30))
    if not errors or max(errors.values()) > 5e-8:
        raise ValueError(errors)
    output = dict(max_relative_hydro_difference=max(errors.values()), field_differences=errors)
    if sys.argv[3]:
        if max(gravity_errors.values()) > 1e-6:
            raise ValueError(gravity_errors)
        output.update(initial_level_cap=old_cap, resumed_level_cap=new_cap, hilbert_key_scale=key_scale,
                      maximum_relative_gravity_difference=max(gravity_errors.values()))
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
    if sys.argv[1] in ("stellar", "adaptive", "zoom-tracer") and not sys.argv[3]:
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
PY
fi
test "$(du -sb "$out" | cut -f1)" -lt 268435456
sha256sum job.sbatch revision.txt summary.json storage.txt build.log */effective.nml */run.log \
    continuous/output_*/data_*.h5 resume/output_00002/data_00002.h5 > artifacts.sha256
if [[ "$extension" == --extend-refine ]]; then
    sha256sum provenance/tools/g434_active_cap_restart.py >> artifacts.sha256
fi
echo HILBERT_STREAMING_CHECKPOINT_VERIFIED > COMPLETE
