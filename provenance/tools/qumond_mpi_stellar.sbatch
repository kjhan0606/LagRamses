#!/bin/bash
#SBATCH --job-name=rar-q-mpi-stars
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_stellar_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_stellar_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=$1
build_parent=${2:-}
mode=${3:-stationary}
fft_layout=${4:-replicated}
case "$fft_layout" in
    replicated|mpi_fft) ;;
    *) echo 'Expected replicated or mpi_fft preconditioner layout' >&2; exit 2 ;;
esac
case "$mode" in
    stationary) steps=4; budget=268435456 ;;
    drift) steps=8; budget=268435456 ;;
    adaptive|sink|sink_pair|fresh) steps=8; budget=2147483648 ;;
    *) echo 'Expected stationary, drift, adaptive, sink, sink_pair or fresh fixture' >&2; exit 2 ;;
esac
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_mpi_stellar.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt "$budget"
out=$base/runs/qumond_mpi_stellar_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
donor=$base/builds/paired_fft_1760792
fixture=$base/runs/qumond_cosmo_stellar_1751171
cloud=$base/analysis/qumond_native_partition_1763018
(cd "$donor"; grep -Fxq FFT_BUILD_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256)
(cd "$fixture"; grep -Fxq COSMO_STELLAR_TRANSACTIONS_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256)
(cd "$cloud"; grep -Fxq QUMOND_NATIVE_PARTITION_CHECKED COMPLETE; sha256sum --status -c artifacts.sha256)
sha256sum "$donor/inputs.sha256" "$fixture/inputs.sha256" "$cloud/artifacts.sha256" > parents.sha256
git -C "$repo" archive "$revision" -- amr/mpi_mod.f90 \
    patch/lagRamses/{amr_index.h,bimond_rational.f90,qumond_composite.f90,qumond_composite_clouds.f90,qumond_composite_particles.f90,qumond_composite_sinks.f90,qumond_native_partition.f90,poisson_commons.f90,qumond_composite_runtime.f90,amr_step.jaehyun.f90,star_formation.kjhan.f90,init_part.f90,sink_particle.kjhan.f90} \
    provenance/tools/rar_native_particles.py \
    tests/{check_grafic_zoom_reader,check_qumond_cosmo_step,check_qumond_cosmo_stellar,check_qumond_mpi_stellar,stage_qumond_mpi_stellar_drift,stage_qumond_mpi_sink,check_qumond_mpi_sink}.py | tar xf -
python=/home/kjhan/miniconda3/bin/python
ic_source=$fixture
deck="$fixture/qumond_zero/effective.nml"
if [[ "$mode" == sink || "$mode" == sink_pair ]]; then
    sink_fixture=$base/runs/qumond_seed_1753181
    (cd "$sink_fixture"; grep -Fxq PAIR_EXECUTION_COMPLETE COMPLETE; sha256sum --status -c inputs.sha256)
    sha256sum "$sink_fixture/inputs.sha256" >> parents.sha256
    "$python" -Bs tests/stage_qumond_mpi_sink.py "$sink_fixture" "$fixture" "$out" > sink_fixture.json
    ic_source=$out
    deck="$sink_fixture/on/effective.nml"
elif [[ "$mode" == fresh ]]; then
    sink_fixture=$base/runs/qumond_fresh_1755163
    (cd "$sink_fixture"; grep -Fxq QUMOND_FRESH_COMPLETE COMPLETE; sha256sum --status -c inputs.sha256)
    sha256sum "$sink_fixture/inputs.sha256" >> parents.sha256
    "$python" -Bs tests/stage_qumond_mpi_sink.py "$sink_fixture" "$fixture" "$out" > sink_fixture.json
    ic_source=$out
    deck="$sink_fixture/seed/effective.nml"
elif [[ "$mode" != stationary ]]; then
    "$python" -Bs tests/stage_qumond_mpi_stellar_drift.py "$fixture" "$out" > drift.json
    ic_source=$out
fi
for n in 1 4; do
    mkdir -p "ranks_$n/run"
    ln -s "$fixture/ssp" "ranks_$n/ssp"
    for lev in 3 4 5; do ln -s "$ic_source/ic$lev" "ranks_$n/ic$lev"; done
    path="$out/ranks_$n/run/effective.nml"
    sed -E "s/^ nstepmax=[0-9]+$/ nstepmax=$steps/" "$deck" > "$path"
    ic_refmap=.true.
    physical_sink=.false.
    if [[ "$mode" == sink || "$mode" == sink_pair || "$mode" == fresh ]]; then
        create_sinks=.true.
        physical_sink=.true.
        if [[ "$mode" == sink || "$mode" == sink_pair ]]; then
            cp "$sink_fixture/on/ic_sink" "ranks_$n/run/ic_sink"
            if [[ "$mode" == sink_pair ]]; then
                # The reader adds half the box to the three position columns.
                echo '1.5e-8 -0.40625 -0.40625 -0.40625 0 0 0 0 0 0.1 0 0' >> "ranks_$n/run/ic_sink"
            fi
            ic_refmap=.false.
            create_sinks=.false.
        fi
        sed -i 's/^ agn_coarse_dump=.true.$/ agn_coarse_dump=.false./' "$path"
        for setting in sink_refine=.false. sink_AGN=.true. bondi=.true. agn_coarse_dump=.false. "create_sinks=$create_sinks"; do
            grep -Fxq " $setting" "$path"
        done
    fi
    if [[ "$mode" == adaptive ]]; then
        ic_refmap=.false.
        sed -i -e 's/^ ic_refmap_fixed=.true.$/ ic_refmap_fixed=.false./'             -e '/^ ngridtot=/a\ ngridmax_auto=.false.'             -e 's/^ m_refine=.*$/ m_refine=60., 7.02, 3*-1.\n interpol_var=0\n interpol_type=0/' "$path"
        for setting in 'm_refine=60., 7.02, 3*-1.' interpol_var=0 interpol_type=0 ngridmax_auto=.false.; do
            grep -Fxq " $setting" "$path"
        done
    fi
    for setting in cosmo=.true. pic=.true. hydro=.true. poisson=.true. use_mond=.true. use_fftw=.true. \
        "nstepmax=$steps" noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        "sink=$physical_sink" rt=.false. dust_mass_enabled=.false. metal=.true. cooling=.true. "cooling_method='original'" \
        "ic_refmap_fixed=$ic_refmap" abort_on_mg_nonconvergence=.true.; do
        grep -Fxq " $setting" "$path"
    done
    grep -Eq "^ +feedback_mode='channel_resolved'," "$path"
    printf '%s ranks=%s\n' "$path" "$n" >> output_policy.txt
done
printf '%s stellar gravity, cooling and feedback steps in the %s periodic three-level GRAFIC hierarchy. One unreachable a=1.1 output, tout=1e100 and foutput/fbackup=1e9. No snapshots or backups. Build and diagnostic budget %s bytes. Available bytes %s.\n' "$steps" "$mode" "$budget" "$free" >> output_policy.txt
printf 'Coarse FFT layout for the four-rank run: %s.\n' "$fft_layout" >> output_policy.txt
cat output_policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
if [[ -n "$build_parent" ]]; then
    [[ "$build_parent" =~ ^[1-9][0-9]*$ ]]
    prior=$base/runs/qumond_mpi_stellar_$build_parent
    prior_revision=$(cat "$prior/revision.txt")
    git -C "$repo" diff --quiet "$prior_revision" "$revision" -- amr bin patch
    grep -Fq 'Run completed' "$prior/ranks_1/run/rank_0.log"
    grep -Fq 'Run completed' "$prior/ranks_4/run/rank_0.log"
    (cd "$prior"; sha256sum --status -c parents.sha256 inherited_objects.sha256)
    sha256sum "$prior/ramses_final3d" >> parents.sha256
    cp "$prior/"{ramses_final3d,compiler.txt,build.log,inherited_objects.sha256} .
    cmp ramses_final3d "$prior/ramses_final3d"
else
mpiifx --version > compiler.txt
cmp compiler.txt "$donor/compiler.txt"
"$python" - "$donor" > build.log 2>&1 <<'PY'
from hashlib import sha256
from pathlib import Path
import shlex
import subprocess
import sys

donor = Path(sys.argv[1])
bin_dir = donor / "source/bin"
commands = (donor / "make.log").read_text().splitlines()
template = shlex.split(next(line for line in commands
                            if line.startswith("mpiifx ") and line.endswith(" -o qumond_composite.o")))
flags = template[:template.index("-c")]
flags[flags.index("-I../patch/lagRamses")] = "-Ipatch/lagRamses"
flags += [f"-I{bin_dir}"]
units = ("qumond_composite", "qumond_composite_clouds", "qumond_native_partition",
         "poisson_commons", "qumond_composite_particles", "qumond_composite_sinks",
         "qumond_composite_runtime", "amr_step.jaehyun", "star_formation.kjhan",
         "init_part", "sink_particle.kjhan")
sources = {"mpi_mod.o": "amr/mpi_mod.f90"}
sources.update((f"{unit}.o", f"patch/lagRamses/{unit}.f90") for unit in units)
link = shlex.split(next(line for line in commands if line.startswith("mpiifx ") and " -o ramses_final3d " in line))
inherited = {bin_dir / arg for arg in link if arg.endswith(".o") and arg not in sources}
with Path("inherited_objects.sha256").open("w") as handle:
    for path in sorted(inherited):
        print(sha256(path.read_bytes()).hexdigest(), "", path, file=handle)
for obj, source in sources.items():
    args = flags + ["-c", source, "-o", obj]
    print(shlex.join(args), flush=True)
    subprocess.run(args, check=True)
args = [str(bin_dir / arg) if arg.endswith(".o") and arg not in sources else arg for arg in link]
args[args.index("-o"):args.index("-o")] = [obj for obj in sources if obj not in args]
print(shlex.join(args), flush=True)
subprocess.run(args, check=True)
PY
fi
sha256sum --status -c inherited_objects.sha256
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.02 RAR_GLOBAL_INVENTORY=1
if [[ "$mode" == adaptive || "$mode" == sink || "$mode" == sink_pair ]]; then export RAR_QUMOND_COMPOSITE_REGRID=1; fi
if [[ "$mode" == sink || "$mode" == sink_pair || "$mode" == fresh ]]; then
    export RAR_QUMOND_SINK_SOURCES=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
    export RAR_COOLING_FRW_INTEGRAL=1
    if [[ "$mode" == fresh ]]; then
        export RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05 RAR_SINK_SITE_LEDGER=1
    else
        export RAR_QUMOND_EVOLVE_DT=0.00025
    fi
fi
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1 RAR_COOLING_COMMIT_LEDGER=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 PHASE0_STELLAR_ENRICHMENT=1
export PHASE0_YIELD_TABLE="$fixture/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$fixture/ssp/snia_effective_ssp_runtime.nml"
test "$SLURM_JOB_NUM_NODES" -le 2
for n in 1 4; do
    (
        cd "ranks_$n/run"
        if [[ "$fft_layout" == mpi_fft && "$n" == 4 ]]; then
            export RAR_QUMOND_MPI_FFT=1
        fi
        nodes=1
        if [[ "$n" == 4 && "$SLURM_JOB_NUM_NODES" == 2 ]]; then
            nodes=2
            export I_MPI_FABRICS=shm:ofi
        fi
        srun --mpi=pmi2 --nodes="$nodes" --ntasks="$n" --ntasks-per-node="$((n/nodes))" \
            --distribution=block:block --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
            bash -c 'printf "MPI rank %s on %s\n" "$SLURM_PROCID" "$(hostname -s)"; exec "$@"' _ \
            ../../ramses_final3d effective.nml > launcher.log 2>&1
        awk '/^MPI rank / {print $3, $5}' rank_*.log | sort -n > placement.txt
        test "$(wc -l < placement.txt)" -eq "$n"
        test "$(awk '{print $2}' placement.txt | sort -u | wc -l)" -eq "$nodes"
        test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    )
done
test "$(du -sb "$out" | cut -f1)" -lt "$budget"
if [[ "$mode" == sink || "$mode" == sink_pair || "$mode" == fresh ]]; then
    "$python" -B tests/check_qumond_mpi_sink.py . "$steps" "$mode" > summary.json
else
    "$python" -B tests/check_qumond_mpi_stellar.py . --steps "$steps" --mode "$mode" > summary.json
fi
sha256sum --status -c parents.sha256 inherited_objects.sha256
sha256sum ramses_final3d job.sbatch revision.txt compiler.txt parents.sha256 inherited_objects.sha256 build.log \
    output_policy.txt summary.json tests/*.py ranks_*/run/{effective.nml,launcher.log,placement.txt,rank_*.log,particles*.tsv,particle_step*.tsv} > artifacts.sha256
if [[ "$mode" == sink || "$mode" == sink_pair || "$mode" == fresh ]]; then
    sha256sum sink_fixture.json ic{3,4,5}/ic_pvar_* ranks_*/run/{sink_step*.tsv,sinks_epoch*.tsv} >> artifacts.sha256
    if [[ "$mode" == sink || "$mode" == sink_pair ]]; then sha256sum ranks_*/run/ic_sink >> artifacts.sha256; fi
    echo RAR_QUMOND_MPI_SINK_VERIFIED > COMPLETE
else
    if [[ "$mode" != stationary ]]; then sha256sum drift.json ic{3,4,5}/ic_velby >> artifacts.sha256; fi
    echo RAR_QUMOND_MPI_STELLAR_VERIFIED > COMPLETE
fi
