#!/bin/bash
#SBATCH --job-name=rar-g434-start13
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_start13_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_start13_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
cic=0
thermal=0
tree=0
if [[ $# == 4 && $4 == --cic ]]; then cic=1
elif [[ $# == 4 && $4 == --tree ]]; then cic=1; thermal=1; tree=1
elif [[ $# == 4 && $4 == --cooling ]]; then cic=1; thermal=1
else test "$#" = 3; fi
revision=$1
[[ $2 =~ ^[0-9]+$ && $3 =~ ^[a-f0-9]{64}$ ]]
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
solver=9caad93707e30ecb12ce3e29449a0a46832f3b20
build=$base/builds/g434_birth_$2
ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/lcdm_g434_adaptive_start.sbatch")
grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE "$ic/COMPLETE"
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    echo "$3  PAYLOAD.sha256" | sha256sum -c --status
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
    grep -Fxq "source=$solver" revisions.txt
    test "$(git -C source rev-parse HEAD)" = "$solver"
    grep -Fxq phase=1 revisions.txt
    cmp phase.patch <(git -C "$repo" show "$revision:provenance/tools/g434_phase.patch")
    if ((cic)); then
        grep -Fxq cic=1 revisions.txt
        for f in g434_cic_trace.inc lcdm_g434_cic_patch.py; do
            cmp "$f" <(git -C "$repo" show "$revision:provenance/tools/$f")
        done
        if ((tree)); then
            grep -Fxq tree=1 revisions.txt
            for f in g434_tree.inc lcdm_g434_tree_patch.py; do
                cmp "$f" <(git -C "$repo" show "$revision:provenance/tools/$f")
            done
        else
            ! grep -Fxq tree=1 revisions.txt || exit 1
        fi
        cmp diagnostic.patch <(git -C source diff HEAD)
    else
        test "$(git -C source diff --name-only HEAD)" = patch/lagRamses/init_part.f90
    fi
)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 536870912000
root=$base/runs/g434_start13_$SLURM_JOB_ID
if ((thermal)); then root=$base/runs/g434_cool13_$SLURM_JOB_ID; fi
mkdir "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cd "$root"
cp "$0" job.sbatch
printf 'runner=%s\nsolver=%s\nbuild=%s\npayload=%s\n' "$revision" "$solver" "$build" "$3" > revisions.txt
archive=provenance/results/lcdm_g434_enclosing_z99_1746560
git -C "$repo" archive "$revision" \
  provenance/tools/lcdm_g434_{adaptive_start,startup_audit,phase_check,registration,mode_pairs,metal_layout,metal_pair,headers,reader_check,density_floor_summary,build_parity}.py \
  provenance/tools/lcdm_g434_registration.sh provenance/tools/lcdm_compare_start_density_floors.py \
  "$archive"/reader_1746923/{selected_inputs.sha256,reader_density_check.json,effective.nml} \
  "$archive"/measured/geometry_z99.json | tar -x
tools=$root/provenance/tools
if ((cic)); then
    git -C "$repo" archive "$revision" provenance/tools/lcdm_g434_cic_audit.py \
        provenance/results/g434_start13_1751233/{fixed,adaptive}/{effective.nml,audit.json} | tar -x
    ref=$root/provenance/results/g434_start13_1751233
    mkdir source
    files=(patch/lagRamses/init_part.f90 patch/cuRamses/{move,synchro}_fine.kjhan.f90)
    if ((tree)); then files+=(patch/cuRamses/diag_eint.f90); fi
    git -C "$repo" archive "$solver" "${files[@]}" | tar -x -C source
    (cd source; patch -s -p1 < "$build/phase.patch")
    python3 -IB "$build/lcdm_g434_cic_patch.py" source
    if ((tree)); then
        python3 -IB "$build/lcdm_g434_tree_patch.py" source
        git -C "$repo" archive "$revision" provenance/tools/lcdm_g434_tree.py provenance/results/g434_cool13_1751862/adaptive/run.log.gz | tar -x
    fi
    for f in "${files[@]}"; do cmp "source/$f" "$build/source/$f"; done
    echo '1baceffbdf185b3aa021cd148de1ce0efa226e29ff7972d50f7a22367ba8555b  trace_points.txt' > trace.sha256
    cp "$ic/g434/points.txt" trace_points.txt
    sha256sum -c --status trace.sha256
else
python3 -IB -c 'import sys,pathlib
sys.path.insert(0,sys.argv[1])
from lcdm_g434_phase_check import verify_patch
build=pathlib.Path(sys.argv[2])
verify_patch(build/"source",build/"phase.patch")' "$tools" "$build"
fi
bash "$tools/lcdm_g434_registration.sh" "$base" "$ic" "$archive"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
python3 -EB "$tools/lcdm_g434_build_parity.py" "$build" > build_check.json
cp "$build/ramses_final3d" .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256" | sha256sum -c --status
modes=(fixed adaptive)
purpose="adiabatic initialization only, z=99, two serial cases"
if ((thermal)); then
    modes=(adaptive)
    purpose="adaptive first step, z=99, primordial cooling and integrated FRW time"
    git -C "$repo" archive "$revision" provenance/tools/lcdm_g434_{adaptive_cooling,thermal_pair}.py \
        "$archive/reader_1746923/density_velocity.json" | tar -x
    export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
    unset RAR_COOLING_COMMIT_LEDGER
fi
printf '%s\nnoutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000 nstepmax=0\nexpected dumps and backups=0 free_bytes=%s\n' "$purpose" "$free" > output_policy.txt
if ((thermal)); then
    python3 -EB "$tools/lcdm_g434_adaptive_cooling.py" prepare "$ic" "$ref/adaptive"
else
    python3 -EB "$tools/lcdm_g434_startup_audit.py" prepare "$ic"
fi
for mode in "${modes[@]}"; do
    cd "$root/$mode"
    if ((!thermal)); then
        cp "$root/$archive/measured/geometry_z99.json" .
        python3 -EB "$tools/lcdm_g434_startup_audit.py" header "$ic"
    fi
    realpath effective.nml | tee -a "$root/output_policy.txt"
    sha256sum effective.nml header.json selected_inputs.sha256 ../ramses_final3d > inputs.sha256
    if ((cic)); then
        if ((!thermal)); then cmp effective.nml "$ref/$mode/effective.nml"; fi
        cp ../trace_points.txt .
        sha256sum -c --status ../trace.sha256
        cat ../trace.sha256 >> inputs.sha256
    fi
    audit_action=audit
    if ((tree)); then
        audit_action=tree
        echo "13dca6b62a4c1c8f48e3ef361b2771ea78989e66c5073f16d7d9fb10fabe47a1  effective.nml" | sha256sum -c --status
        echo "1da0fcbca1c362bd7c820d1eeea85b0025dc57a2065d5918da48fc1a56aa31f3  selected_inputs.sha256" | sha256sum -c --status
    fi
    srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
    sha256sum -c --status inputs.sha256
    if ((thermal)); then
        python3 -EB "$tools/lcdm_g434_adaptive_cooling.py" "$audit_action" "$ic" "$ref/adaptive"
    else
        python3 -EB "$tools/lcdm_g434_startup_audit.py" audit "$ic"
        if ((cic)); then
            python3 -EB "$tools/lcdm_g434_cic_audit.py" "$ref/$mode/audit.json" > cic.json
        fi
    fi
done
cd "$root"
sha256sum job.sbatch revisions.txt dmo.sha256 registration.sha256 registration.json output_policy.txt build_check.json > artifacts.sha256
for mode in "${modes[@]}"; do
    sha256sum "$mode"/{inputs.sha256,run.log,audit.json} >> artifacts.sha256
    if ((cic)); then sha256sum "$mode/cic.json" >> artifacts.sha256; fi
done
if ((cic)); then sha256sum trace.sha256 >> artifacts.sha256; fi
sha256sum -c --status artifacts.sha256
if ((thermal)); then echo G434_ADAPTIVE_COOLING_COMPLETE > COMPLETE
else echo G434_STARTUP_COMPARE_COMPLETE > COMPLETE; fi
