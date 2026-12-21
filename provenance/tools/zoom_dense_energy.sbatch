#!/bin/bash
#SBATCH --job-name=rar-dense-energy
#SBATCH --partition=normal
#SBATCH --ntasks=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_energy_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_energy_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_dense_energy.sbatch")
out=$base/runs/zoom_dense_energy_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch; echo "$rev" >revision.txt
trap 'echo "$LINENO" >"$out/FAILED"' ERR
solver=$base/runs/g451_first_q_1801737/ramses_final3d
modes=(dense smooth)
case ${2:-original} in
    original) ;;
    --regrid) modes=(dense injection) ;;
    *) exit 2 ;;
esac
for mode in "${modes[@]}"; do
    id=1804851
    [[ $mode != smooth ]] || id=1804858
    parent=$base/runs/zoom_q_aout_$id
    prefix=provenance/results/zoom_q_aout_1804858
    [[ $mode == smooth ]] || prefix+=/dense
    cmp "$parent/inputs.sha256" <(git -C "$repo" show "$rev:$prefix/inputs.sha256")
    (cd "$parent"; sha256sum --status --strict -c inputs.sha256)
    cmp "$parent/runtime.sh" <(git -C "$repo" show "$rev:provenance/tools/zoom_hydro_runtime.sh")
    dir=$out/$mode; mkdir -p "$dir/run"
    for name in ic3 ic4 ic5 ssp; do ln -s "$parent/$name" "$dir/$name"; done
    cp "$parent/fresh/effective.nml" "$dir/run/"
    if [[ $mode == injection ]]; then
        prod=$base/runs/g451_first_q_1801737/effective.nml
        grep -Fxq ' interpol_var=0' "$prod"; grep -Fxq ' interpol_type=0' "$prod"
        sed -i '/^ ivar_refine=/a\ interpol_type=0' "$dir/run/effective.nml"
    fi
    free=$(df -B1 --output=avail "$dir" | tail -1)
    test "$free" -gt 1073741824
    for param in noutput=1 aout=.020003 tout=1.0d100 foutput=1000000000 fbackup=1000000000; do grep -Fxq " $param" "$dir/run/effective.nml"; done
    echo "$dir/run/effective.nml: one possible dump at a=.020003, no backups, budget 128 MiB, available $free bytes." >>"$out/policy.txt"
    (
        cd "$dir/run"
        out=$dir; model=q
        source "$parent/runtime.sh"
        export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.001953125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.001953125 RAR_HDF5_PRESERVE_HILBERT=1
        export RAR_QUMOND_GRAVITY_KICKS=1 RAR_COOLING_COMMIT_LEDGER=1 RAR_COOLING_LEVEL_SUMMARY=1
        export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_SINK_SITE_LEDGER=1
        if [[ ${2:-original} == --regrid ]]; then export RAR_QUMOND_COMPOSITE_EXPORT=1; fi
        export FORT_BUFFERED=FALSE
        code=0
        srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$solver" effective.nml </dev/null || code=$?
        echo "$code" >exit_code
        shopt -s nullglob
        dumps=(output_*) backups=(backup_*)
        test "${#backups[@]}" = 0
        if [[ $mode == dense ]]; then
            test "$code" -ne 0
            grep -lF 'nonpositive raw evolving gas internal energy' rank_*.log >failed_ranks.txt
            test "${#dumps[@]}" = 0
        else
            test "$code" = 0
            grep -Fq 'Run completed' rank_0.log
            test "${dumps[*]}" = output_00001
            test -s output_00001/COMPLETE
            if [[ $mode == injection ]]; then
                target=$base/runs/zoom_q_aout_1804858
            else
                target=$parent
            fi
            cmp output_00001/info_00001.txt "$target/fresh/output_00001/info_00001.txt" ||                 diff <(grep -E '^(aexp |nstep_coarse)' output_00001/info_00001.txt) <(grep -E '^(aexp |nstep_coarse)' "$target/fresh/output_00001/info_00001.txt")
        fi
        if [[ ${2:-original} == --regrid ]]; then
            sha256sum gas_regrid_00000_{before,after}_rank0000{1,2}.tsv >remap.sha256
        fi
        sha256sum rank_*.log gravity_kicks_*rank*.tsv effective.nml exit_code >records.sha256
    )
done
sha256sum */run/records.sha256 job.sbatch revision.txt policy.txt >artifacts.sha256
echo DENSE_AND_SMOOTH_REPLAY_VERIFIED >COMPLETE
