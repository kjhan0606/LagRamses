#!/bin/bash
#SBATCH --job-name=rar-g451-live-epoch
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_epoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_epoch_%j.err
# Small controls. Stage the exact decks before submission. A completed run
# means the snapshots are ready for comparison, not that the states agree.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
suite=${3:-all}
case $suite in
    all) cases="l q b"; arms="through cut resume"; dumps_expected=12 ;;
    l_pair) cases=l; arms="cut resume"; dumps_expected=2 ;;
    *) exit 2 ;;
esac
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_live_epoch.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
lp=$base/runs/peak_l_p3r_AddKbgNh
qp=$base/runs/peak_qmpi_1791735
bp=$base/runs/g451_qbh_start_iAMkSz6a
lb=$base/builds/g451_live_reader_l_1897471
qb=$base/builds/g451_qdirect_reader_1897171
grep -Fxq G451_LIVE_BUILT_l "$lb/COMPLETE"
grep -Fxq G451_QDIRECT_BUILT "$qb/COMPLETE"
grep -Fxq G451_QBH_BASELINE "$bp/COMPLETE"
grep -Fxq LAGRAMSES_POISSON_PHI_VALID_V1 "$lp/continuous/output_00001/POISSON_PHI_VALID"
for d in "$lp" "$qp";do grep -Fxq 00001 "$d/continuous/output_00001/COMPLETE";done
for d in "$lb" "$qb";do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
done
(cd "$bp";sha256sum --strict --status -c inputs.sha256)
for build in 1791971 1793072;do
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_$build/source/patch/lagRamses/amr_step.jaehyun.f90"
done
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296

config(){
    first=1
    n=4
    model=q
    case $testcase in
        l) src=$lp; model=l; n=16; mid=0.026; last=0.027; cap=12 ;;
        q) src=$qp; mid=0.020311; last=0.020317; cap=216 ;;
        b) src=$bp; first=0; mid=0.02012; last=0.02024; cap=20 ;;
        *) exit 2 ;;
    esac
    stop=$((first+1))
    end=$((first+2))
    start=$first
    deck=$src/resume/effective.nml
    if [[ $testcase == b ]];then deck=$src/continuous/effective.nml;fi
    outputs=1
    times=1.0d100
    case $arm in
        through) outputs=2; a=$mid,$last; times=1.0d100,1.0d100 ;;
        cut) a=$mid; end=$stop ;;
        resume) a=$last; start=$stop
                if [[ $testcase == b ]];then deck=$src/reference/effective.nml;fi ;;
        *) exit 2 ;;
    esac
}
make_deck(){
    sed -e '/^ match_aout=/d' -e "s/^ nstepmax=.*/ nstepmax=$cap/" \
        -e "s/^ nrestart=.*/ nrestart=$start/" \
        -e "s/^ noutput=.*/ noutput=$outputs\n match_aout=.true./" \
        -e "s/^ aout=.*/ aout=$a/" -e "s/^ tout=.*/ tout=$times/" \
        -e 's/^ foutput=.*/ foutput=1000000000/' "$deck"
}
if [[ $2 == stage ]];then
    root=$(mktemp -d "$base/runs/g451_live_epoch_XXXXXXXX")
    cd "$root"
    echo "$rev" >revision.txt
    show g451_live_epoch.sbatch >job.sbatch
    show zoom_hydro_runtime.sh >runtime.sh
    cat >parents.sha256 <<EOF
96f60dc908550f0553208198c626593bcdf40530f198172392d57c1611f16219  $lb/artifacts.sha256
96ec3089fe8640418a4833e77914f3137cdb9fa36be64aa2f3d9d6e2260d0892  $lb/source/bin/ramses_final3d
e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $qb/artifacts.sha256
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  $qb/source/bin/ramses_final3d
0525ae3d08493f4c1522d73470a5013429b5145909007f731d0763fa65e1c630  $lp/continuous/output_00001/data_00001.h5
437b6a0481924db41b157cf7f87a60b2c6db4383ea86b2917b0744b9da88ba4d  $qp/continuous/output_00001/data_00001.h5
2a1d37294dfb5d0812625d80008de713f6ccd3ca53253f91db7e5373a5438fa6  $lp/resume/effective.nml
4758b1f8db2d80b49c4aeb3215b977f04331277fd8fb2978a865eb2de7943fb0  $qp/resume/effective.nml
b466999eed5a2476e787a7ca9fdd7b14de6d65bf8cde9e2761a0ea5628dae38b  $bp/continuous/effective.nml
aef0e1b893e462ff370c49b3212a774ea5fc3726162984b4e9dc85f4bbc92450  $bp/reference/effective.nml
9e42075cb6aad9fbc92a899befe1aaa242c29c28a1a4f8eb41c1b3f08ce9d288  $bp/artifacts.sha256
ffed9be4578a10242f39dc696b91a6dc2db1d9ca9a9421a1979af89c90bc85fc  $bp/inputs.sha256
38d1344066a0603f1925f2b35fd765588838de701f782f09626c875fe9ab4369  $bp/cooling.sh
EOF
    sha256sum --strict --status -c parents.sha256
    echo '141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  runtime.sh' |sha256sum --strict --status -c -
    cp "$lb/source/bin/ramses_final3d" l.bin
    cp "$qb/source/bin/ramses_final3d" q.bin
    cp "$bp/cooling.sh" .
    echo "$suite" >suite.txt
    for testcase in $cases;do
        arm=through
        config
        mkdir "$testcase"
        ln -s "$src"/{ssp,ic[345]} "$testcase/"
        for arm in $arms;do
            config
            dir=$testcase/$arm
            mkdir "$dir"
            if [[ $arm == resume ]];then
                ln -s "../cut/output_0000$stop" "$dir/"
            elif [[ $start == 1 ]];then
                ln -s "$src/continuous/output_00001" "$dir/"
            fi
            make_deck >"$dir/effective.nml"
            for key in cosmo=.true. pic=.true. hydro=.true. poisson=.true. sink=.true. smbh=.true. \
                agn=.true. sink_AGN=.true. metal=.true. cooling=.true. haardt_madau=.true. \
                use_fftw=.true. abort_on_mg_nonconvergence=.true. rt=.false. dust_mass_enabled=.false. \
                levelmin=3 levelmax=10 nsubcycle=10*1 nstepmax=$cap nrestart=$start noutput=$outputs \
                match_aout=.true. aout=$a tout=$times foutput=1000000000 fbackup=1000000000;do
                grep -Fxq " $key" "$dir/effective.nml"
            done
            echo "$root/$dir/effective.nml ranks=$n nrestart=$start nstepmax=$cap noutput=$outputs aout=$a tout=$times" >>policy.txt
        done
    done
    echo "Short live restart controls. match_aout=.true. foutput=fbackup=1000000000. $dumps_expected new dumps at ~52 MiB each, ~$((52*dumps_expected)) MiB total. No backups. Free bytes=$free." >>policy.txt
    sha256sum job.sbatch revision.txt suite.txt policy.txt *.sh *.bin parents.sha256 */ssp/* */ic*/* \
        */*/effective.nml >inputs.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$2
[[ $root == "$base"/runs/g451_live_epoch_???????? ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
test "$SLURM_NTASKS" = 16
test "$SLURM_MEM_PER_CPU" = 2048
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
grep -Fxq "$suite" suite.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
cmp "$lb/source/bin/ramses_final3d" l.bin
cmp "$qb/source/bin/ramses_final3d" q.bin
cat policy.txt
for testcase in $cases;do
  for arm in $arms;do
   (
    config
    out=$root/$testcase
    source "$root/runtime.sh"
    export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
    cd "$out/$arm"
    cmp <(make_deck) effective.nml
    markers=('Run completed')
    if [[ $model == l ]];then
        # As in production, count live lists including reception grids.
        # The old all-level traversal sees stale child heads after a merge.
        unset RAR_BASE_TREE_AUDIT
        test "$RAR_MERGED_AGN_INVENTORY" = 1
        markers+=(RAR_MERGED_AGN_INVENTORY_V1)
        export RAR_SINK_POSITION_LEDGER=1
        markers+=('FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' RAR_LCDM_RESTORED_DM_V1)
    else
        unset RAR_QUMOND_SECANT_GUESS
        export RAR_QUMOND_EVOLVE_DT=0.0025 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
        export RAR_SINK_SITE_LEDGER=1
        if [[ $testcase == b ]];then export RAR_QUMOND_EVOLVE_DT=0.05;fi
        markers+=(RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1)
    fi
    if ((start));then
        if [[ $arm == resume ]];then
            test "output_0000$start" -ef "$out/cut/output_0000$start"
        else
            test "output_0000$start" -ef "$src/continuous/output_0000$start"
        fi
        grep -Fxq "0000$start" "output_0000$start/COMPLETE"
        markers+=(STELLAR_SOURCE_RESTART_IDENTITY_PASS)
        if [[ $testcase == l && $arm != resume ]];then
            export RAR_HDF5_PRESERVE_HILBERT=0 RAR_HDF5_REPARTITION_STELLAR=1
            markers+=(RAR_LCDM_REPARTITION_V1 RAR_LIVE_REPARTITION_V1 'Particle redistribution done.')
        else
            export RAR_HDF5_PRESERVE_HILBERT=1
            markers+=('saved Hilbert ownership')
        fi
    fi
    env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
    test ! -e rank_0.log
    test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
    echo "Running $testcase $arm"
    srun --ntasks="$n" --cpus-per-task=1 --mpi=pmi2 --cpu-bind=cores --distribution=block:block \
        --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log \
        "$root/$model.bin" effective.nml </dev/null >launcher.log 2>&1
    bash "$root/cooling.sh" . "$n"
    for marker in "${markers[@]}";do grep -Fq "$marker" rank_0.log || { echo "missing $marker" >&2; exit 1; };done
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
    shopt -s nullglob
    dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
    test "${#dumps[@]}" = "$((outputs+(start>0)))"
    test "${#backups[@]}" = 0
    test "${#logs[@]}" = "$n"
    for ((i=start+1;i<=end;i++));do
        test ! -L "output_0000$i"
        grep -Fxq "0000$i" "output_0000$i/COMPLETE"
        test -s "output_0000$i/data_0000$i.h5"
    done
   )
  done
done
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum */*/*.log >logs.sha256
find $cases -type f -path '*/output_*/*' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum >raw.sha256
test "$(grep -c '/data_.*\.h5$' raw.sha256)" = "$dumps_expected"
find $cases -type f -name 'sink_tree_audit_rank*.txt' -print0 | LC_ALL=C sort -z | xargs -0 -r sha256sum >>logs.sha256
sha256sum job.sbatch *.sh revision.txt suite.txt policy.txt claimed/jobid */*/effective.nml */*/runtime.txt \
    inputs.sha256 parents.sha256 logs.sha256 raw.sha256 >artifacts.sha256
echo G451_LIVE_EPOCH_SNAPSHOTS_ONLY >COMPLETE
