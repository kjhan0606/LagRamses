#!/bin/bash
#SBATCH --job-name=rar-cloud-id
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_cloud_identity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_cloud_identity_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
build=$base/builds/astra_sequential_seed_build_$2
prior=$base/runs/astra_sequential_seed_run_1781748
old=$base/builds/astra_sequential_seed_build_1782656
root=$base/runs/astra_cloud_identity_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_cloud_identity.sbatch")
mkdir "$root";cd "$root"
trap 'echo "Failed at line $LINENO" >&2' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$SLURM_NTASKS" = 4
for f in inputs.sha256 artifacts.sha256 full.sha256;do
    cmp "$prior/$f" <(git -C "$repo" show "$rev:provenance/results/astra_sequential_seed_1781748/$f")
done
(cd "$prior";grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
for b in "$build" "$old";do
    (cd "$b";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;grep -Fxq QUMOND_CHEB8=1 build_options.txt
    sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
for src in poisson_commons qumond_composite_{runtime,sinks,particles} backup_hdf5 restore_hdf5;do
    cmp "$build/source/patch/lagRamses/$src.f90" <(git -C "$repo" show "$rev:patch/lagRamses/$src.f90")
done
ln -s "$prior"/{ssp,ic3,ic4,ic5} .
cp "$build/source/bin/ramses_final3d" .
git -C "$repo" show "$rev:provenance/tools/astra_cloud_legacy.py" > astra_cloud_legacy.py
modes='live resume particle sink rank denied nonempty empty missing accepted'
replay=${3:-fresh}
if [[ $replay == 1782874 ]];then
    archive=$base/runs/astra_cloud_identity_1782874
    (cd "$archive";echo '76a4e6679d143fc2f042f3d1d66dfb7a98c95e78adc29d300aca8c269614f3aa  inputs.sha256' |sha256sum --strict --status -c -
     sha256sum --strict --status -c inputs.sha256
     cmp empty/job.sbatch job.sbatch
     cmp empty/ramses_final3d "$old/source/bin/ramses_final3d"
     echo 'a62918c669ab14d5bfa33c532dad75f0c9c0b4eb2ce88cec73fc1d94d43bf048  empty/rank_0.log'|sha256sum --strict --status -c -
     echo '84818fef4f96c35665f69dfaa63173ba8944cf691e1f5dae144d664c9d55040d  live/rank_0.log'|sha256sum --strict --status -c -
     for d in live/output_00001 empty/output_0000{1,2};do grep -Fxq "${d##*_}" "$d/COMPLETE";done)
    modes='empty missing accepted resume particle sink rank denied nonempty'
    for d in live;do
        mkdir -p "$d/output_00001"
        ln -s "$archive/$d"/{rank_*.log,effective.nml} "$d/"
        ln -s "$archive/$d"/output_00001/{COMPLETE,data_00001.h5} "$d/output_00001/"
    done

    # Actual restart requires the whole output directory under the original path.
    for d in live;do
        for f in "$archive/$d"/output_00001/*;do
            if [[ ! -e "$d/output_00001/${f##*/}" ]];then ln -s "$f" "$d/output_00001/";fi
        done
    done
else
    test "$replay" = fresh
fi
for mode in $modes;do
    mkdir "$mode"
    template=resume;interval=1000000000;restart=1;steps=5
    case "$mode" in
        live) template=continuous;interval=4;restart=0;;
        empty) template=continuous;interval=1;restart=0;steps=1;;
        missing|accepted) steps=2;;
    esac
    sed "s/^ nstepmax=8$/ nstepmax=$steps/;s/^ foutput=[48]$/ foutput=$interval/" "$prior/$template/effective.nml" > "$mode/effective.nml"
    case "$mode" in
        empty|missing|accepted)
            sed -i 's/^ n_star=0.01$/ n_star=1.d9/' "$mode/effective.nml"
            grep -Fxq ' n_star=1.d9' "$mode/effective.nml" ;;
    esac
    capacity=8
    for k in nstepmax=$steps nrestart=$restart noutput=1 aout=1.1 tout=1.0d100 foutput=$interval fbackup=1000000000 \
        nsubcycle=10*1 levelmin=3 levelmax=10 use_mond=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
        rar_composite_birth=.true. rar_birth_level=5 rar_birth_cut=0.5 cooling=.true. metal=.true. eps_star=0.3 \
        sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. nsinkmax=$capacity bondi=.true. Mseed=1.d5 r_gal=800. \
        rt=.false. dust_mass_enabled=.false. pressure_fix=.false. hydro=.true.; do
        grep -Fxq " $k" "$mode/effective.nml"
    done
done
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 8589934592
if [[ $replay == 1782874 ]];then
    echo "Reuse live 1782874. L3-5 cap 10, noutput=1 aout=1.1 tout=1e100 fbackup=1e9. One old empty step 1 snapshot ~52 MiB with n_star=1.d9 and foutput=1, nstepmax=1. Resumes foutput=1e9. 2 GiB budget incl logs, free $free." > policy.txt
else
    echo "L3-5 IC cap 10, four ranks, one thread, noutput=1 aout=1.1 tout=1e100 fbackup=1e9. One live step 4 dump and one old-format empty step 1 dump ~52 MiB each. No resume dumps. 2 GiB budget incl logs, free $free." > policy.txt
fi
sha256sum job.sbatch revision.txt policy.txt *.py */effective.nml ic*/* ssp/* ramses_final3d "$build/artifacts.sha256" "$old/artifacts.sha256" > inputs.sha256
py=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
export RAR_QUMOND_SEQUENTIAL_SEED=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.25 RAR_NATIVE_SINK_CLOUD_WIDTH=0.125
for mode in $modes;do
    (
    cd "$mode"
    dumps=0;reason='';src=../live;exe=../ramses_final3d
    case "$mode" in
        empty|accepted|missing) unset RAR_QUMOND_SEQUENTIAL_SEED;src=../empty ;;
        denied|nonempty) src="$prior/continuous" ;;
    esac
    case "$mode" in
        live) dumps=1 ;;
        empty)
            dumps=1
            cp "$old/source/bin/ramses_final3d" .
            cp ../job.sbatch .
            echo "$RAR_NATIVE_PARTICLE_CLOUD_WIDTH $RAR_NATIVE_SINK_CLOUD_WIDTH" > cloud.widths
            exe=./ramses_final3d ;;
        *)
            ln -s "$src/output_00001" .
            export RAR_HDF5_PRESERVE_HILBERT=1 ;;
    esac
    case "$mode" in
        particle) export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.125;reason='checkpoint width mismatch' ;;
        sink) export RAR_NATIVE_SINK_CLOUD_WIDTH=0.25;reason='checkpoint width mismatch' ;;
        rank) export CLOUD_RANK_NEGATIVE=1;reason='inconsistent rank settings' ;;
        denied) reason='legacy checkpoint lacks cloud metadata' ;;
        nonempty) export RAR_QUMOND_LEGACY_EMPTY_CLOUD=1;reason='legacy nonempty roster' ;;
        missing) export RAR_QUMOND_LEGACY_EMPTY_CLOUD=1;reason='missing legacy receipt' ;;
        accepted)
            export RAR_QUMOND_LEGACY_EMPTY_CLOUD=1
            verify_parent(){ env -u LD_LIBRARY_PATH "$py" -IsB ../astra_cloud_legacy.py ../empty 1 "$1"; }
            trusted=$(cat ../trusted.txt)
            if verify_parent bad > bad_hash.log 2>&1;then exit 1;fi
            grep -q 'ValueError: untrusted manifest' bad_hash.log
            if RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.125 verify_parent "$trusted" > bad_width.log 2>&1;then exit 1;fi
            grep -q 'ValueError: PARTICLE' bad_width.log
            verify_parent "$trusted"
            verify_parent "$trusted"
            ;;
    esac
    rc=0
    srun --mpi=pmi2 --ntasks=4 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log         bash -c 'if [[ ${CLOUD_RANK_NEGATIVE:-0} = 1 && $SLURM_PROCID = 1 ]];then export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.125;fi;exec "$1" effective.nml' _ "$exe" </dev/null > launcher.log 2>&1 || rc=$?
    echo "$mode $rc $reason" >> ../cases.txt
    test "$(find . -maxdepth 1 -type d -name 'backup_*'|wc -l)" = 0
    test "$(find . -maxdepth 1 -type d -name 'output_*'|wc -l)" = "$dumps"
    if [[ -n "$reason" ]];then
        test "$rc" -ne 0
        grep -Fq "$reason" rank_*.log
        if grep -Eq 'Run completed|RAR_NATIVE_(PARTICLE|SINK)_MODEL_V1' rank_*.log;then exit 1;fi
    else
        test "$rc" = 0
        grep -Fq 'Run completed' rank_0.log
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|Too many iterations in solve_cooling' rank_*.log;then exit 1;fi
        if [[ $mode != empty ]];then grep -q RAR_QUMOND_CLOUD_V1 rank_0.log;fi
        if [[ $mode == accepted ]];then grep -q RAR_QUMOND_LEGACY_EMPTY_V1 rank_0.log;fi
        if (( dumps>0 ));then grep -Fxq 00001 output_00001/COMPLETE;fi
        if [[ $mode == empty ]];then
            env -u LD_LIBRARY_PATH "$py" -IsB - <<'PYEMPTY'
import h5py
with h5py.File('output_00001/data_00001.h5') as f:
    for group,keys in [('sinks',('nsink','nindsink')), ('particles',('npart_total','nstar_tot'))]:
        for k in keys:
            print(k,f[group].attrs[k].item())
            assert f[group].attrs[k].item()==0
PYEMPTY
            sha256sum effective.nml job.sbatch cloud.widths ramses_final3d rank_*.log output_00001/{COMPLETE,data_00001.h5} ../inputs.sha256 ../ic*/* ../ssp/* > cloud_parent.sha256
            sha256sum cloud_parent.sha256 |cut -d' ' -f1 > ../trusted.txt
        fi
    fi
    )
done
env -u LD_LIBRARY_PATH "$py" -IsB - <<'PY'
from pathlib import Path
import h5py
for writer,reader,step in [('live','resume',4),('empty','accepted',1)]:
    def end(d):
        data=Path(d,'rank_0.log').read_text().split('RAR_QUMOND_EVOLVE_END_V1')[1:]
        return [list(map(float,line.split()[:5])) for line in data]
    assert len(end(reader))==1 and end(reader)[0][0]==step
    if len(end(writer))>step:
        x,y=end(writer)[step],end(reader)[0]
        assert x[:4]==y[:4] and abs(x[4]-y[4])<1e-13
        print('gas mass difference',y[4]-x[4])
    print(reader,end(reader))
with h5py.File('live/output_00001/data_00001.h5') as f:
    a=f['header'].attrs
    for key,value in dict(qumond_cloud_schema=1,qumond_cloud_kernel=1,qumond_cloud_units=1,
                          qumond_particle_cloud_width=.25,qumond_sink_cloud_width=.125,
                          qumond_cloud_boxlen=1.,qumond_source_mode=127,nstep_coarse=4).items():
        assert a[key].item()==value,key
    assert f['sinks'].attrs['nsink'].item()==2 and f['particles'].attrs['nstar_tot'].item()>0
    print('nstar', f['particles'].attrs['nstar_tot'], 'nsink',f['sinks'].attrs['nsink'])
PY
sha256sum {live,empty}/output_00001/data*.h5 */rank_*.log > full.sha256
sha256sum --strict --status -c inputs.sha256
du -sb {live,empty}/output_00001 . > size.txt
sha256sum --strict --status -c full.sha256
(cd empty;sha256sum --strict --status -c cloud_parent.sha256)
test "$(du -sb .|cut -f1)" -lt 2147483648
sha256sum inputs.sha256 full.sha256 revision.txt policy.txt job.sbatch */effective.nml cases.txt size.txt trusted.txt empty/cloud_parent.sha256 accepted/*.txt accepted/bad*.log > artifacts.sha256
echo CLOUD_IDENTITY_VERIFIED > COMPLETE
