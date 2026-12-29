#!/bin/bash
#SBATCH --job-name=rar-iv-ramp-first
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_ramp_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_ramp_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
stage=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_ramp.sbatch)
src=$base/runs/iv_equilibrium_1894890
build=$base/builds/iv_ramp_1895200
grep -Fxq IV_EQUILIBRIUM_FIRST_VERIFIED "$src/COMPLETE"
cmp "$src/artifacts.sha256" <(show results/iv_equilibrium_1894890/artifacts.sha256)
(cd "$src"; test ! -e FAILED; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq IV_RAMP_BUILD_VERIFIED "$build/COMPLETE"
grep -Fxq '2136c12ba313c6e944ec3070df0ebc5f7bdd5994c255c072f5548a4dad4eb9a5  ramses_final3d' "$build/payload.sha256"
cmp "$build/iv_account.f90" <(show tools/iv_account.f90)
cmp "$build/iv_ramp.f90" <(show tools/iv_ramp.f90)
(cd "$build"; test ! -e FAILED; sha256sum --strict --status -c payload.sha256)
case $stage in
    first) tag=cycle; steps=400; reference=iv_equilibrium_1894890; schedule='tout=1.0d100 foutput=1 nstepmax=1' ;;
    20myr)
        tag=$3; steps=$4; trial=$base/runs/iv_ramp_${5:?}
        [[ $tag =~ ^(weak|fast|slow|cycle)$ && $steps =~ ^(200|400)$ ]]
        grep -Fxq IV_RAMP_VERIFIED_first "$trial/COMPLETE"
        cmp "$trial/build.sha256" "$build/payload.sha256"
        cmp "$trial/job.sbatch" "$0"
        (cd "$trial"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        reference=iv_live_1894557
        schedule='tout=1.63056015142840627e-01 foutput=1000000000 nstepmax=2000' ;;
    *) exit 2 ;;
esac
out=$base/runs/iv_ramp_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$tag $steps" >history.in
cp "$build/payload.sha256" build.sha256
cp "$src/artifacts.sha256" parent.sha256
cp "$src"/{star_profile_code.dat,hi_profile_code.dat} .
ln -s "$src/weak"/{ic,seed.json} .
show "results/$reference/weak/effective.nml" >effective.nml
for tool in iv_ramp iv_account iv_budget iv_layer iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
    if [[ $stage == 20myr ]]; then cmp "$tool.py" "$trial/$tool.py"; fi
done
if [[ $stage == first ]]; then
    cmp effective.nml "$src/weak/effective.nml"
else
    cmp effective.nml <(sed -e 's/^ nstepmax=1$/ nstepmax=2000/' -e 's/^ tout=1.0d100$/ tout=1.63056015142840627e-01/' -e 's/^ foutput=1$/ foutput=1000000000/' "$src/weak/effective.nml")
fi
for line in $schedule noutput=1 aout=1.1 fbackup=1000000000 levelmin=7 levelmax=7 use_mond=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. nrestart=0; do
    grep -Fxq " $line" effective.nml
done
free=$(df -B1 --output=avail .|tail -1)
localfree=$(df -B1 --output=avail /tmp|tail -1)
test "$free" -gt 1073741824
test "$localfree" -gt 2147483648
cat >policy.txt <<EOF
Effective input $out/effective.nml and $out/history.in.
DDO 154 $stage. Single periodic 128^3 mesh in 20 kpc. Weak initial state from 1894890.
Uniform +z Newtonian field. Branch $tag, $steps intervals per 20 Myr. No imposed tidal gradient.
Adiabatic LLF gas, fixed stars, no halo, cooling, feedback, UV, metals, dust, RT or star formation.
Noncosmological a=1 noutput=1 dummy aout=1.1 $schedule fbackup=1000000000.
One transient HDF5 in /tmp, 0.45 GiB total. No backup. GPFS free $free bytes, /tmp free $localfree bytes.
EOF
cat policy.txt
sha256sum *.py *.txt *.dat job.sbatch parent.sha256 build.sha256 effective.nml history.in ic/ic_* seed.json "$build/ramses_final3d" >inputs.sha256
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export IV_DISC_MESH=128 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
tmp=$(mktemp -d "/tmp/iv_ramp_${SLURM_JOB_ID}_XXXXXXXX")
cd "$tmp"
ln -s "$out"/{ic,seed.json,effective.nml,history.in,star_profile_code.dat,hi_profile_code.dat} .
cmp effective.nml <(show "results/$reference/weak/effective.nml")
srun --mpi=pmi2 --cpu-bind=cores "$build/ramses_final3d" effective.nml >"$out/run.log" 2>&1
ln -s "$out/run.log" .
shopt -s nullglob
dumps=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#dumps[@]}" = 1 && test "${#backups[@]}" = 0 || exit 6
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -lt 805306368
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$out/iv_ramp.py" "$stage" "$src/weak/initial.csv"
sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >"$out/snapshot.sha256"
cp initial.csv final.csv report.json calls.csv layer.json work.csv work.json rings.csv "$out/"
cd "$out"
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch build.sha256 revision.txt policy.txt inputs.sha256 parent.sha256 history.in effective.nml report.json initial.csv final.csv snapshot.sha256 run.log calls.csv layer.json work.csv work.json rings.csv >artifacts.sha256
[[ $tmp = /tmp/iv_ramp_${SLURM_JOB_ID}_???????? ]]
rm -r -- "$tmp"
echo "IV_RAMP_VERIFIED_$stage" >COMPLETE
