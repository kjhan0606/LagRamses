#!/bin/bash
#SBATCH --job-name=rar-iv-eq
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_equilibrium_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_equilibrium_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_equilibrium.sbatch)
ref=results/iv_live_1894544
src=$base/runs/iv_live_1894544
build=$base/builds/bimond_rational_1767032
grep -Fxq BUILD_COMPLETE "$build/COMPLETE"
grep -Fxq 'commit c535cd66fa31e6af35429b3d95b76e374c7e6087' "$build/revision.txt"
(cd "$build"; sha256sum --strict --status -c payload.sha256)
grep -Fxq IV_LIVE_first_VERIFIED "$src/COMPLETE"
cmp "$src/inputs.sha256" <(show "$ref/inputs.sha256")
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/runs/iv_equilibrium_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$build/revision.txt" build.txt
cp "$src"/{star_profile_code.dat,hi_profile_code.dat,seed.json} .
ln -s "$src/ic" original
for tool in iv_equilibrium iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
done
free=$(df -B1 --output=avail .|tail -1)
localfree=$(df -B1 --output=avail /tmp|tail -1)
test "$free" -gt 2147483648
test "$localfree" -gt 2147483648
for m in weak strong jump; do
    mkdir "$m"
    field=$m
    if [[ $m == jump ]]; then field=strong; fi
    cp "$src/$field/effective.nml" "$m/"
    cmp "$m/effective.nml" <(show "$ref/$field/effective.nml")
    for line in cosmo=.false. hydro=.true. pic=.false. poisson=.true. static=.false. use_mond=.true. \
        use_fftw=.true. levelmin=7 levelmax=7 nstepmax=1 noutput=1 aout=1.1 tout=1.0d100 foutput=1 \
        fbackup=1000000000 abort_on_mg_nonconvergence=.true. gravity_type=-5 nrestart=0 \
        "riemann='llf'" slope_type=0 cooling=.false. sink=.false. rt=.false. metal=.false. t_star=0.; do
        grep -Fxq " $line" "$m/effective.nml"
    done
    ln -s ../star_profile_code.dat "$m/"
    echo "effective=$out/$m/effective.nml" >>policy.txt
done
cat >>policy.txt <<EOF
DDO 154 short first-step hydro check on uniform periodic 128^3 cells with static stars.
Match archived gas surface density and vertically integrated pressure per column.
No AMR refinement, cooling, UV, star formation, metals, feedback, dust, radiation or halo.
Weak with weak seed, strong with strong seed and strong with weak seed (jump).
All noncosmological a=1, noutput=1 dummy aout=1.1 tout=1d100 foutput=1 fbackup=1000000000.
One transient first-step HDF5 dump per branch, 0.45 GiB each (1.35 GiB cumulative, 0.45 GiB at once).
No backup. Keep two GRAFIC sets (0.08 GiB total). Free bytes GPFS $free and /tmp $localfree.
EOF
cat policy.txt
sha256sum *.py *.txt job.sbatch *.dat seed.json original/ic_* */effective.nml "$build/ramses_final3d" >inputs.sha256
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export IV_DISC_MESH=128 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
for m in weak strong; do
    (cd "$m"; "$py" -sB ../iv_equilibrium.py "$m")
done
ln -s ../weak/ic jump/ic
ln -s ../weak/seed.json jump/seed.json
sha256sum {weak,strong}/{ic/ic_*,seed.json} >>inputs.sha256
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
for m in weak strong jump; do
    field=$m
    if [[ $m == jump ]]; then field=strong; fi
    tmp=$(mktemp -d "/tmp/iv_eq_${SLURM_JOB_ID}_${m}_XXXXXXXX")
    cd "$tmp"
    ln -s "$out/$m"/{ic,seed.json,effective.nml} "$out"/{star_profile_code.dat,hi_profile_code.dat} .
    cmp effective.nml <(show "$ref/$field/effective.nml")
    srun --mpi=pmi2 --cpu-bind=cores "$build/ramses_final3d" effective.nml >"$out/$m/run.log" 2>&1
    ln -s "$out/$m/run.log" .
    shopt -s nullglob
    dumps=(output_[0-9]*)
    backups=(backup_[0-9]*)
    test "${#dumps[@]}" = 1 && test "${#backups[@]}" = 0 || exit 6
    test -f output_00001/COMPLETE
    test "$(stat -c %s output_00001/data_00001.h5)" -lt 805306368
    env -u LD_LIBRARY_PATH "$py" -sB "$out/iv_live.py" "$field" first
    sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >"$out/$m/snapshot.sha256"
    cp initial.csv final.csv report.json "$out/$m/"
    cd "$out"
    [[ $tmp = /tmp/iv_eq_${SLURM_JOB_ID}_${m}_???????? ]]
    rm -r -- "$tmp"
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch build.txt revision.txt policy.txt inputs.sha256 {weak,strong}/{iteration.csv,columns.csv,seed.json} \
    */{effective.nml,report.json,initial.csv,final.csv,snapshot.sha256,run.log} >artifacts.sha256
echo IV_EQUILIBRIUM_FIRST_VERIFIED >COMPLETE
