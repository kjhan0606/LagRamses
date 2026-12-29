#!/bin/bash
#SBATCH --job-name=rar-iv-eq20
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:50:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_eq20_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_eq20_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_eq20.sbatch)
ref=results/iv_live_1894557
src=$base/runs/iv_equilibrium_1894890
build=$base/builds/bimond_rational_1767032
grep -Fxq IV_EQUILIBRIUM_FIRST_VERIFIED "$src/COMPLETE"
test ! -e "$src/FAILED"
cmp "$src/artifacts.sha256" <(show results/iv_equilibrium_1894890/artifacts.sha256)
cmp "$build/revision.txt" "$src/build.txt"
(cd "$build"; sha256sum --strict --status -c payload.sha256)
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/runs/iv_eq20_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$src"/{star_profile_code.dat,hi_profile_code.dat,build.txt} .
cp "$src/artifacts.sha256" parent.sha256
for tool in iv_layer iv_switch iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
    if [[ -f "$src/$tool.py" ]]; then cmp "$tool.py" "$src/$tool.py"; fi
done
free=$(df -B1 --output=avail .|tail -1)
localfree=$(df -B1 --output=avail /tmp|tail -1)
test "$free" -gt 1073741824
test "$localfree" -gt 2147483648
for m in weak strong jump; do
    mkdir "$m"
    field=$m
    if [[ $m == jump ]]; then field=strong; fi
    show "$ref/$field/effective.nml" >"$m/effective.nml"
    cmp "$m/effective.nml" <(sed -e 's/^ nstepmax=1$/ nstepmax=2000/' \
        -e 's/^ tout=1.0d100$/ tout=1.63056015142840627e-01/' \
        -e 's/^ foutput=1$/ foutput=1000000000/' "$src/$m/effective.nml")
    for line in noutput=1 aout=1.1 tout=1.63056015142840627e-01 foutput=1000000000 fbackup=1000000000 \
        nstepmax=2000 nrestart=0 use_fftw=.true. abort_on_mg_nonconvergence=.true. levelmin=7 levelmax=7; do
        grep -Fxq " $line" "$m/effective.nml"
    done
    ln -s "$src/$m"/{ic,seed.json} "$m/"
    echo "effective=$out/$m/effective.nml" >>policy.txt
done
cmp weak/ic/ic_d jump/ic/ic_d
cat >>policy.txt <<EOF
DDO 154 short 20 Myr hydro evolution after job 1894890 on a uniform periodic 128^3 grid, 20 kpc.
Weak and strong fields with their respective gas candidates. Jump uses the weak seed and strong field.
Fixed stars, adiabatic LLF gas. No halo, AMR refinement, UV, cooling, star formation, feedback, metals, dust or RT.
Noncosmological a=1. noutput=1 dummy aout=1.1 tout=0.163056015142840627 (20 Myr).
foutput=1000000000 fbackup=1000000000. Only the endpoint dump. No backups.
One transient 0.45 GiB HDF5 per branch on /tmp, 1.35 GiB cumulative, 0.45 GiB at once.
Keep compact tables and logs on GPFS. Free bytes GPFS $free and /tmp $localfree.
EOF
cat policy.txt
sha256sum *.py *.txt *.dat job.sbatch parent.sha256 */{ic/ic_*,effective.nml,seed.json} "$build/ramses_final3d" >inputs.sha256
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export IV_DISC_MESH=128 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
for m in weak strong jump; do
    field=$m
    if [[ $m == jump ]]; then field=strong; fi
    tmp=$(mktemp -d "/tmp/iv_eq20_${SLURM_JOB_ID}_${m}_XXXXXXXX")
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
    env -u LD_LIBRARY_PATH "$py" -sB "$out/iv_live.py" "$field" 20myr
    env -u LD_LIBRARY_PATH "$py" -sB -c 'import numpy as np,sys; read=lambda x:np.loadtxt(x,delimiter=",",skiprows=1); np.testing.assert_allclose(read("initial.csv"),read(sys.argv[1]),rtol=1.e-10,atol=1.e-18)' "$src/$m/initial.csv"
    env -u LD_LIBRARY_PATH "$py" -sB "$out/iv_layer.py" "$m"
    cp final_layer.json "$out/$m/"
    sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >"$out/$m/snapshot.sha256"
    cp initial.csv final.csv report.json "$out/$m/"
    cd "$out"
    [[ $tmp = /tmp/iv_eq20_${SLURM_JOB_ID}_${m}_???????? ]]
    rm -r -- "$tmp"
done
env -u LD_LIBRARY_PATH "$py" -sB iv_switch.py 20myr
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch build.txt revision.txt policy.txt inputs.sha256 parent.sha256 changes.csv summary.json \
    */{effective.nml,report.json,initial.csv,final.csv,final_layer.json,snapshot.sha256,run.log} >artifacts.sha256
echo IV_EQ20_VERIFIED >COMPLETE
