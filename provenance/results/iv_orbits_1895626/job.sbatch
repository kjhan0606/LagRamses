#!/bin/bash
#SBATCH --job-name=rar-iv-orbits
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_orbits_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_orbits_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_orbits.sbatch)
src=$base/runs/iv_live_1894544
build=$base/builds/bimond_rational_1767032
grep -Fxq BUILD_COMPLETE "$build/COMPLETE"
grep -Fxq 'commit c535cd66fa31e6af35429b3d95b76e374c7e6087' "$build/revision.txt"
(cd "$build"; sha256sum --strict --status -c payload.sha256)
grep -Fxq IV_LIVE_first_VERIFIED "$src/COMPLETE"
cmp "$src/inputs.sha256" <(show results/iv_live_1894544/inputs.sha256)
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/analysis/iv_orbits_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$build"/{revision.txt,payload.sha256,ramses_final3d} "$src"/{artifacts.sha256,inputs.sha256} >parents.sha256
cp "$build/revision.txt" build.txt
for tool in iv_orbits iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
done
cp "$src"/{seed.json,halo_density_code.dat,star_profile_code.dat} .
ln -s "$src/ic" ic
free=$(df -B1 --output=avail .|tail -1)
localfree=$(df -B1 --output=avail /tmp|tail -1)
test "$free" -gt 1073741824
test "$localfree" -gt 5368709120
tmp=$(mktemp -d "/tmp/iv_orbits_${SLURM_JOB_ID}_XXXXXXXX")
cleanup(){
    [[ "$tmp" == /tmp/iv_orbits_${SLURM_JOB_ID}_???????? ]] && rm -r -- "$tmp"
}
trap cleanup EXIT
for m in plus minus halo; do
    mkdir "$m" "$tmp/$m" "$tmp/$m/ic"
    mond=.true.
    case $m in
        plus) field=2.545584412271571d-11,2.545584412271571d-11,0.d0 ;;
        minus) field=-2.545584412271571d-11,-2.545584412271571d-11,0.d0 ;;
        halo) field=0.d0,0.d0,0.d0; mond=.false. ;;
    esac
    show results/iv_live_1894544/weak/effective.nml |sed -e 's/^ pic=.false.$/ pic=.true./' \
        -e 's/^ nparttot=1$/ nparttot=1600000/' -e 's/^ gravity_type=-5$/ gravity_type=0/' \
        -e '/^ gravity_params=/d' -e "s/^ use_mond=.true.$/ use_mond=$mond/" \
        -e "s/^ g_ext_mond=.*/ g_ext_mond=$field/" >"$m/effective.nml"
    cp "$m/effective.nml" "$tmp/$m/"
    for line in cosmo=.false. hydro=.true. pic=.true. poisson=.true. static=.false. sink=.false. rt=.false. \
        "use_mond=$mond" gravity_type=0 "g_ext_mond=$field" mond_type=1 mond_mu_type=1 nrestart=0 \
        use_fftw=.true. use_bimond=.false. use_fdm=.false. levelmin=7 levelmax=7 ngridtot=445644 \
        nparttot=1600000 nstepmax=1 noutput=1 aout=1.1 tout=1.0d100 foutput=1 fbackup=1000000000 \
        cooling=.false. haardt_madau=.false. metal=.false. t_star=0. eps_star=0. dust_mass_enabled=.false. \
        "riemann='llf'" slope_type=0 pressure_fix=.false. smallr=1.e-9 courant_factor=0.25 \
        abort_on_mg_nonconvergence=.true. gamma=1.6666666666666667 jeans_ncells=0.; do
        grep -Fxq " $line" "$tmp/$m/effective.nml"
    done
    echo "effective=$tmp/$m/effective.nml archived=$out/$m/effective.nml" >>policy.txt
done
cat >>policy.txt <<EOF
DDO 154 short hydro and particle evolution test. Periodic 20 kpc, uniform 128^3.
One step each at a=1, noutput=1 dummy aout=1.1 tout=1e100, foutput=1 fbackup=1000000000.
Three temporary snapshots on /tmp, estimate 0.6 GiB each and 1.8 GiB total. No backups.
Free bytes /tmp $localfree GPFS $free. No persistent snapshot.
Adiabatic gas, collisionless disc plus optional truncated halo. No fixed mass sources.
No cooling, heating, stars born, feedback, sinks, chemistry, dust, radiation or refinement.
No neighbours. QUMOND 0.003 a0 in plane at 45 and 225 degrees. Newtonian free fall.
EOF
cat policy.txt
sha256sum job.sbatch *.py *.txt *.dat seed.json ic/ic_* */effective.nml >inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
for key in ${!RAR_@}; do unset "$key"; done
export IV_DISC_MESH=128
runner(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$out/iv_orbits.py" "$@"; }
cd "$tmp"
ln -s "$out"/{ic,seed.json,halo_density_code.dat,star_profile_code.dat} .
runner prepare
cp population.json "$out/"
sha256sum disc.part halo.part >"$out/samples.sha256"
for m in plus minus halo; do
    cd "$tmp/$m"
    ln -s "$src"/ic/ic_{d,u,v,w,p} ic/
    if [[ $m == halo ]]; then cat ../disc.part ../halo.part >ic/ic_part
    else ln -s "$tmp/disc.part" ic/ic_part; fi
    cmp effective.nml "$out/$m/effective.nml"
    srun --mpi=pmi2 --cpu-bind=cores "$build/ramses_final3d" effective.nml >"$out/$m/run.log" 2>&1
    ln -s "$out/$m/run.log" .
    shopt -s nullglob
    dumps=(output_[0-9]*)
    backups=(backup_[0-9]*)
    test "${#dumps[@]}" = 1 && test "${#backups[@]}" = 0 || exit 6
    test -f output_00001/COMPLETE
    test "$(stat -c %s output_00001/data_00001.h5)" -lt 858993459
    sha256sum ic/ic_part output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >"$out/$m/snapshot.sha256"
    runner "$m" first
    cp rings.csv report.json "$out/$m/"
done
cd "$out"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch build.txt revision.txt policy.txt population.json inputs.sha256 parents.sha256 samples.sha256 \
    */{effective.nml,run.log,report.json,rings.csv,snapshot.sha256} >artifacts.sha256
echo IV_ORBITS_VERIFIED_first >COMPLETE
