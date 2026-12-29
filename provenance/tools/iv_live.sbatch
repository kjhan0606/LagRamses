#!/bin/bash
#SBATCH --job-name=rar-iv-live
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH --time=00:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_live_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_live_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
stage=$2
export IV_DISC_MESH=${4:-128}
models=(weak strong halo)
case $IV_DISC_MESH in
 128) level=7; grids=445644; estimate=0.45; cap=805306368; prefix=iv_live ;;
 256) level=8; grids=3565158; estimate=3.4; cap=4294967296; prefix=iv_live256
      (( SLURM_MEM_PER_NODE >= 20480 ))
      if [[ $stage == 20myr ]]; then
          index=${SLURM_ARRAY_TASK_ID:?model array required}
          [[ $index =~ ^[012]$ ]]
          models=("${models[$index]}")
      fi ;;
 *) exit 2 ;;
esac
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_live.sbatch)
coarse=$base/runs/ddo154_live_qumond_1766980
seed=$coarse
halo=$base/runs/ddo154_live_disc_response_1768536_0
build=$base/builds/bimond_rational_1767032
grep -Fxq BUILD_COMPLETE "$build/COMPLETE"
grep -Fxq 'commit c535cd66fa31e6af35429b3d95b76e374c7e6087' "$build/revision.txt"
(cd "$build"; sha256sum --strict --status -c payload.sha256)
grep -Fxq DDO154_LIVE_QUMOND_VERIFIED "$coarse/COMPLETE"
cmp "$coarse/inputs.sha256" <(show results/ddo154_live_qumond_1766980/inputs.sha256)
if [[ $IV_DISC_MESH == 256 ]]; then
    seed=$base/runs/ddo154_live_qumond_1766999
    receipt=$base/analysis/ddo154_live_snapshot_verify_1767091
    grep -Fxq DDO154_POSTVERIFY_COMPLETE "$receipt/COMPLETE"
    cmp "$receipt/inputs.sha256" <(show results/ddo154_live_snapshot_verify_1767091/inputs.sha256)
    grep -F "  $seed/inputs.sha256" "$receipt/inputs.sha256" | sha256sum --strict --status -c -
    (cd "$coarse"; grep -F '  ic/ic_' inputs.sha256 | sha256sum --strict --status -c -)
    for file in star_profile_code.dat hi_profile_code.dat source_contract.json; do
        cmp "$seed/$file" "$coarse/$file"
    done
fi
cmp "$halo/inputs.sha256" <(show results/ddo154_live_pair_1772613/0/inputs.sha256)
(cd "$seed"; grep -E '  (ic/|effective.nml|seed.json|star_profile_code.dat|hi_profile_code.dat)' inputs.sha256 | sha256sum --strict --status -c -)
(cd "$halo"; grep -E '  (halo_density_code.dat|.*/ramses_final3d)$' inputs.sha256 | sha256sum --strict --status -c -)
case $stage in
 first) target=1.0d100; steps=1; freq=1 ;;
 20myr)
    gate=$base/runs/${prefix}_${3:?first step verification ID}
    grep -Fxq IV_LIVE_first_VERIFIED "$gate/COMPLETE"
    (cd "$gate"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$0" "$gate/job.sbatch"
    for tool in iv_live iv_restrict g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
        cmp "$gate/$tool.py" <(show "tools/$tool.py")
    done
    target=1.63056015142840627e-01; steps=2000; freq=1000000000 ;;
 *) exit 2 ;;
esac
out=$base/runs/${prefix}_${SLURM_JOB_ID:?}
if [[ ${#models[@]} == 1 ]]; then out=$base/runs/${prefix}_${SLURM_ARRAY_JOB_ID}_${models[0]}; fi
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$stage ${3:-none}" >stage.txt
cp "$build/revision.txt" build.txt
for tool in iv_live iv_restrict g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
done
cp "$seed"/{seed.json,star_profile_code.dat,hi_profile_code.dat} .
cp "$halo"/halo_density_code.dat .
ln -s "$seed/ic" ic
grep -Fq '  ic/ic_p' "$seed/inputs.sha256"
sha256sum *.py *.txt job.sbatch *.dat seed.json ic/ic_* "$build/ramses_final3d" >inputs.sha256
free=$(df -B1 --output=avail .|tail -1)
localfree=$(df -B1 --output=avail /tmp|tail -1)
test "$free" -gt "$(( 4*cap + 1073741824 ))"
test "$localfree" -gt "$(( cap+1073741824 ))"
for m in "${models[@]}"; do
    mkdir "$m"
    mond=.true.; gravity=-5
    case $m in
        weak) ext=3.6d-11 ;;
        strong) ext=3.6d-10 ;;
        halo) ext=0.d0; mond=.false.; gravity=-7 ;;
    esac
    sed -e "s/^ nstepmax=1$/ nstepmax=$steps/" -e "s/^ tout=1.0d100$/ tout=$target/" \
        -e "s/^ foutput=1$/ foutput=$freq/" -e "s/^ use_mond=.true.$/ use_mond=$mond/" \
        -e "s/^ gravity_type=-5$/ gravity_type=$gravity/" \
        -e "s/^ riemann='hllc'$/ riemann='llf'\n slope_type=0/" \
        -e "/^ a0_mond=1.2d-8$/a\ g_ext_mond=0.d0,0.d0,$ext" "$seed/effective.nml" >"$m/effective.nml"
    for line in cosmo=.false. hydro=.true. pic=.false. poisson=.true. static=.false. sink=.false. rt=.false. \
        "use_mond=$mond" "gravity_type=$gravity" "g_ext_mond=0.d0,0.d0,$ext" mond_type=1 mond_mu_type=1 \
        use_fftw=.true. use_bimond=.false. use_fdm=.false. "levelmin=$level" "levelmax=$level" "ngridtot=$grids" \
        "nstepmax=$steps" noutput=1 aout=1.1 "tout=$target" "foutput=$freq" fbackup=1000000000 \
        cooling=.false. haardt_madau=.false. metal=.false. t_star=0. eps_star=0. dust_mass_enabled=.false. \
        "riemann='llf'" slope_type=0 pressure_fix=.false. smallr=1.e-9 courant_factor=0.25 \
        abort_on_mg_nonconvergence=.true. gamma=1.6666666666666667 jeans_ncells=0.; do
        grep -Fxq " $line" "$m/effective.nml" || { echo "Missing $line"; exit 3; }
    done
    baseline=iv_live_1894544
    if [[ $stage == 20myr ]]; then baseline=iv_live_1894557; fi
    cmp "$m/effective.nml" <(show "results/$baseline/$m/effective.nml" | sed \
        -e "s/^ levelmin=7$/ levelmin=$level/" -e "s/^ levelmax=7$/ levelmax=$level/" \
        -e "s/^ ngridtot=445644$/ ngridtot=$grids/")
    echo "effective=$out/$m/effective.nml" >>policy.txt
done
cat >>policy.txt <<EOF
DDO 154 short disc evolution test $stage with identical GRAFIC gas ICs. Noncosmological, uniform periodic ${IV_DISC_MESH}^3.
Fixed stars, adiabatic gas. No cooling, UV, metals, star formation, feedback, dust, radiation or refinement.
Branches ${models[*]}. Per run noutput=1 dummy aout=1.1, physical a=1, tout=$target, foutput=$freq fbackup=1000000000.
One HDF5 dump per branch at step one (first) or the 20 Myr endpoint (20myr). No backups.
Estimate $estimate GiB per branch for ${#models[@]} branch(es). First-step dumps transient on /tmp, 20 Myr dumps on GPFS for mock observations.
Free bytes on GPFS $free and /tmp $localfree.
EOF
cat policy.txt
sha256sum policy.txt */effective.nml >>inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
for key in ${!RAR_@}; do unset "$key"; done
py=/home/kjhan/miniconda3/bin/python
checks=()
if [[ $IV_DISC_MESH == 256 ]]; then
    sha256sum "$coarse"/ic/ic_* >> inputs.sha256
    env -u LD_LIBRARY_PATH "$py" -sB iv_restrict.py "$coarse/ic"
    if [[ $stage == 20myr ]]; then test -s "$gate/restriction.json"; fi
    checks+=(restriction.json)
fi
for m in "${models[@]}"; do
    cd "$out/$m"
    if [[ $stage = first ]]; then
        tmp=$(mktemp -d "/tmp/iv_live_${SLURM_JOB_ID}_${m}_XXXXXXXX")
        cd "$tmp"
        ln -s "$out/$m/effective.nml" .
    fi
    ln -s "$out"/{ic,seed.json,star_profile_code.dat,hi_profile_code.dat} .
    if [[ $m = halo ]]; then ln -s "$out/halo_density_code.dat" .; fi
    cmp effective.nml "$out/$m/effective.nml" || exit 5
    srun --mpi=pmi2 --cpu-bind=cores "$build/ramses_final3d" effective.nml >"$out/$m/run.log" 2>&1
    if [[ $stage = first ]]; then ln -s "$out/$m/run.log" .; fi
    shopt -s nullglob
    dumps=(output_[0-9]*)
    backups=(backup_[0-9]*)
    test "${#dumps[@]}" = 1 && test "${#backups[@]}" = 0 || exit 6
    test -f output_00001/COMPLETE
    test "$(stat -c %s output_00001/data_00001.h5)" -lt "$cap"
    env -u LD_LIBRARY_PATH "$py" -sB "$out/iv_live.py" "$m" "$stage"
    sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >"$out/$m/snapshot.sha256"
    if [[ $stage = first ]]; then
        cp initial.csv final.csv report.json "$out/$m/"
        cd "$out"
        # Only this job's disposable, freshly created first-step workspace.
        [[ $tmp = /tmp/iv_live_${SLURM_JOB_ID}_${m}_???????? ]]
        rm -r -- "$tmp"
    fi
done
cd "$out"
if [[ ${#models[@]} == 3 ]]; then
    env -u LD_LIBRARY_PATH "$py" -sB iv_live.py compare
    checks+=(delta.json)
fi
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch build.txt stage.txt revision.txt policy.txt inputs.sha256 "${checks[@]}" \
    */{effective.nml,report.json,initial.csv,final.csv,snapshot.sha256,run.log} >artifacts.sha256
echo "IV_LIVE_${stage}_VERIFIED" >COMPLETE
