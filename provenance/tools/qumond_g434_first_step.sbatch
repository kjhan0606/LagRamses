#!/bin/bash
#SBATCH --job-name=rar-q-g434-first
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_first_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_first_step_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
seed_id=$2
[[ "$seed_id" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_g434_first_step.sbatch")
seed=$base/initial_conditions/qumond_g434_zoom_ic_$seed_id
binary=$base/runs/qumond_mpi_evolution_1762766
benchmark=$base/runs/qumond_mpi_radiative_1762820
(cd "$seed"; grep -Fxq GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256)
(cd "$benchmark"; grep -Fxq DISTRIBUTED_RADIATIVE_EVOLUTION_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256 parents.sha256 artifacts.sha256)
cmp "$binary/ramses_final3d" "$benchmark/ramses_final3d"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
out=$base/runs/qumond_g434_first_step_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cp "$benchmark/ramses_final3d" .
cp "$binary/tests/"{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
sha256sum "$seed/artifacts.sha256" "$benchmark/inputs.sha256" "$benchmark/artifacts.sha256" > parents.sha256
for lev in {8..12}; do
    printf -v dirname 'level_%03d' "$lev"
    mkdir "ic$lev"
    for field in ic_deltab ic_velbx ic_velby ic_velbz ic_refmap; do
        test -f "$seed/zoom/ics/$dirname/$field"
        ln -s "$seed/zoom/ics/$dirname/$field" "ic$lev/$field"
    done
done
cat > effective.nml <<'NML'
&RUN_PARAMS
 cosmo=.true.
 hydro=.true.
 poisson=.true.
 pic=.false.
 sink=.false.
 rt=.false.
 radiation_transport='none'
 static=.false.
 nrestart=0
 nstepmax=1
 ncontrol=1
 nremap=0
 remap_thresh=0.
 nsubcycle=5*1
 use_mond=.true.
 use_fftw=.true.
 gpu_fft=.false.
/
&COSMO_PARAMS
 omega_b=0.0493017
 omega_m=0.0493017
 omega_l=0.9506983
 h0=67.36
/
&AMR_PARAMS
 levelmin=8
 levelmax=12
 boxlen=1.
 ngridtot=40000000
 ngridmax_auto=.false.
 nparttot=0
 nexpand=5*0
/
&INIT_PARAMS
 filetype='grafic'
 initfile(1)='ic8'
 initfile(2)='ic9'
 initfile(3)='ic10'
 initfile(4)='ic11'
 initfile(5)='ic12'
 grafic_nreaders=1
/
&REFINE_PARAMS
 ivar_refine=0
 ic_refmap_fixed=.true.
 m_refine=5*-1.
/
&OUTPUT_PARAMS
 noutput=1
 aout=1.1
 tout=1.0d100
 foutput=1000000000
 fbackup=1000000000
 outformat='hdf5'
/
&HYDRO_PARAMS
 gamma=1.6666666666666667
 smallr=1d-10
 smallc=1d-10
 pressure_fix=.false.
 slope_type=2
 courant_factor=0.4
 riemann='hllc'
/
&PHYSICS_PARAMS
 cooling=.true.
 cooling_method='original'
 cooling_varmax=256.
 J21=0.
 z_reion=8.5
 delayed_cooling=.false.
 metal=.false.
 isothermal=.false.
 t_star=0.
 eps_star=0.
 T2_star=0.
 jeans_ncells=0.
 dust_mass_enabled=.false.
 yieldtablefilename='no_yield_table.dat'
/
&POISSON_PARAMS
 gravity_type=0
 maxiter_fine=100
 abort_on_mg_nonconvergence=.true.
/
&STELLAR_ENRICHMENT_PARAMS
 feedback_mode='legacy'
 use_h=.false., use_he=.false., use_c=.false., use_n=.false., use_o=.false.
 use_ne=.false., use_mg=.false., use_si=.false., use_s=.false., use_ca=.false., use_fe=.false.
 use_wind=.false., use_agb=.false., use_snii=.false., use_snia=.false., use_pisn=.false.
/
&MOND_PARAMS
 mond_type=1
 mond_mu_type=1
 a0_mond=1.2d-8
 g_ext_mond=0.,0.,0.
/
NML
printf 'Diagnostic baryon-only Group 434 zoom at z=99, one synchronized HLLC step with heating and cooling. Effective namelist %s/effective.nml. One dummy a=1.1 (z=-0.09091), tout=1e100, periodic intervals 1e9. Zero snapshots and backups. New logs and executable below 256 MiB. Free bytes %s.\n' "$out" "$free" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt parents.sha256 output_policy.txt ramses_final3d effective.nml *.py > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_GLOBAL_INVENTORY=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log
grep -Fq 'Run completed' run.log
test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
if grep -Eiq 'failed to converge|NaN/Inf detected|QUMOND .*failed|FATAL:' run.log; then exit 1; fi
/home/kjhan/miniconda3/bin/python -Bs - <<'PY' > summary.json
import json
from pathlib import Path
import re

import numpy as np
from check_qumond_cosmo_step import records

log = Path("run.log").read_text()
if log.count("IC/namelist omega_b consistent:") < 5:
    raise ValueError("missing cosmology check on a GRAFIC level")
startup = log.split("Initial mesh structure",1)[1].split("Starting time integration",1)[0]
finest = int(re.search(r"Level\s+12 has\s+(\d+) grids",startup)[1])*8
end = records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
field = records(log,"RAR_QUMOND_PUBLICATION_V1",10)
if finest < 1000000 or end.shape != (1,5) or field.shape != (2,10):
    raise ValueError("unexpected grid coverage or evolution count")
if np.max(field[:, 5:7]) > 1e-9 or np.max(field[:,7]) > 1e-12:
    raise ValueError("Newtonian/QUMOND solve or phantom source failed")
if field[0,2] != field[1,2] or np.min(field[:,-1]) <= 0.:
    raise ValueError("invalid topology or acceleration")
np.testing.assert_allclose(field[:,1],end[0,1:3],atol=1e-13,rtol=0.)
print(json.dumps(dict(initial_fine_gas_cells=finest, leaves=int(field[0,2]),
                      completed_coarse_steps=len(end), mass=float(end[0,-1]),
                      true_relative_residuals=field[:,5:7].tolist(),
                      rms_accelerations=field[:,-1].tolist()), indent=2))
PY
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 run.log summary.json > artifacts.sha256
echo GROUP434_BARYON_QUMOND_FIRST_STEP_VERIFIED > COMPLETE
