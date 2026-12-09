#!/bin/bash
#SBATCH --job-name=SIDM_build_zoom
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=build_sidm_zoom_%j.log
source /opt/ohpc/pub/intel/oneapi/setvars.sh >/dev/null 2>&1
cd /home/kjhan/BACKUP/lagRamses-SIDM/bin
echo "commit $(git -C .. rev-parse HEAD) start $(date)"
make clean >/dev/null 2>&1
make USE_FFTW=1 EXEC=ramses_zoom ramses
rc=$?
echo "make rc=$rc $(date)"; ls -la ramses_zoom3d && sha256sum ramses_zoom3d
