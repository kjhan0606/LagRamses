#!/bin/bash
#SBATCH --job-name=rar-disc-radii
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_disc_radii_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_disc_radii_%j.err
set -Eeuo pipefail
umask 077
module purge
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/zoom_apertures_1804240
revision=${1:?source revision}
show() { git -C "$repo" show "$revision:provenance/$1"; }
cmp "$0" <(show tools/zoom_disc_radii.sbatch)
mkdir "$base/zoom_disc_radii_$SLURM_JOB_ID"
cd "$base/zoom_disc_radii_$SLURM_JOB_ID"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
cmp "$src/artifacts.sha256" <(show results/zoom_apertures_1804240/artifacts.sha256)
(cd "$src" && sha256sum --strict --status -c artifacts.sha256 -c inputs.sha256 -c parents.sha256)
for file in targets.csv summary.json apertures.csv g{434,451,470,487,503,1059}_l.conf NGC2403 NGC7793 NGC1744 DDO47; do
    ln -s "$src/$file" "$file"
done
ln -s "$project/data/sparc/Rotmod_LTG_official.zip" .
echo '0a80cc90714828cc28b7dd57923576714d209f2490328c087c4a4ad607faf588  Rotmod_LTG_official.zip' | sha256sum --strict --status -c -
show results/ngc1744_harmonics_1757653/products/coverage.csv >coverage.csv
show results/ddo47_outer_1756508/0/products/rings.csv >ddo.csv
for tool in zoom_disc_radii zoom_aperture_counts; do show "tools/$tool.py" >"$tool.py"; done
sha256sum coverage.csv ddo.csv Rotmod_LTG_official.zip "$src/artifacts.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_disc_radii.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 zoom_disc_radii.py zoom_aperture_counts.py disc_counts.csv >artifacts.sha256
echo ZOOM_DISC_RADII_VERIFIED >COMPLETE
