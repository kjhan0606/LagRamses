#!/bin/bash
#SBATCH --job-name=rar-tag-cdm
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tag_cdm_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tag_cdm_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/tag_cdm_$SLURM_JOB_ID
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/tag_cdm.sbatch)
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
ln -s "$base/runs/peak_idmap_tEkUg3xX" start
ln -s "$base/runs/peak_lwide_parent9_FCvRhcx3" end
cmp start/artifacts.sha256 <(show results/peak_idmap_1799894/artifacts.sha256)
cmp end/artifacts.sha256 <(show results/peak_lwide_parent9_1798809/artifacts.sha256)
(cd start; test ! -e FAILED; grep -Fxq INITIAL_CDM_WRITTEN COMPLETE
 sha256sum --strict --status -c artifacts.sha256 full.sha256)
(cd end; test ! -e FAILED; grep -Fxq 'PARENT_Z9_VERIFIED l' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 logs.sha256)
cmp start/ramses_final3d end/ramses_final3d
show results/tag_freeze_1801400/endpoints.npz >endpoints.npz
show results/peak_idtrace_1799921/origins.csv >reference.csv
for code in peak_idtrace lcdm_g434_trace_density tag_cdm;do show tools/$code.py >$code.py;done
(cd start; grep -E '  ic8/ic_posc[xyz]$' inputs.sha256 >"$out/displacement.sha256"
 test "$(wc -l <"$out/displacement.sha256")" -eq 3
 sha256sum --strict --status -c "$out/displacement.sha256")
/home/kjhan/miniconda3/bin/python -sB tag_cdm.py >summary.json
sha256sum endpoints.npz reference.csv >inputs.sha256
sha256sum displacement.sha256 inputs.sha256 *.py coverage.csv sources.npz summary.json revision.txt job.sbatch >artifacts.sha256
echo CDM_FOOTPRINTS_VERIFIED >COMPLETE
