#!/bin/bash
#SBATCH --job-name=rar-zoom-flux
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_flux_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_flux_%j.err
set -Eeuo pipefail
umask 077
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
mkdir "$base/zoom_initial_flux_$SLURM_JOB_ID"
cd "$base/zoom_initial_flux_$SLURM_JOB_ID"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_initial_flux.sbatch")
echo "$rev" >revision.txt
for s in zoom_initial_flux lcdm_g434_trace_density; do git -C "$repo" show "$rev:provenance/tools/$s.py" >"$s.py"; done
for pair in control_1802154 control_z84_1802202; do
    parent="$base/zoom_trace_growth_$pair"
    output=00001
    if [[ $pair == control_z84* ]]; then output=00002; fi
    (cd "$parent"; cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/zoom_trace_growth_$pair/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256 selection.sha256)
    sha256sum "$parent"/{cells.csv,growth.json} "$parent"/{l,q}/output_$output/info_$output.txt >>inputs.sha256
    for field in ic_{refmap,deltab,velbx,velby,velbz}; do
        for model in l q; do
            file=$parent/$model/ic14/$field
            if [[ $output == 00001 ]]; then
                sha256sum "$file" >>inputs.sha256
            else
                [[ "$file" -ef "$base/zoom_trace_growth_control_1802154/$model/ic14/$field" ]]
            fi
        done
    done
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_initial_flux.py "$parent" "$output" >"$pair.json"
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt *.py inputs.sha256 control*.json flux*.csv >artifacts.sha256
echo INITIAL_FLUX_VERIFIED >COMPLETE
