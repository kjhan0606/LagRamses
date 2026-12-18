#!/bin/bash
#SBATCH --job-name=rar-strain-table
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_table_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_table_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_strain_table.sbatch")
out=$base/analysis/peak_strain_table_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
src=$base/analysis/peak_zoom_strain_1780850
(cd "$src";grep -Fxq 'ZOOM_STRAIN_VERIFIED pair' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
sha256sum "$src"/{summary.json,artifacts.sha256} > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$src/summary.json" > table.csv <<'PY'
import csv,json,math,sys
data=json.load(open(sys.argv[1]))
writer=csv.writer(sys.stdout,lineterminator="\n")
writer.writerow("cube,span_pc,field,div,negative_div_fraction,rms_gradient,isotropic,shear,antisymmetric,relative_L2,residual_L2,spatial_variance_fraction".split(","))
for size in (40,80):
    for h in (1,2,4):
        for key in ("q","n","l","qn","ql"):
            row=data["rows"][f"{size}_{h}"][key]
            full=row["full"]
            fine=full["restricted_L14"]
            frac=fine["squared_norm_fractions"]
            assert math.isclose(sum(frac),1.,abs_tol=1e-12) and min(frac)>=0
            div=fine["mean_divergence"]
            if len(key)==2:
                vals=data["rows"][f"{size}_{h}"]
                diff=[vals[k]["full"]["restricted_L14"]["mean_divergence"] for k in key]
                assert math.isclose(div,diff[0]-diff[1],rel_tol=1e-12)
            rms=fine["rms_gradient"]
            residual=row["residual"]
            ratio=(residual["restricted_L14"]["rms_gradient"]/rms)**2
            assert 0<=ratio<=1
            values=[div,fine["contracting_fraction"],rms,*frac,full["relative_l2"],residual["relative_l2"],ratio]
            writer.writerow([size,round(2000*h*data["dx_kpc"],2),key,*[f"{x:.7g}" for x in values]])
PY
sha256sum inputs.sha256 job.sbatch revision.txt table.csv > artifacts.sha256
echo STRAIN_TABLE_VERIFIED > COMPLETE
