#!/bin/bash
#SBATCH --job-name=rar-g434-motion
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_face_motion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_face_motion_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_face_motion.sbatch")

out=$base/analysis/g434_face_motion_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap" mask
echo 'f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37  mask' > inputs.sha256
args=()
for item in 1764616:00003 1765622:00004 1765503:00001 1766352:00002;do
    dir=$base/runs/qumond_g434_sources_${item%:*}
    n=${item#*:}
    file=output_$n/data_$n.h5
    (cd "$dir";test -s COMPLETE;grep -Fq "  $file" checkpoint.sha256
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    sha256sum "$dir"/{artifacts.sha256,checkpoint.sha256} >> inputs.sha256
    args+=("$dir/$file")
done
for item in "Q:$2" "N:$3";do
    tag=${item%:*}
    id=${item#*:}
    [[ $id =~ ^[0-9]+$ ]]
    dir=$base/runs/g434_uniform_pair_$id
    (cd "$dir";grep -Fxq G434_UNIFORM_PAIR_VERIFIED COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for file in ramses_final3d ic8/ic_{deltab,velbx,velby,velbz,pvar_00001,pvar_00002,pvar_00003};do
        cmp "$dir/$file" "$base/runs/qumond_g434_sources_1764616/$file"
    done
    sha256sum "$dir"/{inputs.sha256,artifacts.sha256} >> inputs.sha256
    ln -s "$dir/rank_0.log" "$tag.log"
    ln -s "$dir/effective.nml" "$tag.nml"
    args+=("$dir/output_00001/data_00001.h5" "$dir/output_00002/data_00002.h5")
done
grep -Fxq ' use_mond=.true.' Q.nml
grep -Fxq ' use_mond=.false.' N.nml
cmp Q.nml <(sed 's/^ use_mond=.false.$/ use_mond=.true./' N.nml)
git -C "$repo" show "$rev:provenance/results/g434_faces_1775895/stencils.npz" > stencils.npz
sha256sum stencils.npz >> inputs.sha256
for snap in "${args[@]}";do
    num=${snap##*/data_}
    sha256sum "${snap%/*}/info_${num%.h5}.txt" >> inputs.sha256
done
prior=provenance/results/g434_compensated_1775815
git -C "$repo" show "$rev:$prior/summary.json" > baseline.json
git -C "$repo" archive "$rev" -- provenance/tools/{g434_face_motion,g434_faces,g434_windows,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
sha256sum Q.log N.log Q.nml N.nml baseline.json job.sbatch revision.txt provenance/tools/*.py tests/*.py >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$PWD/tests" /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_face_motion.py "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo G434_FACE_MOTION_VERIFIED > COMPLETE
