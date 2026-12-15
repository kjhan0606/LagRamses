#!/bin/bash
#SBATCH --job-name=rar-dense-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dense_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dense_audit_%j.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_dense_audit.sbatch")
p=$base/runs/paired_sonic_from_1757995
m=$base/runs/paired_mesh_from_1758414
g=$base/runs/paired_grid64_from_1758659
root=$base/analysis/dense_audit_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only z49 gas histories. No simulations or dumps. Budget 128 MiB." > policy.txt
r=$base/runs/paired_dense_1759177
last=${2:?level}
[[ "$last" == 5 || "$last" == 6 ]]
echo "$last" > last.txt
witness=$base/runs/lcdm_grid64_inventory_1759262
unset RAR_CDM64_WITNESS
if [[ "$last" == 6 ]];then
    cp "$witness/exact.txt" "$root/exact.txt"
    export RAR_CDM64_WITNESS=$root/exact.txt
fi
check() {
    if [[ "$last" == 6 ]];then
       (cd "$witness"
        grep -Fxq LCDM_MASS_REPLAY COMPLETE
        grep -Fxq fc2bfbd5ec372d73f80a4299fefd262b330fe03b revision.txt
        grep -Fq 'job=1759272 ' launch.txt
        sha256sum --status -c raw.sha256 inputs.sha256
        for f in entropy.bin gas_base.bin effective.nml;do cmp "run/$f" "$g/lcdm/run/$f";done
        cmp "$root/exact.txt" exact.txt)
    fi
    (cd "$r"
     echo '96d961c2c649d2e497e36e92a8281bc9f41d6b307363b64cbb0fb0d3f8eb4ef4  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 builds.sha256 fields.sha256
     for ((lev=4;lev<=last;lev++));do
        for br in newtonian qumond;do
            c=$lev/$br
            grep -Fxq DENSE_RUN_REQUIRES_ANALYSIS "$c/COMPLETE"
            grep -Fxq 47240bd9d3b589e3f1f98f2d0d1eb1d3f65dc21e "$c/revision.txt"
            grep -Fq "array=1759182 case=$c " "$c/launch.txt"
            sha256sum --status -c "$c/raw.sha256" "$c/inputs.sha256"
            for k in "$lev" "$((lev+1))";do test "$(realpath -e "$c/ic$k")" = "$r/$lev/ic$k";done
        done
     done)
    if [[ "$last" == 6 ]];then
    (cd "$g"
     echo '768b0836cbc5f00f15abff894d1b5a4bcf5ea502b75b8dd14a8bd3813df368a2  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256
     for case in lcdm newtonian qumond;do
         grep -Fxq GRID64_RUN_FINISHED_REQUIRES_ANALYSIS "$case/COMPLETE"
         grep -Fxq 30a8a40879491cecaf77d7bc462e5915aa78eded "$case/revision.txt"
         grep -Fq "array=1758762 case=$case " "$case/launch.txt"
         sha256sum --status -c "$case/raw.sha256" "$case/inputs.sha256"
     done)
    (cd "$base/builds/paired_grid64_1758659";sha256sum --status -c "$g/paired_inputs.sha256" "$g/inputs.sha256")
    fi
    (cd "$p"
     echo 'f367d38ede157da1a977e5f6d1ead1f1ef18bebc09db4203c24468c1297683df  raw.sha256'|sha256sum --status -c
     sha256sum --status -c raw.sha256 inputs.sha256 stage.sha256)
    (cd "$base/analysis/qumond_parent_spectra_1757442";sha256sum --status -c "$p/paired_inputs.sha256")
    (cd "$m"
     echo 'c14bdc3900371b38afebfb18625cfad73620aa5c9e6fafa26a9f3b7a6d9753ce  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256
     for case in lcdm half baseline flat newtonian qumond;do
         grep -Fxq MESH_RUN_FINISHED_REQUIRES_ANALYSIS "$case/COMPLETE"
         grep -Fxq f203c71ca126e43c2f287f8c4d06f83e6c17df5a "$case/revision.txt"
         grep -Fq "array=1758435 case=$case " "$case/launch.txt"
         sha256sum --status -c "$case/raw.sha256" "$case/inputs.sha256"
     done)
    (cd "$base/builds/paired_mesh_1758414";sha256sum --status -c "$m/paired_inputs.sha256" "$m/inputs.sha256")
}
check
sha256sum "$p/raw.sha256" "$m"/*/raw.sha256 "$r"/{4,5}/{qumond,newtonian}/raw.sha256 "$r"/stage.sha256 > parents.sha256
if [[ "$last" == 6 ]];then sha256sum "$g"/*/raw.sha256 "$r"/6/{qumond,newtonian}/raw.sha256 >> parents.sha256;fi
if [[ "$last" == 6 ]];then sha256sum "$witness/raw.sha256" exact.txt >> parents.sha256; fi
old=$base/runs/paired_growth_from_1757679/source
test "$(git -C "$old" rev-parse HEAD)" = 6dd3c97d8c6e8968511cfdc2de51c57814d5fd63
git -C "$repo" archive "$rev" -- 'provenance/tools/paired*.py' 'provenance/tools/test_paired*.py' provenance/tools/{lcdm_parent_source,qumond_parent_spectra,lcdm_g434_music_replay,qumond_noise_replay}.py tests/qumond_cosmo_step.nml.in tests/check_qumond_cosmo_step.py | tar xf -
tools=$root/provenance/tools
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$tools:$root/tests:$old/provenance/tools:$old/tests"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
sha256sum last.txt revision.txt policy.txt parents.sha256 job.sbatch provenance/tools/*.py tests/* > inputs.sha256
(cd "$tools"; "$py" -B -m unittest discover -v -p 'test_paired_*.py') > tests.log 2>&1
"$py" -B "$tools/paired_dense_audit.py" "$r" "$last" > review.log
check
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 review.log tests.log audit.json growth.csv responses.csv > artifacts.sha256
echo DENSE_SEED_COMPARISON > COMPLETE
