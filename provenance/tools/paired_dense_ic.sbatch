#!/bin/bash
#SBATCH --job-name=rar-dense-gas-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_dense_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_dense_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_dense_ic.sbatch")
src=$base/analysis/parent_signs_1759162
cutoff=${2:-7}
case "$cutoff" in
    7) count=30;desc="three meshes";;
    15) count=20;desc="two meshes";;
    *) exit 2;;
esac
root=$base/runs/paired_dense_${SLURM_JOB_ID:?}
check() {
    if [[ $cutoff == 15 ]];then
        (cd "$base/runs/paired_dense_1759177"
         echo "96d961c2c649d2e497e36e92a8281bc9f41d6b307363b64cbb0fb0d3f8eb4ef4  stage.sha256"|sha256sum --status -c
         sha256sum --status -c stage.sha256 fields.sha256)
    fi
    (cd "$src"
     echo 'c2ae413ef398204bb8e1d825b63ac57146fb3182efcd7bf503f1fd7a756004f4  artifacts.sha256'|sha256sum -c --status
     sha256sum -c --status artifacts.sha256 inputs.sha256 data.sha256 archive.sha256)
}
check
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Fixed z49 adiabatic gas on $desc, cutoff $cutoff. GRAFIC IC only, $count files under 64 MiB. No solver run or dumps." > policy.txt
for f in paired_dense_ic paired_parent_ic paired_parent_cic lcdm_parent_source lcdm_g434_music_replay qumond_noise_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
srun --ntasks=1 /home/kjhan/miniconda3/bin/python -EB paired_dense_ic.py "$base" "$cutoff"
while read -r lev name digest build buildhash;do
    if [[ $lev == 4 && $cutoff == 15 ]];then continue;fi
    prior=$base/runs/paired_$name
    b=$base/builds/paired_$build
    (cd "$prior";echo "$digest  stage.sha256"|sha256sum --status -c;sha256sum --status -c stage.sha256)
    (cd "$b";echo "$buildhash  inputs.sha256"|sha256sum --status -c;sha256sum --status -c inputs.sha256
     grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
    echo "$b" > "$lev/build.txt"
    echo "$prior" > "$lev/prior.txt"
    sha256sum "$b"/{inputs.sha256,source/bin/ramses_final3d} "$prior/stage.sha256" >> builds.sha256
    for l in "$lev" "$((lev+1))";do cmp "$lev/ic$l/ic_refmap" "$prior/qumond/ic$l/ic_refmap";done
    for br in newtonian qumond;do
        path="$lev/$br"
        mkdir -p "$path/run"
        for l in "$lev" "$((lev+1))";do ln -s "../ic$l" "$path/ic$l";done
        cp "$prior/$br/run/effective.nml" "$path/run/"
        realpath "$path/run/effective.nml" >> paths.txt
    done
    sed 's/use_mond=.false./use_mond=.true./' "$lev/newtonian/run/effective.nml" |cmp - "$lev/qumond/run/effective.nml"
done <<'BUILDS'
4 sonic_from_1757995 ff00310bcdc4ae0916e53eb591c8460059dfde80dc4b8a2defb3065cd9ccefc6 sonic_1758169 fff6510d1cbf22764a620d2156a4866fe39eec99220a9eb6e69d00eb77a374af
5 mesh_from_1758414 c14bdc3900371b38afebfb18625cfad73620aa5c9e6fafa26a9f3b7a6d9753ce mesh_1758414 40cfce8115754ba2e2273f3388e45536f3d079147ec870835db4a14133227baa
6 grid64_from_1758659 768b0836cbc5f00f15abff894d1b5a4bcf5ea502b75b8dd14a8bd3813df368a2 grid64_1758659 c0b01a8ec7f414aedb01185ef48641b678cb0079109b3ba24abcb928cda9d70b
BUILDS
check
sha256sum [456]/ic?/ic_* > fields.sha256
test "$(wc -l < fields.sha256)" = "$count"
sha256sum *.py job.sbatch *.txt dense.json builds.sha256 fields.sha256 [456]/*.txt [456]/*/run/effective.nml > stage.sha256
sha256sum -c --status stage.sha256 fields.sha256 builds.sha256
echo DENSE_INPUTS_ONLY > COMPLETE
