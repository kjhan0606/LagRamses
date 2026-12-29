#!/bin/bash
#SBATCH --job-name=rar-g451-vel-box
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=7G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_velocity_box_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_velocity_box_%j.err
set -Eeuo pipefail
umask 077
module purge
ulimit -c 0
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_velocity_box.sbatch)
seed=$base/initial_conditions/g451_seed_pair_1801685
out=$base/analysis/g451_velocity_box_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base"|tail -1)
((free>2*1024**3))
mkdir "$out"; cd "$out"
echo "G451 vs uniform periodic z=99 gas. Read-only, no field outputs, snapshots or backups. Free bytes $free." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_velocity_box g451_wave_pair lcdm_g434_trace_density; do
    show "tools/$f.py" >"$f.py"
done
for p in samples.npz settings.json; do
    show results/qumond_z99_l13_transfer_1767533/fine_tighter/"$p" >"$p"
    show results/qumond_z99_l13_transfer_1767533/archive.sha256 | sed -n "s#  fine_tighter/$p\$#  $p#p" |sha256sum --status --strict -c -
done
show results/g451_wave_pair_1890940/control.json >control.json
show results/g451_wave_pair_1890940/artifacts.sha256 |grep -F '  control.json' |sha256sum --status --strict -c -
ref=$base/initial_conditions/qumond_g434_zoom_ic_1762920
show results/qumond_g434_ic_1763070/generation.sha256 >uniform.sha256
sha256sum --status --strict -c uniform.sha256
(cd "$ref"
 grep -Fxq UNIGRID_SIGNED_FIELDS_VERIFIED UNIGRID_COMPLETE
 sha256sum --status --strict -c unigrid.sha256
 grep -E '  (transfer_z99.dat|unigrid/g434/music.conf|lcdm_noise.sha256)$' inputs.sha256 |sha256sum --status --strict -c -
 grep -F '  g434/wnoise_0008.bin' lcdm_noise.sha256 | (cd unigrid; sha256sum --status --strict -c -))
show results/g451_trace_ic_models_1802002/seed.sha256 >seed.sha256
sha256sum --strict --status -c seed.sha256
(cd "$seed"
 sha256sum --status --strict -c artifacts.sha256 inputs.sha256
 grep -F '  q/ics/' fields.sha256 >"$out/selected.sha256"
 test "$(wc -l <"$out/selected.sha256")" = 30
 sha256sum --status --strict -c "$out/selected.sha256"
 test l/wnoise_0008.bin -ef q/wnoise_0008.bin
 grep -F '  wnoise_0008.bin' noise.sha256 | (cd q; sha256sum --status --strict -c -)
 grep -Fq 'cosmology/vfact = 241.915681768' q/music.conf_log.txt
 grep -Fxq 'grafic_gas_only = yes' q/music.conf
 grep -Fxq 'nspec = 0.965' q/music.conf
 grep -Fq 'cosmology/pnorm = 3.02318319258e-11' q/music.conf_log.txt
 src=$(sed -n 's/^transfer_file = //p' q/music.conf)
 grep -Fxq "$(sha256sum "$src")" inputs.sha256
 cp "$src" "$out/original.dat")
cmp original.dat "$ref/transfer_z99.dat"
sha256sum *.py original.dat samples.npz settings.json control.json uniform.sha256 selected.sha256 seed.sha256 job.sbatch revision.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_velocity_box.py "$seed" "$ref/unigrid"
sha256sum --strict --status -c inputs.sha256 seed.sha256
sha256sum job.sbatch revision.txt inputs.sha256 seed.sha256 selected.sha256 policy.txt uniform.sha256 location.json >artifacts.sha256
echo G451_VELOCITY_BOX_VERIFIED >COMPLETE
