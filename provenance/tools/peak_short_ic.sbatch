#!/bin/bash
#SBATCH --job-name=rar-short-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_ic_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_short_ic.sbatch)
root=$base/initial_conditions/peak_short_ic_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 34359738368
echo "z99 100 Mpc/h paired 256^3 ICs excluding long modes, no evolution. Estimated 0.88 GiB, allow 2 GiB. free_bytes=$free" >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_short_ic lcdm_g434_trace_density qumond_parent_spectra lcdm_g434_music_replay;do
    show "tools/$name.py" > "$name.py"
done
ln -s "$base/initial_conditions/peak_reference_ic_1781020" reference
ln -s "$base/runs/peak_reference_epoch_1781089" q
ln -s "$base/runs/peak_reference_epoch_1781202" l
cmp reference/inputs.sha256 <(show results/peak_reference_ic_1781020/inputs.sha256)
(cd reference;sha256sum --strict --status -c inputs.sha256)
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' | sha256sum --strict --status -c -
for b in q l;do
    (cd "$b";grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    gate=1781075
    if [[ $b == l ]];then gate=1781076;fi
    show "results/peak_reference_gate_$gate/effective.nml" >"${b}_gate.nml"
    cp "$b/effective.nml" "${b}_epoch.nml"
    cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' "$b/inputs.sha256") <(show "results/peak_reference_gate_$gate/inputs.sha256"|grep -E '  (ic8/|ssp/|ramses_final3d$)')
done
sha256sum job.sbatch policy.txt *.py revision.txt *.nml reference/inputs.sha256 {q,l}/{artifacts.sha256,inputs.sha256} >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -IsB peak_short_ic.py
sha256sum filtered_{q,l}/ic_* >filtered.sha256
sha256sum --strict --status -c inputs.sha256
for b in q l;do
    for mode in gate epoch;do
        d=$base/runs/peak_short_${SLURM_JOB_ID}_${b}_$mode
        mkdir "$d"
        cp "${b}_$mode.nml" "$d/effective.nml"
        sha256sum "$d/effective.nml" >>staged.sha256
    done
done
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 filtered.sha256 fields.json *.nml staged.sha256 >artifacts.sha256
echo PAIRED_SHORT_IC_VERIFIED >COMPLETE
