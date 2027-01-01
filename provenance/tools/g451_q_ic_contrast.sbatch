#!/bin/bash
#SBATCH --job-name=rar-g451-q-ic-reference
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_ic_contrast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_ic_contrast_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
mode=$2
[[ $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
show(){ git -C "$repo" show "$revision:provenance/$1"; }
cmp "$0" <(show tools/g451_q_ic_contrast.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
seed=$base/initial_conditions/g451_l13_ic_pair_1912083
table=$base/initial_conditions/qumond_peak_l13_ic_1768731/transfer_z99.dat
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
out=$base/analysis/g451_q_ic_contrast_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
echo "$mode" >mode.txt
printf '%s\n' "Read z=99 ICs only. Zero snapshots and backups. No alteration of the GRAFIC fields." >policy.txt
for name in g451_q_ic_contrast test_g451_q_ic_contrast lcdm_g434_trace_density; do
    show "tools/$name.py" >"$name.py"
done
"$python" -sB -m unittest -v test_g451_q_ic_contrast >tests.txt 2>&1
printf '%s  %s\n' ecceec6d57c77b86ac8cbcdfd92218435b3d011b823dcfdaad9f3bad57323114 "$table" >sources.sha256
check_fields(){
    (cd "$1"
     grep -E '  q/ics/level_(00[89]|01[0-3])/ic_(deltab|velb[xyz]|refmap)$' fields.sha256 >"$out/$2.sha256"
     test "$(wc -l <"$out/$2.sha256")" = 30
     sha256sum --strict --status -c "$out/$2.sha256")
}
(cd "$seed"
 grep -Fxq G451_L13_IC_PAIR_VERIFIED COMPLETE
 for f in artifacts.sha256 inputs.sha256 fields.sha256 noise.sha256; do
     cmp "$f" <(show "results/g451_l13_ic_pair_1912083/$f")
 done
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256
 grep -Fxq "transfer_file = $table" q/music.conf
 grep -F '  wnoise_0008.bin' noise.sha256 | (cd l; sha256sum --strict --status -c -))
sha256sum "$seed"/{points.txt,regions.json,q/music.conf,q/music.conf_log.txt,noise.sha256,fields.sha256} >>sources.sha256
case "$mode" in
    baseline)
        [[ $# == 2 ]]
        other=$base/analysis/g451_music_longwaves_1918871
        show results/g451_uniform_duplicates_20270101/plan.json |
            "$python" -sB -c '
import json, sys
for name, (_, digest) in json.load(sys.stdin)["protected"].items():
    if "/ics/level_008/ic_" in name:
        print(digest+"  "+name)' >uniform.sha256
        test "$(wc -l <uniform.sha256)" = 8
        sha256sum --strict --status -c uniform.sha256
        sha256sum uniform.sha256 >>sources.sha256
        ;;
    pair)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ ]]
        baseline=$base/analysis/g451_q_ic_contrast_$3
        other=$base/initial_conditions/g451_q_long_$4
        (cd "$baseline"
         grep -Fxq G451_Q_IC_BASELINE_MEASURED COMPLETE
         grep -Fxq "$revision" revision.txt
         sha256sum --strict --status -c artifacts.sha256)
        (cd "$other"
         grep -Fxq G451_LONG_WAVE_ZOOM_FIELDS_MEASURED COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256
         grep -Fxq "transfer_file = $table" q/music.conf
         cmp points.txt "$seed/points.txt"
         cmp regions.json "$seed/regions.json"
         cmp noise.sha256 "$seed/noise.sha256")
        uniform=$(awk '$2 ~ /\/MUSIC_longwaves$/ {print $2}' "$other/parents.sha256")
        [[ $uniform =~ ^/gpfs/kjhan/RAR_QUMOND/analysis/g451_music_longwaves_[0-9]+/MUSIC_longwaves$ ]]
        (cd "$(dirname "$uniform")"
         grep -Fxq G451_LONG_WAVE_UNIFORM_IC_VERIFIED COMPLETE
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
        "$python" -sB - "$seed/q/music.conf" "$other/q/music.conf" <<'PY'
from configparser import ConfigParser
from math import pi
import sys

def deck(path):
    cfg = ConfigParser(interpolation=None)
    cfg.optionxform = str
    with open(path) as stream:
        cfg.read_file(stream)
    return {s:dict(cfg[s]) for s in cfg.sections()}
full, cut = map(deck, sys.argv[1:])
assert float(cut["setup"].pop("transfer_kmax_hmpc")) == 2*pi*8/25
assert full == cut
PY
        check_fields "$other" cut
        sha256sum "$baseline/contrast.json" "$other"/{q/music.conf,fields.sha256,artifacts.sha256} cut.sha256 >>sources.sha256
        ;;
    *) exit 2 ;;
esac
sha256sum --strict --status -c sources.sha256
check_fields "$seed" full
sha256sum job.sbatch revision.txt mode.txt policy.txt *.py tests.txt sources.sha256 full.sha256 >inputs.sha256
"$python" -sB g451_q_ic_contrast.py "$seed" "$table" "$mode" "$other"
if [[ $mode == pair ]]; then
    "$python" -sB - "$baseline/contrast.json" <<'PY'
import json, math, sys
from pathlib import Path
base, pair = (json.loads(Path(f).read_text()) for f in (sys.argv[1], "contrast.json"))
for level, record in base["levels"].items():
    current = pair["levels"][level]
    assert current["cells"] == record["cells"]
    for field, projections in record["fields"].items():
        for key, measures in projections.items():
            for k, expected in measures["rms"].items():
                measured = current["fields"][field][key]["rms"][k]
                assert math.isclose(measured, expected, rel_tol=1.e-7, abs_tol=1.e-17)
PY
fi
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum *.py job.sbatch mode.txt policy.txt revision.txt tests.txt contrast.json *.sha256 >artifacts.sha256
if [[ $mode == baseline ]]; then
    echo G451_Q_IC_BASELINE_MEASURED >COMPLETE
else
    echo G451_Q_IC_PAIR_MEASURED >COMPLETE
fi
