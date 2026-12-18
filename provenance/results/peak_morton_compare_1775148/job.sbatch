#!/bin/bash
#SBATCH --job-name=rar-wide-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_morton_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_morton_compare_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_morton_compare.sbatch")
[[ $2 =~ ^[0-9]+$ ]]
new=$base/builds/peak_morton_$2
old=$base/builds/paired_fft_1760792
(cd "$old";grep -Fxq FFT_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256)
(cd "$new";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
cmp "$new/source/tests/test_qumond_fixed_epoch.f90" "$old/source/tests/test_qumond_fixed_epoch.f90"
out=$base/analysis/peak_morton_compare_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
sha256sum "$old"/{inputs.sha256,epoch?.log} "$new"/{artifacts.sha256,epoch?.log} > inputs.sha256
for k in 0 1; do
    for kind in old new;do
        grep -E '^(three levels:|level, leaves|BASE_FFT_COMPARE|PASS )' "${!kind}/epoch$k.log" > "$kind$k.txt"
    done
done
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - <<'PY' > summary.json
import math,json,re
from pathlib import Path
def rows(path,tag):
    lines=Path(path).read_text().splitlines()
    assert sum(s.startswith('PASS ') for s in lines)==12
    result=[]
    for s in lines:
        if s.startswith(tag):
            x=[float(v) for v in re.findall(r'[-+]?\d+(?:\.\d+)?(?:E[-+]?\d+)?',s)]
            assert all(map(math.isfinite,x))
            result.append(x)
    return result
summary={}
for k in (0,1):
    for tag,n,width,prefix,count in [('level,',8,12,3,6),('three levels:',4,7,3,2),('BASE_FFT',8,5,3,2)]:
        a,b=[rows(f'{v}{k}.txt',tag) for v in ('old','new')]
        assert len(a)==len(b)==n
        delta=[]
        for x,y in zip(a,b):
            assert len(x)==len(y)==width and x[:prefix]==y[:prefix]
            delta.extend(abs(x[i]-y[i]) for i in range(prefix,prefix+count))
        summary[str(k)+'_'+tag]=dict(rows=n,max_absolute_difference=max(delta),identical_printed_rows=a==b)
        assert max(delta)<1e-6
print(json.dumps(summary,indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 old?.txt new?.txt summary.json > artifacts.sha256
echo WIDE_COMPARISON_VERIFIED > COMPLETE
