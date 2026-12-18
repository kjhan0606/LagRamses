#!/bin/bash
#SBATCH --job-name=rar-zoom-sparc
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_sparc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_sparc_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_sparc.sbatch")
out=$base/analysis/peak_zoom_sparc_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in ranking.csv sparc.sha256;do
 git -C "$repo" show "$rev:provenance/results/sparc_baryon_feature_screen_20261203/$f" > "$f"
done
git -C "$repo" show "$rev:provenance/results/peak_zoom_apertures_1774990/summary.json" > mass.json
cp "$root"/data/sparc/{SPARC_Lelli2016c.mrt,Rotmod_LTG_official.zip} .
sha256sum -c --strict sparc.sha256
sha256sum job.sbatch revision.txt mass.json ranking.csv sparc.sha256 > inputs.sha256
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - <<'PY'
import csv,math,json
from pathlib import Path
from zipfile import ZipFile
source=json.loads(Path('mass.json').read_text())
assert source['q']==source['l']
mass={int(k):m for k,m in source['q']['mean_baryon_mass_msun'].items()}
box=100000/.6736
for level,m in mass.items():
    assert math.isclose(m,mass[8]/8**(level-8),rel_tol=1e-12)
def grid(length,n):
    l=math.ceil(math.log2(n*box/length))
    assert box/2**l<=length/n<box/2**(l-1)
    return l
cat={r[0]:r for r in (s.split() for s in Path('SPARC_Lelli2016c.mrt').read_text().splitlines()[98:]) if r}
with open('ranking.csv') as f:
    rank={r['galaxy']:r for r in csv.DictReader(f)}
with ZipFile('Rotmod_LTG_official.zip') as z,open('budget.tsv','x') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('name ml stellar_msun baryon_msun L_baryon L_stellar rmin_kpc gap_kpc L4_rmin L8_rmin L4_gap L8_gap'.split())
    for name in ('NGC2403','NGC7793','DDO154'):
        row=cat[name]
        d=rank[name]
        assert float(row[2])==float(d['distance_mpc'])
        lum,hi=(float(row[j])*1e9 for j in (7,13))
        assert min(lum,hi)>0
        path,=[x for x in z.namelist() if Path(x).name==name+'_rotmod.dat']
        rs=[float(line.split()[0]) for line in z.read(path).splitlines() if line.strip() and not line.lstrip().startswith(b'#')]
        assert rs[0]>0 and sorted(set(rs))==rs
        a,b,c=[float(d['r_'+k+'_kpc']) for k in ('left','center','right')]
        assert rs.index(b)-rs.index(a)==rs.index(c)-rs.index(b)==int(d['stride'])
        gap=min(b-a,c-b)
        for ml in (.3,.5,.7):
            star=lum*ml
            bar=star+1.33*hi
            def need(total):
                l=8+math.ceil(math.log(1e6*mass[8]/total,8))
                unit=mass[8]/8**(l-8)
                assert total/(8*unit)<1e6<=total/unit
                return l
            w.writerow([name,ml,star,bar,need(bar),need(star),rs[0],round(gap,6),grid(rs[0],4),grid(rs[0],8),grid(gap,4),grid(gap,8)])
PY
sha256sum --strict --status -c inputs.sha256 sparc.sha256
sha256sum job.sbatch revision.txt mass.json ranking.csv sparc.sha256 inputs.sha256 budget.tsv > artifacts.sha256
echo SPARC_BUDGET_VERIFIED > COMPLETE
