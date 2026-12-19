#!/bin/bash
#SBATCH --job-name=rar-p3-partial
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_partial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_partial_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?audit commit}
id=1791755
[[ "$id" =~ ^[1-9][0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qmpi_partial.sbatch")
src=$base/runs/peak_qmpi_$id
root=$base/analysis/peak_qmpi_partial_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src"
 test -f FAILED
 grep -Fxq fd2da18febe350cdabeefb7c6f11a87d9392193f revision.txt
 sha256sum --strict --status -c inputs.sha256 staged.sha256
 grep -Fxq 00001 continuous/output_00001/COMPLETE
 grep -Fq 'High-mass previous cumulative failed:' continuous/rank_3.log
 grep -Fq 'MPI_Abort(MPI_COMM_WORLD, 53)' continuous/rank_3.log)
sha256sum "$src"/continuous/{rank_*.log,output_00001/data_00001.h5} >inputs.sha256
cp "$src"/{continuous.nml,center.txt} .
git -C "$repo" show "$rev:provenance/tools/peak_qmpi_check.py" |sed '/^whole,births=/,$d' >audit.py
cat >>audit.py <<'PY'
import sys
src=Path(sys.argv[1])/"continuous"
out=Path("partial")
out.mkdir()
(out/"output_00001").symlink_to(src/"output_00001")
z={}
for k in range(4):
    name=f"rank_{k}.log"
    log=(src/name).read_text()
    for row in records(log,'RAR_BIRTH_COMPOSITION_V1',17):
        if row[4]>0:
            z[int(row[3])]=dict(step=int(row[0]),rank=k+1,metallicity=row[4])
    # Stop before any transaction from the failed step.
    markers=list(re.finditer(r"RAR_POPIII_ID_V1\s+\d+\s+\d+\s+\d+\s+\d+\s+\d+\s+194\s",log))
    (out/name).write_text(log[:markers[0].start()] if markers else log)
updates,births=transactions("partial",0,194)
saved=stars("partial",1)
early={k:r for k,r in updates.items() if k[1]<192}
chain(early,{k:r for k,r in births.items() if r[0]<192},{},saved,0,192)
assert set(z)=={94} and 0<z[94]["metallicity"]<1.e-11 and z[94]["step"]==193
print(json.dumps(dict(first_enriched=z,steps_0_to_191=summary(early),
                      steps_0_to_193=summary(updates),stars_at_192=len(saved)),indent=2))
PY
/home/kjhan/miniconda3/bin/python -IsB audit.py "$src" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch audit.py revision.txt inputs.sha256 continuous.nml center.txt summary.json >artifacts.sha256
echo PARTIAL_RUN_CLASSIFIED >COMPLETE
