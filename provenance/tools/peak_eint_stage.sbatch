#!/bin/bash
#SBATCH --job-name=rar-eint-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_eint_stage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_eint_stage_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_eint_stage.sbatch")
ref=$base/builds/lcdm_merged_inventory_1772767
old=$base/runs/rar_hilbert_restore_1763964
(cd "$ref";grep -Fxq MERGED_INVENTORY_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd "$base/builds/qumond_g434_fft_1764118";sha256sum --strict --status -c reference_objects.sha256 artifacts.sha256)
out=$base/builds/peak_eint_stage_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
mkdir -p patch/lagRamses
cp "$ref/patch/lagRamses/amr_index.h" patch/lagRamses/
git -C "$repo" show "$rev:provenance/tools/peak_eint_stage.inc" > probe.inc
git -C "$repo" show dc1f2173:patch/lagRamses/bimond_rational.f90 > patch/lagRamses/bimond_rational.f90
git -C "$repo" show dc1f2173:patch/lagRamses/amr_step.jaehyun.f90 > original.f90
cmp original.f90 "$old/patch/lagRamses/amr_step.jaehyun.f90"
case ${2:-shadow} in
  shadow) ;;
  coupled)
    git -C "$repo" show dc1f2173:patch/cuRamses/godunov_fine.kjhan.f90 > hydro.f90
    cmp hydro.f90 "$base/builds/paired_fft_1760792/source/patch/cuRamses/godunov_fine.kjhan.f90"
    git -C "$repo" show "$rev:provenance/tools/peak_work.inc" >> probe.inc
    ;;
  *) exit 1 ;;
esac
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -B - "$ref" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, sys, subprocess
ref=Path(sys.argv[1])
lines=(ref/"build.log").read_text().splitlines()
s=Path("original.f90").read_text()
for i,(token,after) in enumerate([("call godunov_fine(ilevel)",False),("call set_uold(ilevel)",False),
        (None,False),("call set_uold(ilevel)",True),
        ("call diag_check_eint('godunov+sync',ilevel)",True),("call diag_check_eint('cooling',ilevel)",True)]):
    if token is None:
        token="call peak_eint_stage(ilevel,1)"
        after=True
    assert s.count(token)==1
    probe=f"call peak_eint_stage(ilevel,{i})"
    s=s.replace(token,"\n     ".join((token,probe) if after else (probe,token)))
if Path("hydro.f90").exists():
    hydro=Path("hydro.f90").read_text()
    begin=hydro.index("subroutine set_uold(ilevel)")
    end=hydro.index("end subroutine set_uold",begin)+len("end subroutine set_uold")
    setter=hydro[begin:end]
    assert setter.count("call add_gravity_source_terms(ilevel)")==1
    setter=setter.replace("set_uold","peak_set_uold").replace("call add_gravity_source_terms","call peak_work_kick")
    assert s.count("call set_uold(ilevel)")==1
    s=s.replace("call set_uold(ilevel)","call peak_set_uold(ilevel)")+"\n"+setter+"\n"
Path("instrumented.f90").write_text(s+Path("probe.inc").read_text())
flags=shlex.split(next(x for x in lines if " -c diag_eint.f90 " in x))
link=shlex.split(next(x for x in lines if " -o ramses_final3d " in x))
index,=[i for i,x in enumerate(link) if Path(x).name=="amr_step.jaehyun.o"]
for i,x in enumerate(link):
    if x.endswith(".o") and not Path(x).is_absolute():link[i]=str(ref/x)
link[index]="instrumented.o"
for command in (flags[:flags.index("-c")]+["-c","instrumented.f90","-o","instrumented.o"],link):
    print(shlex.join(command),flush=True)
    subprocess.run(command,check=True)
PY
grep -aFq PEAK_EINT_STAGE ramses_final3d
sha256sum job.sbatch revision.txt compiler.txt build.log original.f90 probe.inc instrumented.f90 instrumented.o patch/lagRamses/* ramses_final3d "$ref/artifacts.sha256" > artifacts.sha256
if [[ -f hydro.f90 ]];then
    grep -aFq PEAK_WORK ramses_final3d
    echo EINT_WORK_BUILD_VERIFIED > COMPLETE
else
    echo EINT_STAGE_BUILD_VERIFIED > COMPLETE
fi
