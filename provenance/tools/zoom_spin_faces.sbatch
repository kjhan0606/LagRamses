#!/bin/bash
#SBATCH --job-name=rar-spin-faces
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_faces_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_faces_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_spin_faces.sbatch)
out=$base/analysis/zoom_spin_faces_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
mkdir full cut
ln -s "$base/runs/peak_reference_epoch_1781089" full/q
ln -s "$base/runs/peak_reference_epoch_1781202" full/l
ln -s "$base/runs/peak_reference_newton_1790987" full/n
show results/peak_zoom_sites_1774962/catalog.tsv >catalog.tsv
show results/peak_short_law_1794887/inputs.sha256 |grep -E '  (full/|/gpfs/|catalog.tsv$)' >source.sha256
sha256sum --strict --status -c source.sha256
for g in g434 g451 g470;do
    show results/zoom_gas_origins_1803870/$g/origins.csv.gz >"$g.csv.gz"
done
show results/zoom_inner_spin_1805225/inputs.sha256 |grep '  g[0-9]*.csv.gz$' |sha256sum --strict --status -c -
for b in q n;do
    ln -s "$base/runs/peak_short_1794801_${b}_epoch" "cut/$b"
    cmp "full/$b/effective.nml" "cut/$b/effective.nml"
    cmp "full/$b/ramses_final3d" "cut/$b/ramses_final3d"
    for t in full cut;do
        (cd "$t/$b"
         file=artifacts.sha256
         if [[ $t == cut ]];then file=products.sha256;fi
         grep -E '  (output_00001/data_00001.h5|summary.json|rank_0.log|output_00001/info_00001.txt)$' "$file" >"$out/$t-$b.sha256"
         grep -E '  ic8/ic_(deltab|velb[xyz])$' inputs.sha256 >>"$out/$t-$b.sha256"
         test "$(wc -l <"$out/$t-$b.sha256")" = 8
         sha256sum --strict --status -c "$out/$t-$b.sha256")
    done
done
for t in full cut;do
    cmp "$t/n/effective.nml" <(sed 's/^ use_mond=.true.$/ use_mond=.false./' "$t/q/effective.nml")
    cmp "$t/n/ramses_final3d" "$t/q/ramses_final3d"
done
for f in zoom_spin_faces zoom_spin_torque zoom_spin_evolved peak_l13_matter lcdm_g434_music_replay rar_zoom_source ramses_snapshot_units lcdm_g205_spatial_refinement_z49 analyze_qumond_spherical_reference lcdm_g434_trace_density; do
    show "tools/$f.py" >"$f.py"
done
ref=zoom_spin_evolved_1805341
ln -s "$base/analysis/$ref/sites.npz" .
show "results/$ref/artifacts.sha256" |grep '  sites.npz$' >reference.sha256
sha256sum --strict --status -c reference.sha256
build=$base/builds/peak_qfixed_1780430
lib=$base/builds/paired_fft_1760792
test "$(df -B1 --output=avail .|tail -1)" -gt 4294967296
cmp "$build/ramses_final3d" full/q/ramses_final3d
(cd "$build";grep -Fxq Q_FIXED_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd "$lib";grep -E '/(umuscl.kjhan|godunov_utils.kjhan|amr_parameters.jaehyun|hydro_parameters[^/]*)\.o$' inherited.sha256 |sha256sum --strict --status -c -)
ref=zoom_spin_torque_1805378
ln -s "$base/analysis/$ref/rates.npz" .
show "results/$ref/artifacts.sha256" |grep '  rates.npz$' >>reference.sha256
sha256sum --strict --status -c reference.sha256
show tools/zoom_spin_faces.f90 >probe.f90
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
ulimit -s unlimited
ulimit -c 0
export OMP_STACKSIZE=128M
mpiifx --version >compiler.txt
cmp compiler.txt "$build/compiler.txt"
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB - "$build" "$lib" <<'PY' >compile.log 2>&1
from pathlib import Path
import shlex,sys,subprocess
build,lib=map(Path,sys.argv[1:])
src=lib/"source/bin"
cmd=["mpiifx","-qopenmp","-check","bounds","-traceback","-I"+str(src),"-c","probe.f90","-o","probe.o"]
print(shlex.join(cmd),flush=True)
subprocess.run(cmd,check=True)
link=shlex.split((build/"build.log").read_text().splitlines()[-1])
assert link[0]=="mpiifx" and link.count(str(src/"ramses.o"))==1 and link.count("ramses_final3d")==1
link[link.index(str(src/"ramses.o"))]="probe.o"
link[link.index("ramses_final3d")]="probe"
link=[str(build/x) if x.endswith(".o") and x!="probe.o" and not x.startswith("/") else x for x in link]
print(shlex.join(link),flush=True)
subprocess.run(link,check=True)
with open("linked.sha256","w") as f:
    subprocess.run(["sha256sum",*[x for x in link if x.endswith(".o")]],stdout=f,check=True)
PY
sha256sum reference.sha256 *.py *.tsv *.csv.gz *-*.sha256 source.sha256 probe.f90 probe linked.sha256 "$build"/{artifacts.sha256,build.log} >inputs.sha256
"$py" -IsB zoom_spin_faces.py >summary.txt
sha256sum --strict --status -c inputs.sha256 source.sha256 reference.sha256
sha256sum inputs.sha256 job.sbatch revision.txt face.csv summary.txt compiler.txt compile.log linked.sha256 >artifacts.sha256
echo ZOOM_SPIN_FACES_VERIFIED >COMPLETE
