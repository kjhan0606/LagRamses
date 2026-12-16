#!/bin/bash
#SBATCH --job-name=rar-g480-fluid12
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=448G
#SBATCH --time=07:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_fluid12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_fluid12_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_fluid12.sbatch")
free=$(df -B1 --output=avail "$ic" | tail -1)
test "$free" -gt $((160*1024**3))
z=99
root=$ic/g480_fluid12_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir work
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Group 480 z$z L8-12 two-fluid MUSIC only. No simulation dumps or backups. Budget 80 GiB. free_bytes=$free config=$root/work/music.conf" > storage.txt
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
py=/home/kjhan/miniconda3/bin/python
map=$base/analysis/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy
music=/home/kjhan/BackUP/rar/build/lagmusic_qumond_cpu_20261103/MUSIC
low=$ic/dmo_g480_l12_1758504
ref=provenance/results
old=$ref/g480_l12_1758504
tools=provenance/tools
git -C "$repo" archive "$rev" "$tools"/{g480_fluid,g480_displaced,g480_rawfloor,lcdm_g434_trace_density,lcdm_g434_displaced}.py "$old"/{work/music.conf,forecast.json,inputs.sha256,artifacts.sha256} "$ref/ngc1744_regions_1758353" "$ref/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat" | tar -xf -
(cd "$ref/ngc1744_regions_1758353"; sha256sum -c --status artifacts.sha256)
cmp "$old/artifacts.sha256" "$low/artifacts.sha256"
cmp "$old/inputs.sha256" "$low/inputs.sha256"
grep -Fxq G480_DMO_IC_VERIFIED "$low/COMPLETE"
(cd "$low"; sha256sum -c --status inputs.sha256; grep '  ics/level_.../ic_refmap$' artifacts.sha256 | sha256sum -c --status)
grep '  work/wnoise_' "$old/artifacts.sha256" > noise.sha256
test "$(wc -l < noise.sha256)" -eq 5
test -f "$base/runs/g480_hread_1762979/COMPLETE"
grep -Fxq G480_HREAD_ONLY "$base/runs/g480_hread_1762979/COMPLETE"
grep -Fq '"total_leaf_added_mass_msun": 0.0,' "$base/runs/g480_hread_1762979/reader.json"
cp "$low/points.txt" .
cp "$ref/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat" .
cp "$music" MUSIC
cat > parents.sha256 <<END
687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415  MUSIC
c0de6ba260c2d693eaa60d765d6a285a8db9883669ac41afe8287c386ab77ae4  $map
2382c3c8a00d8302f06e23db2b108f3218bfd8d8dda2fb61c4d355621e0c3e8f  transfer_z49.dat
END
if [[ $z == 99 ]]; then
    cp "$ic/lcdm_g434_enclosing_z99_1746560/200/transfer_z99.dat" .
    echo 'fe6282a9c192146ce1dcea1fe8f682c5b1b325b0eacf27ceccc8e509242cb6b3  transfer_z99.dat' >> parents.sha256
fi
sha256sum "$low"/{inputs,artifacts}.sha256 "$base/runs/g480_hread_1762979"/{artifacts.sha256,reader.json} >> parents.sha256
sha256sum -c --status parents.sha256
env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_fluid.py" prepare12 >> storage.txt
grep -Fxq "zstart = $z" work/music.conf
grep -Fxq "transfer_file = ../transfer_z$z.dat" work/music.conf
grep -Fxq 'restart = yes' work/music.conf
grep -Fxq 'levelmax = 12' work/music.conf
cat storage.txt work/music.conf
if [[ ${2:-} == test ]]; then
    sha256sum revision.txt job.sbatch storage.txt parents.sha256 noise.sha256 points.txt work/music.conf > artifacts.sha256
    echo G480_FLUID12_DECK > COMPLETE
    exit 0
fi
test "$SLURM_MEM_PER_NODE" -ge 458752
test "$#" -eq 2
[[ $2 =~ ^[0-9]+$ ]]
deck=$ic/g480_fluid12_$2
grep -Fxq G480_FLUID12_DECK "$deck/COMPLETE"
(cd "$deck"; sha256sum -c --status artifacts.sha256)
cmp "$deck/work/music.conf" work/music.conf
cmp "$deck/revision.txt" revision.txt
sha256sum "$deck/artifacts.sha256" >> parents.sha256
for name in work/wnoise_00{08,09,10,11,12}.bin; do
    cp --reflink=auto "$low/$name" "$name"
    chmod a-w "$name"
done
sha256sum -c --status noise.sha256
sha256sum work/music.conf points.txt storage.txt job.sbatch revision.txt parents.sha256 > inputs.sha256
(cd work; srun --mpi=pmi2 --cpu-bind=cores ../MUSIC music.conf > ../music.log 2>&1)
grep -Fq 'Done!' music.log
for species in CDM baryon; do
    test "$(grep -Fc "Writing $species velocities" work/music.conf_log.txt)" -eq 3
done
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log; then touch FAILED; exit 1; fi
fields=(ics/level_*/ic_*)
test "${#fields[@]}" -eq 60
sha256sum -c --status noise.sha256
env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_fluid.py" verify12 "$low" "$map"
env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_rawfloor.py" .
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 noise.sha256 music.log work/music.conf_log.txt audit.json displaced.json by_parent.csv density_status.txt summary.csv ics/level_*/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G480_FLUID_IC_AUDITED > COMPLETE
