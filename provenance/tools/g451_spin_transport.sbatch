#!/bin/bash
#SBATCH --job-name=rar-g451-spin-transport
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_spin_transport_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_spin_transport_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
ulimit -s unlimited
ulimit -c 0
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_STACKSIZE=128M
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
py=/home/kjhan/miniconda3/bin/python
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ "$rev" =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_spin_transport.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_spin_transport_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
free=$(df -PB1 "$base" | awk 'NR==2 {print $4}')
test "$free" -gt 2147483648
echo "G451 frozen transport test at z~49. No RAMSES evolution, snapshots or backups. Temporary patch files under 2 GiB. free_bytes=$free" >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_spin_transport.py test_g451_spin_transport.py peak_sonic_flux.f90 lcdm_g205_spatial_refinement_z49.py ramses_snapshot_units.py; do
    git -C "$repo" show "$rev:provenance/tools/$f" >"$f"
done
pair=$base/analysis/g451_pair_update_1890162
for f in COMPLETE snapshots.txt sources.sha256 report.json; do
    cmp "$pair/$f" <(git -C "$repo" show "$rev:provenance/results/g451_pair_update_1890162/$f")
done
grep -Fxq 'G451_PAIR_VERIFIED step621' "$pair/COMPLETE"
cp "$pair"/{snapshots.txt,sources.sha256,report.json} .
"$py" -sB -m unittest -v test_g451_spin_transport >tests.txt 2>&1
read -r stage left right <snapshots.txt
test "$stage" = step621
mpiifx --version >compiler.txt
for model in l q; do
    if [[ "$model" == l ]]; then
        run=$base/runs/g451_step621_l_1804836
        test "$left" = "$run/output_00004/data_00004.h5"
        build=$base/builds/g451_capped_reader_l_1911552
        pilot=$base/runs/g451_first_l_1914693
        marker=G451_CAPPED_READER_L_BUILD_VERIFIED
        digest=82461fbe32bcca09b2cf56af66791962c61a8ff4403edb8c826e6eba75b01bcb
    else
        run=$base/runs/g451_step621_q_1804835
        test "$right" = "$run/output_00004/data_00004.h5"
        build=$base/builds/g451_l13_initial_q_1914857
        pilot=$base/runs/g451_first_q_1914869
        marker=G451_L13_Q_INITIAL_BALANCE_BUILD_VERIFIED
        digest=925da078689b20b96484f8485ce35b4d3e0a7dca921e090d5c6617d568398ee1
    fi
    grep -Fxq "G451_STEP621_VERIFIED $model" "$run/COMPLETE"
    for f in checkpoint.sha256 summary.json COMPLETE; do
        grep -Fxq "$(sha256sum "$run/$f")" sources.sha256
    done
    (cd "$run"; sha256sum --strict --status -c checkpoint.sha256)
    bin=$build/source/bin
    grep -Fxq "$marker" "$build/COMPLETE"
    (cd "$build"; echo "$digest  artifacts.sha256"|sha256sum --strict --status -c -
     sha256sum --strict --status -c artifacts.sha256 unchanged.sha256 binary.sha256)
    cmp compiler.txt "$build/compiler.txt"
    cmp "$bin/ramses_final3d" "$pilot/ramses_final3d"
    LC_ALL=C grep -aFq RAR_SONIC_SLOPE_V1 "$bin/ramses_final3d"
    LC_ALL=C grep -aFq 'MUSCL: minmod with sound speed velocity slope limit' "$bin/ramses_final3d"
    sha256sum "$run"/{checkpoint.sha256,summary.json,COMPLETE} "$build"/{artifacts.sha256,link.txt,unchanged.sha256,binary.sha256} "$pilot/ramses_final3d" >>parents.sha256
    mpiifx -qopenmp -check bounds -I"$bin" -c peak_sonic_flux.f90 -o "probe_$model.o"
    read -ra link <"$build/link.txt"
    test "${link[0]}" = mpiifx
    for i in "${!link[@]}"; do
        case "${link[i]}" in
            ramses.o) link[i]="probe_$model.o" ;;
            *.o) link[i]="$bin/${link[i]}" ;;
            ramses_final3d) link[i]="probe_$model" ;;
        esac
    done
    printf '%q ' "${link[@]}" >"link_$model.txt"
    "${link[@]}"
    test -x "probe_$model"
done
sha256sum *.py *.f90 job.sbatch revision.txt compiler.txt policy.txt probe_l probe_q link_*.txt snapshots.txt report.json sources.sha256 >inputs.sha256
srun --ntasks=1 --cpus-per-task=1 "$py" -sB g451_spin_transport.py >comparison.json
"$py" -IsB -c 'import json; r=json.load(open("comparison.json")); print(r["coverage"],r["common_radii_kpc"])'
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 parents.sha256 tests.txt comparison.json >artifacts.sha256
echo G451_SPIN_TRANSPORT_VERIFIED >COMPLETE
