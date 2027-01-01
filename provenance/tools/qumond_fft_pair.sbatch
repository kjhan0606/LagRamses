#!/bin/bash
#SBATCH --job-name=rar-qumond-fft-pair
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_fft_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_fft_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_fft_pair.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

input=$base/runs/paired_wave_cooling_1762360_1
(cd "$input"
 grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE
 awk '$2=="full/run/entropy.bin" || $2=="full/audit.json" {print; ++count}
      END {if (count!=2) exit 1}' full/artifacts.sha256 | sha256sum --strict --status -c -)
available=$(df -B1 --output=avail "$base" | tail -1)
(( available > 2*1024**3 ))
out=$base/analysis/qumond_fft_pair_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf 'Frozen 290816-leaf AMR solver comparison. No integration, snapshots or backups. Temporary budget 2 GiB. Free bytes %s.\n' "$available" >storage.txt
git -C "$repo" archive "$rev" -- patch/lagRamses/{qumond_composite.f90,amr_index.h} \
    amr/mpi_mod.f90 tests/{qumond_mpi_fixture,qumond_mpi_stub}.f90 \
    provenance/tools/{qumond_mpi,paired_composite}.py | tar xf -
mkdir native
ln -s "$input/full/run/entropy.bin" native/entropy.bin
cp "$input/full/audit.json" native/
sha256sum "$input/full/artifacts.sha256" >parents.sha256
sha256sum job.sbatch revision.txt storage.txt parents.sha256 amr/* patch/lagRamses/* tests/* \
    provenance/tools/* native/* >inputs.sha256

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export RAR_QUMOND_GMRES_PROFILE=1
unset PYTHONPATH PYTHONOPTIMIZE
mpiifx --version >compiler.txt
mpiifx -fpp -O3 -DUSE_FFTW -DNPRE=8 -DQUMOND_CHEB8 -Ipatch/lagRamses -I/home/kjhan/local/include \
    amr/mpi_mod.f90 tests/qumond_mpi_stub.f90 patch/lagRamses/qumond_composite.f90 \
    tests/qumond_mpi_fixture.f90 -L/home/kjhan/local/lib -lfftw3_mpi -lfftw3 -lm -o freeze
python=/home/kjhan/miniconda3/bin/python
"$python" -Bs provenance/tools/qumond_mpi.py solve-prepare >geometry.txt

for layout in serial distributed sparse; do
    case $layout in
        serial) ranks=1; export RAR_QUMOND_MPI_FFT=0 RAR_QUMOND_SPARSE_FFT=0 ;;
        distributed) ranks=4; export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_SPARSE_FFT=0 ;;
        sparse) ranks=4; export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_SPARSE_FFT=1 ;;
    esac
    for repeat in 1 2; do
        methods=(separate shared)
        if [[ $repeat == 2 ]]; then methods=(shared separate); fi
        for method in "${methods[@]}"; do
            result=$layout-$repeat-$method
            mkdir "$result"
            (
                cd "$result"
                ln -s ../gas64."$ranks".*.bin .
                srun --ntasks="$ranks" --cpu-bind=cores --mpi=pmi2 --kill-on-bad-exit=1 \
                    --output=rank_%t.log --error=rank_%t.log ../freeze gas64 "$method-fft"
            )
        done
    done
done
"$python" -Bs - <<'PY' >result.json
import json
from pathlib import Path
import re

result = {}
for layout, ranks in (("serial", 1), ("distributed", 4), ("sparse", 4)):
    rows = []
    for repeat in (1, 2):
        timings = {}
        for method, wanted in (("separate", 2), ("shared", 1)):
            directory = Path(f"{layout}-{repeat}-{method}")
            values = []
            setups = []
            for rank in range(ranks):
                metrics = json.loads((directory / f"gas64.{ranks}.{rank}.metrics").read_text())
                assert all(0. <= metrics[key] <= 1.e-9 for key in ("residual_newton", "residual_qumond")), metrics
                values.append(metrics)
                text = (directory / f"rank_{rank}.log").read_text()
                records = re.findall(r"^RAR_QUMOND_FFT_SETUP_V1\s+\d+\s+(\S+)$", text, re.MULTILINE)
                assert len(records) == wanted, (layout, method, records)
                setups.append(sum(map(float, records)))
            timings[method] = dict(seconds=max(row["seconds"] for row in values),
                                   fft_setup_seconds=max(setups), fft_setups_per_rank=wanted)
        baseline, optimized = (Path(f"{layout}-{repeat}-{m}") for m in ("separate", "shared"))
        for rank in range(ranks):
            filename = f"gas64.{ranks}.{rank}.out"
            if (baseline / filename).read_bytes() != (optimized / filename).read_bytes():
                raise ValueError(f"Native fields changed on {layout} rank {rank}")
        for marker in ("True residual and iterations",):
            observed = [[line.split()[-2:] for line in (arm / "rank_0.log").read_text().splitlines()
                         if marker in line] for arm in (baseline, optimized)]
            assert observed[0] == observed[1] and len(observed[0]) == 2, observed
        rows.append(dict(timings=timings, residuals_and_iterations=observed[0], bitwise_fields=True))
    result[layout] = dict(ranks=ranks, repeats=rows)
print(json.dumps(result, indent=2, allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256 parents.sha256
# These frozen maps and field dumps are generated anew in this job directory.
# Keep their identities and compact measurements after the comparison passes.
files=(gas64.*.bin */gas64.*.out)
test "${#files[@]}" -eq 41
sha256sum "${files[@]}" >temporary_fields.sha256
rm -- "${files[@]}"
sha256sum inputs.sha256 compiler.txt geometry.txt freeze result.json temporary_fields.sha256 \
    */rank_*.log */*.metrics >artifacts.sha256
echo QUMOND_FFT_PAIR_VERIFIED >COMPLETE
