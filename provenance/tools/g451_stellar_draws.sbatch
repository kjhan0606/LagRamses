#!/bin/bash
#SBATCH --job-name=rar-g451-stellar-draws
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_draws_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_draws_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
runner=provenance/tools/g451_stellar_draws.sbatch
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 2 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(git -C "$repo" show "$rev:$runner")
free=$(df -B1 --output=avail "$base" | tail -1)
((free > 1024**3))
out="$base/analysis/g451_stellar_draws_$SLURM_JOB_ID"
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
mpiifx --version >compiler.txt
echo "$rev" >revision.txt
echo "Native star sampling routine only, no time evolution or RAMSES namelist. Zero dumps and backups. Free bytes $free." >policy.txt
files=("$runner" provenance/tools/{g451_stellar_draws.f90,g451_stellar_draws.py,test_g451_stellar_seed.f90}
       patch/lagRamses/{star_formation.kjhan.f90,rar_stellar_seed.inc,amr_index.h} patch/cuRamses/random.f90)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
sha256sum "${files[@]}" revision.txt compiler.txt policy.txt >source.sha256
patch=patch/lagRamses
cp "$patch/rar_stellar_seed.inc" seed.f90
mpiifx -O3 seed.f90 provenance/tools/test_g451_stellar_seed.f90 -o known
./known >known.txt
grep -Fxq G451_PHILOX_KNOWN_ANSWERS_PASS known.txt
l=$base/builds/g451_capped_reader_l_1911552
q=$base/analysis/g451_birth_sync_1916390
cat >parents.sha256 <<EOF
73e0dc7b3f65d24ee050a442def3dab098040af3692e541ba60ed560b872fb72  $l/unchanged.sha256
8fcce8df159eb0f262895a1da6c0a8578e07ad5b2f5459a0b3428f64e058afda  $l/binary.sha256
71218bc98d2fa10d43699d5270702e182d93447f52f2bf5729e94f2354dc97bc  $q/unchanged_objects.sha256
20b7828f3bcee5c8607713f48d3965179d733835d833efc4ec6f2aca9dce9fb5  $q/candidate.sha256
68cb32dbbec0f8b112d17df1811b3c743c9add30d9ac3432cedf1b8f05a33791  $l/link.txt
68cb32dbbec0f8b112d17df1811b3c743c9add30d9ac3432cedf1b8f05a33791  $q/link.txt
EOF
sha256sum --strict -c parents.sha256
(cd "$l"; sha256sum --strict --status -c unchanged.sha256 binary.sha256)
(cd "$q"; sha256sum --strict --status -c candidate.sha256)
(cd "$q/source/bin"; sha256sum --strict --status -c "$q/unchanged_objects.sha256")
link_draws() {
    local model=$1 variant=$2 objs=$3 arg
    local -a spec link
    read -ra spec <"$objs/link.txt"
    link=()
    for arg in "${spec[@]}"; do
        case "$arg" in
            ramses.o) link+=(g451_stellar_draws.o) ;;
            star_formation.kjhan.o)
                if [[ "$variant" == legacy ]]; then
                    link+=("$objs/source/bin/$arg")
                else
                    link+=(star_formation.kjhan.o)
                fi ;;
            *.o) link+=("$objs/source/bin/$arg") ;;
            ramses_final3d) link+=("${model}_${variant}") ;;
            *) link+=("$arg") ;;
        esac
    done
    printf '%q ' "${link[@]}" >"${model}_${variant}.link"
    "${link[@]}"
}

for model in l q; do
    objs=${!model}
    if [[ $model == l ]]; then
        n=18; flags=(-DRAR_POPIII_L_MPI); parent=1791971
    else
        n=19; flags=(-DRAR_POPIII_Q_MPI -DQUMOND_CHEB8); parent=1793072
    fi
    src=$base/builds/peak_morton_$parent/source
    cmp "$objs/compiler.txt" compiler.txt
    cmp "$src/patch/cuRamses/random.f90" patch/cuRamses/random.f90
    cmp "$src/patch/lagRamses/amr_index.h" "$patch/amr_index.h"
    cmp "$src/patch/lagRamses/star_formation.kjhan.f90" \
        <(git -C "$repo" show 419a1dfde6d0476672a2184cfe9ce81c84bd3575^:patch/lagRamses/star_formation.kjhan.f90)
    for obj in random.o star_formation.kjhan.o; do cmp "$src/bin/$obj" "$objs/source/bin/$obj"; done
    mkdir "$model"
    (
        cd "$model"
        mpiifx -qopenmp -fpp -I"$objs/source/bin" -I"../$patch" -O3 -DNVECTOR=32 -DNDIM=3 -DNPRE=8 \
            -DNENER=0 -DNVAR="$n" -DSOLVER=hydro -DLONGINT -DQUADHILBERT -DOUTPUT_PARTICLE_POTENTIAL \
            -DMORTON128 -DHDF5 -I/home/kjhan/local/hdf5/include -DUSE_FFTW -I/home/kjhan/local/include \
            -DRAR_POPIII "${flags[@]}" -DPHASE0_STELLAR_ENRICHMENT -DRAR_SF_PHILOX \
            -c "../$patch/star_formation.kjhan.f90" -o star_formation.kjhan.o
        mpiifx -qopenmp -I"$objs/source/bin" -O2 -check bounds -c ../provenance/tools/g451_stellar_draws.f90
        for variant in legacy philox; do
            link_draws "$model" "$variant" "$objs"
        done
    ) >"$model.build.log" 2>&1
    for variant in legacy philox; do
        for ranks in 1 2; do
            tag=${model}_${variant}_$ranks
            srun --mpi=pmi2 --ntasks="$ranks" --kill-on-bad-exit=1 --cpu-bind=cores --exact \
                "$out/$model/${model}_${variant}" "$out/$tag.bin" >"$tag.log" 2>&1
        done
    done
done
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME /home/kjhan/miniconda3/bin/python -IsB provenance/tools/g451_stellar_draws.py
sha256sum --strict --status -c source.sha256 parents.sha256
sha256sum {l,q}_{legacy,philox}_{1,2}.bin >synthetic.sha256
# Discard only these fixed-state synthetic bit arrays after comparison.
for file in {l,q}_{legacy,philox}_{1,2}.bin; do
    [[ -f "$file" && ! -L "$file" ]]
    unlink "$file"
done
sha256sum revision.txt compiler.txt policy.txt source.sha256 parents.sha256 synthetic.sha256 \
    known.txt draws.json *.log {l,q}/*.link {l,q}/*.o l/l_{legacy,philox} q/q_{legacy,philox} >artifacts.sha256
echo G451_NATIVE_STELLAR_DRAWS_CHECKED >COMPLETE
