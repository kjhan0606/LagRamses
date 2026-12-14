# Sourced only by qumond_parent_spectra.sbatch inside the fresh allocation.
ulimit -c 0
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$revision"
test "$(git -C source rev-parse HEAD)" = "$revision"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
source source/provenance/tools/rar_uniform_cpu_build.sh
reader=source/bin/test_grafic_zoom_reader
test ! -e "$reader"
make -C source/bin -j1 "${args[@]}" test_grafic_zoom_reader > make.log 2>&1
test -x "$reader"
ldd "$reader" > libraries.txt
if grep -Fq 'not found' libraries.txt; then exit 1; fi
checks=(source/tests/check_{grafic_zoom_particles,grafic_zoom_reader,paired_gas}.py)
sha256sum "$reader" "${checks[@]}" source/tests/test_grafic_zoom_reader.f90 \
    source/provenance/tools/rar_uniform_cpu_build.sh source/patch/lagRamses/{init_part,init_flow_fine}.f90 > reader.sha256
# Each checker launches a succession of one-rank MPI programs as singletons.
export I_MPI_FABRICS=shm OMP_DYNAMIC=FALSE
unset I_MPI_PMI_LIBRARY PYTHONOPTIMIZE
"$python" -B source/tests/check_grafic_zoom_particles.py "$reader" --paired-lcdm paired/lcdm > particles.log 2>&1
grep -Fq 'PASS paired LCDM: 4544 unique CDM particles' particles.log
"$python" -B source/tests/check_paired_gas.py "$reader" paired > gas.log 2>&1
for branch in lcdm qumond; do grep -Fxq "PASS $branch 4608 gas cells" gas.log; done
sha256sum --quiet -c reader.sha256 paired_inputs.sha256
extra+=(reader.sh reader.sha256 paired_inputs.sha256 build_options.txt make.log modules.txt compiler.txt libraries.txt particles.log gas.log)
