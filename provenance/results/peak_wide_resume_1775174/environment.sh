module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
while IFS= read -r flag; do unset "$flag"; done < <(compgen -e RAR_ || true)
python=/home/kjhan/miniconda3/bin/python
if [[ "$model" != newton ]]; then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01
fi
if [[ "$model" == stellar || "$model" == adaptive || "$model" == zoom-tracer ]]; then
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05
    export RAR_COOLING_FRW_INTEGRAL=1 PHASE0_STELLAR_ENRICHMENT=1 RAR_AGN_COMMIT_LEDGER=1
    export RAR_SINK_ACCRETION_LEDGER=1
    export PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
fi
if [[ "$model" == adaptive || "$model" == zoom-tracer ]]; then
    export RAR_QUMOND_COMPOSITE_REGRID=1
fi
if [[ "$model" == zoom-tracer ]]; then
    export RAR_QUMOND_ZOOM_TRACER=1
fi
