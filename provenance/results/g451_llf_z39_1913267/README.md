# G451 Lambda CDM reaches redshift 39 with LLF

Grammar job 1913267 completed at 07:22:40 KST on 2 January 2027.
The [writer](job.sbatch) restarted from the verified step 772 of
1804836 and reached step 1020 at a = 0.025. The 32 ranks used
5 h 15 min 24 s of wall time. The [checkpoint](checkpoint.sha256)
contains 16,985,244,536 bytes of HDF5 data. It has 52,521,337
leaf cells, 51,043,042 CDM particles, no stars and no sinks.
The peak hydrogen density in tagged gas was 0.03867 cm⁻³.

The [early audit](../g451_llf_onset_1913267/audit.py) now covers
all 248 updates. The [final audit](audit.json) has the same digests
as all 32 complete rank logs. No warning of negative internal energy
appeared after synchronization. The 1,420 cooling records cover
the reported leaf counts on all levels at every step. No nonfinite
cooling cell was reported. The maximum relative departures from the
incoming mass were 3.50 × 10⁻¹⁴ for all gas and 5.19 × 10⁻¹⁴
for tagged gas. The independent mass measurement by job 1923299
gave a byte-identical summary.

The earlier HLLC trajectory from the same checkpoint remains
excluded. Passing the thermal and mass checks with LLF cannot establish
convergence of the hydrodynamic solution or a stellar rotation curve.

Check the [summary](summary.json) and log coverage with
`sha256sum --strict -c artifacts.sha256` and `python3 -IsB verify.py`.
The original output and full logs are in
`/gpfs/kjhan/RAR_QUMOND/runs/g451_z39_l_1913267`.
