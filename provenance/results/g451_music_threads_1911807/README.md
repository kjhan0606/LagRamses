# Full G451 L12 replay with four OpenMP threads

Grammar 1911807 used the executable and effective inputs from the
original one-thread G451 L12 pair (1801685). The ΛCDM generation took
8 min 46 s and the QUMOND generation took 4 min 19 s. The original runs
took 31 min 02 s and 14 min 36 s. These timings cover the generator,
before field comparison.

The refinement masks were identical and the largest relative L2 change
in the white noise was 6.11 × 10⁻¹⁶. The QUMOND baryon y-velocity
at L8 changed by 4.91 × 10⁻⁴ in relative L2. The ΛCDM CDM
y-displacement at L8 changed by 4.16 × 10⁻⁴. Both are above the
replay tolerance of 5 × 10⁻⁷. The generator completed in both models
and the parity check failed. The existing L13 production submission uses
the original validated configuration.

The [smaller solver replay](../g451_music_stencil_1911964/) checked
the same-colour updates in the high-order Poisson smoother. The
comparison table and Slurm receipt here record the full-geometry
discrepancy. The cleanup manifest covers the temporary GRAFIC and noise
copies that this replay generated.
