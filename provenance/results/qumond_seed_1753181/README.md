# Dynamic QUMOND with stars and a preloaded BH

Grammar build 1753138, pair 1753181 and analysis 1753188 completed. Both archived effective decks differ only in sink_AGN. The input hashes, run logs and audit payload passed verification. No snapshots or backups were made. This is the dense synthetic stress test from 1753065 at a=0.4 with the same initial leaf and gravity table in each corresponding case. The new serial path uses GRAFIC flags at initialization and gas mass thresholds of 60 and 7.02 times mass_sph on levels 3 and 4 during evolution. The CDM zoom tracer is not used.

The earlier run 1753155 stopped at zero-based step 2 with default independent minmod slopes on conserved variables. Grammar check 1753197 found all 778 original leaves positive and 39 of 939 final leaves with nonpositive internal energy. All 39 were newly interpolated children. The repeat uses piecewise constant conserved states (interpol_type=0, interpol_var=0). This choice affects other hydro interpolations as well. It avoids energy injection and sacrifices spatial accuracy. The default path remains unsafe for this test.

| Step index | New grids | Removed grids | Existing stars | Relative RMS acceleration change |
| --- | --- | --- | --- | --- |
| 0 | 0 | 6 | 0 | 10.12% |
| 1 | 1 | 18 | 1 | 7.09% |
| 2 | 12 | 0 | 2 | 6.39% |

The percentages use the volume-weighted RMS of the acceleration vector difference divided by the pre-remap RMS, with both fields averaged on their common coarsening at the same physical time. The result includes changes in source representation and in the discrete gravity operator. It measures mesh sensitivity in a centrally peaked synthetic box. It does not estimate an observed rotation speed error or the bias of a converged galaxy model.

Local conservation passed for all 18 gas fields. Independent periodic cloud overlaps reproduced the total density and the stellar and physical BH accelerations before and after each change. The largest total mass discrepancy across both cases was 1.56e-15 in code units including radiated mass. Both runs formed eight stellar particles. Primordial heat and AGN heat coincided at steps 5 through 7 in the enabled case, after the last mesh change. Simultaneous heat and topology change within a single step remain untested.

Before interpreting RAR structure, bound these force changes on smooth resolved discs across resolution levels and compare the Newtonian and QUMOND stages separately. A positivity-preserving conservative limiter needs independent verification. No production zoom or precision rotation curve is certified by this experiment.
