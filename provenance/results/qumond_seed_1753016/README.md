# One preloaded BH in cosmological QUMOND

Grammar build 1753006, pair 1753016 and independent log check 1753036 completed. The original attempt 1752986 stopped on stale descendant lists. The repeat used the root split and kept the full particle coverage check. Input and log manifests were verified. See effective_namelist_paths.txt for the staged paths. No dumps or backups were written.

Both fixed L3–5 runs begin at a=0.8 with the same synthetic GRAFIC field patterns as 1752604, a baryon-only Lambda background, no external field, one added seed of mass 1e-8 in code units, and no new sinks. The seed is external to the gas budget. The finite 16 Mpc box and the sampler radius of 0.15625 box describe a numerical coupling test. The two namelists differ only in sink_AGN. Original thermal evolution uses the integrated FRW clock. Stellar channels are enabled but neither case recorded a stellar birth. Dust and radiation transport are disabled.

The first pre-feedback inventories and all first-step donor events matched exactly. At a=0.8000327723 the off case deposited zero heat and the on case deposited 5.40329e49 erg before cooling. Radiated energy was 3.99690e50 erg in both. The 13.52 percent ratio follows the implemented retained-mass convention and legacy light speed. The largest absolute BH gravity deposit discrepancy was 9.93e-24 code mass. Donor-level checks matter since the gross accepted mass per step is below 1e-16 of the box mass. The endpoint clock estimate differed from the tabulated stellar proper interval by -0.0286 and -0.0204 percent. See audit/summary.json.

This two-step control does not measure galaxy-scale quenching, simultaneous stellar feedback, evolving mesh convergence, or discrimination between LCDM and QUMOND in the RAR.
