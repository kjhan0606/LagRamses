# DDO 154 LLF jobs and duplicate submission

On 17 December 2026 two independent work streams submitted the same
20 Myr QUMOND disc experiment from seed `1766999`. Job `1768531`
started first using runner revision `852880df`. The paired array
`1768536` used runner revision `d513a613` and submitted both NFW and
QUMOND runs with the same LLF flux. To avoid a duplicate QUMOND run,
the submitting operator canceled only job `1768531` after about
82 seconds. Its run directory was not removed. Both elements of the
paired array remained running at the time of this record.

The live effective inputs are
`/gpfs/kjhan/RAR_QUMOND/runs/ddo154_live_disc_response_1768536_0/effective.nml`
and
`/gpfs/kjhan/RAR_QUMOND/runs/ddo154_live_disc_response_1768536_1/effective.nml`.
Element 0 is the NFW control and element 1 is QUMOND. Both use a
256-cubed fixed grid, LLF with zero slope, no pressure fix, and the
same 20 Myr output time. Both prescribe `noutput=1`, `aout=1.1`,
`tout=0.163056015142840627`, `foutput=fbackup=1000000000`, and no
backups. Each final snapshot is estimated at 3.6–4.0 GiB, with an
8 GiB cap. The available space reported at launch was
190267101544448 bytes. Each job requests four CPU cores, 24 GiB,
and at most six hours on Grammar.

The calculation is an isolated adiabatic gas-disc test. Cooling,
star formation, AGN, dust, and radiative transfer are disabled.
The preliminary 2.54 Myr QUMOND gate `1768415` has positive density
and internal energy across the stored mesh. That gate does not prove
positivity or convergence at 20 Myr. The final raw states and force
checks must pass before comparing the ring tables. No resolved
cosmological galaxy or observed RAR detection follows from these runs.
