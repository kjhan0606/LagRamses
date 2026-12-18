# Early check of two uniform QUMOND integrations

Grammar 1774903 compared seven completed steps of 1774871 with fourteen
half steps of 1774873 at seven common expansion factors. The executable,
IC and stellar input digests match. Both series reproduce their respective
pre-retry reference rms forces and gas energies exactly at log precision.
At a = 0.0101334569723927, the fractional changes (half/full minus one)
are +1.0812e-7 for rms force and -1.1066e-5 for gas energy.

The original failures occurred at steps 311 and 621. This early comparison
does not test recovery or local accuracy. No galaxy rotation curves follow
from these global diagnostics. Run `sha256sum -c artifacts.sha256` here.
The captured log prefixes for inputs.sha256 are in
/gpfs/kjhan/RAR_QUMOND/analysis/peak_retry_pair_1774903.
