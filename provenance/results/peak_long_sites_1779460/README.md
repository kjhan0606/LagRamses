# Newtonian response to reversing the long waves

Grammar 1779460 used 566652eb to measure the original and reversed
fields at the same fixed sites. The original pair uses 1774584 with
the full spectrum and 1778487 with only long modes. Both reversed
arrays reproduce [1778534](../peak_long_sites_1778534/) exactly. That
record defines the filter and score. The full runs keep the initial
short modes unchanged while reversing the long modes.

At 8192 random sites, the Newtonian long-only score is 0.000725 with
the original sign and 0.000860 with the opposite sign. The long-only
RMS reaches 2.46% and 2.43% of the respective full RMS. The half
difference between the two full responses has RMS 6.49e−7, compared
with 6.32e−5 for the half sum. The score for the half difference is
−0.0669. The small denominator makes this score sensitive to errors.

These four runs use Newtonian baryon gravity without CDM. The script
compares each initial field, binary and gravity switch with its QUMOND
counterpart. For the original long-only case this check uses the input
of 1777187, which failed during evolution. It does not validate the
later QUMOND replay. No conclusions about that replay follow here.
