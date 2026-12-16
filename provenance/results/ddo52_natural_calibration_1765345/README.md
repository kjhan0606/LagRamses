# DDO 52 natural-weighting calibration before held-out scoring

Grammar job 1765345 completed after reading only the 19 calibration
realizations of the frozen 55-seed campaign. The four injections use
the same 19 distinct noise seeds with zero fit failures. All output
manifests verified. The first scoring attempt, 1765344, used a CLI
without the calibration-only switch and did not compute bands.

The fixed pressure-corrected full-ring bend uses 36, 72, and
108 arcsec. The nominal 90 percent calibration bands use the 18th
ranked absolute recovery error of each 19-seed injection.
Ranges in dex are QUMOND [-0.115254, 0.027689], NFW plus baryons
[-0.037370, 0.057630], local vector [-0.069595, 0.021714], and
smooth force [-0.050484, 0.050484].

The union of the three control bands covers the QUMOND band except
from -0.115254 (inclusive) to -0.069595 (exclusive). The injected
QUMOND bend of -0.043783 dex falls inside the QUMOND, local-vector,
and smooth-null bands. The exclusive subinterval is a region in
measurement space. Calibration alone gives no frequency for its
occupation and no false-positive or recovery rate. The 36
preassigned test seeds and the registered full and sector scorer
remain unchanged.

## Astra 6.3 pre-unblinding referee assessment

Astra 6.3 reviewed Paper I revision `327960a` and this calibration
before access to the held-out realizations. An exactly recovered
QUMOND input would be compatible with three bands. QUMOND-only calls
occur on the negative recovery tail, so their frequency alone cannot
establish recovery of the physical bend. Repeated recovery of the
location and sign with a fixed window, bidirectional discrimination
against each control, and few abstentions would strengthen the case.
Persistent ambiguity or control false calls would instead quantify a
limit of the reduction. In either case DDO 52 remains a pilot for the
adopted brightness, beam, velocity, and noise prescription.

The joint four-band result supplements the pairwise tests. The union
of false QUMOND calls is counted once per held-out noise seed, since
all three controls share that seed. Report the per-control frequencies
and the union including incomplete controls alongside that rate.
An observed zero out of 36 would give a pointwise two-sided exact
95 per cent upper limit of about 9.7 per cent conditional on these
fixed bands. The review changed neither the decision rules nor the
frozen seed assignments.
