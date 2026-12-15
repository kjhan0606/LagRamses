# AMR acceleration near the newly formed sink

Grammar 1755381, revision 6187103. At each publication the exported total
density was held piecewise constant. The periodic QUMOND reference used
64, 128 and 256 cells per dimension. The direct reference integrates the
uniform field over the same physical cloud. The projected reference first
averages the uniform field within each AMR leaf and then applies the leaf
overlap weights. The field term compares AMR with this projection. The
averaging term compares the projection with direct integration. All three
cloud differences use the direct 256 reference magnitude as denominator.

| Publication | AMR vs direct | Field term | Averaging term | Direct 128 to 256 |
| --- | ---: | ---: | ---: | ---: |
| 6 | 8.49% | 5.66% | 13.19% | 0.132% |
| 11 | 8.40% | 5.77% | 13.23% | 0.130% |
| 16 | 8.26% | 5.86% | 13.20% | 0.128% |

Vector cancellation reduces the total below the averaging term. The sparse
solve on the identical mesh matches the exported field within 1.8e-9 in
relative Euclidean norm. Against the projected 256 reference the volume
weighted RMS difference is 15.78 to 16.15 percent. The 128 to 256 reference
shift is below 0.47 percent. The 472 leaves sharing a face with another
level occupy 26.73 percent of the box, receive about 81 percent of the cloud
weight and account for about 81 percent of integrated squared discrepancy.
This association does not isolate a stencil defect from proximity to a
density peak. Hold the density and cloud fixed while moving the interface
to test that distinction. These synthetic numbers cannot be assigned to
observed galaxy rotation curves.

[Per-level comparisons and acceleration vectors](edges.json).
Group 0 combines levels. The steps share a single trajectory.
