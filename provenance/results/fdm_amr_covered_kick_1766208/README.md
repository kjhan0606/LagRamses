# Potential kick on covered base cells in the all-wave FFT

Grammar 1766208 compared native all-wave AMR with a diagnostic
potential kick on the covered base cells that participate in
the next FFT. Both used the same binary from CPU build
1766203 at revision `cb73c486`, the same L6–L7 physical mask
and the same accepted 13 synchronous intervals. Their
initial densities and clocks agree. The native run reproduced
the archived densities within the registered tolerance.
Both reached scale factor 0.0101.

The diagnostic rotates the phase of 4096 covered base cells
per step and leaves the ordinary kick on fine cells in place.
The base FFT Poisson solution provides the potential on
both covered and uncovered cells. The first covered rotation
had RMS 0.003228 rad and the largest pointwise change in
squared amplitude was 3.35e-16. The recorded mass transfers
of the first FFT half drift agreed before the kick. In the
second half drift the signed transfer to exposed child octs
changed from −5.089e-10 to −5.938e-10 code mass units.
The change to interior octs was much smaller, from
−1.33227e-9 to −1.33381e-9. These are measured changes in
the actual fine-cell update, after the corrected covered
phase had entered the second FFT. The absolute global
mass drift was below 2.2e-15 code units in both cases.

| Final acceleration comparison | Fine interior | Fine interface | Coarse interface |
| --- | ---: | ---: | ---: |
| Native AMR versus uniform wave | 7.40329% | 7.51581% | 1.15943% |
| Covered kick versus uniform wave | 7.40315% | 7.51449% | 1.15834% |
| Covered kick versus native AMR | 0.000413% | 0.002891% | 0.002093% |

Each column uses the RMS final acceleration of the
matched uniform 128³ wave reference in the corresponding
region. A covered kick reaches the subsequent FFT and
alters the measured transfer, but its effect on the force
is small compared with the AMR discrepancy in this smooth
fixture. The experiment does not test a separate potential
gauge shift or quantify the missing rotation under a
larger potential. The diagnostic remains disabled by
default. Astra 6.3 reviewed the potential consistency,
stage ordering and same-state first-drift comparison.

Both Slurm jobs reported exit 0. The input and artifact
checksums passed. The experiment wrote four HDF5 dumps
totaling 270284672 bytes and no backups.
[Kick, mass and force diagnostics](kick.json).
