# Thermal energy in the matched gas parents at z = 60.301

Grammar 1774286 compared 230 steps of length 0.085 with 460 steps of length
0.0425. All four runs shared the executable, initial fields and stellar
tables. They had no stars or sinks in the matched interval. The runs used
a uniform 256³ mesh and baryons alone. The Newtonian calculation controls
for the gravity law. A separate calculation with CDM is required for the
cosmological comparison.

At a = 0.01631291572 the total gas energy in the shorter-step QUMOND run
was 4.74058e-10 in code units. The Newtonian value was 1.07077e-11. Both
printed a thermal component of 1.90e-12 with a rounding half-width of
5e-15. Thermal energy therefore accounted for about 0.40% and 17.74%,
respectively. Within each gravity model the printed thermal ranges
overlapped or touched at every matched time. This precision cannot resolve
smaller discrepancies. The volume RMS force ratio changed by 2.33e-6
in relative terms when the time step was halved.

The cooling and heating module added energy in the volume integral at
every completed step. Its cumulative contribution in QUMOND changed from
+2.35430e-13 to +2.33880e-13 when the step was halved. These sums exclude
gravity and transport. They cannot establish the local sign of cooling
or the cause of the subsequent negative energy. The diagnostic excerpt
includes the later failure from the original QUMOND log, outside this
common interval. This result precedes the sustained minimum at step 260.

The columns named net_cooling in heat.tsv record the cumulative signed
energy change across the module. A positive value denotes a net gain.
