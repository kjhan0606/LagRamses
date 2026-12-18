# Halving the step does not prevent the QUMOND thermal failure

Grammar 1774297 paired all four logs through a = 0.01998046112453448
(z = 49.0489). The same binary, baryon ICs and stellar inputs were used.
The QUMOND runs completed 310 steps of 0.085 and 620 steps of 0.0425.
Both then stopped on a single cell on solver rank 13, with raw thermal
energy densities of −5.233e−14 and −2.122e−14 after transport and sync.
Each value persisted through the cooling diagnostic. The smaller step
log does not identify a unique cell. The attempted end times differ.

At the final common time, halving the step changed the QUMOND rms
force by 3.59e−6 in relative terms. Its ratio to the Newtonian gas
force was 25.1271. The global thermal fraction was about 0.096% in
QUMOND and 10.47% in the Newtonian control. Thermal energy rounding
intervals overlap or touch at all paired times. The upper difference
limit near −1.6e−28 in heat.json is zero within floating-point precision.
Global consistency does not ensure positive local thermal energy.

Both Newtonian gas controls passed the target epoch. Neither includes
CDM. No QUMOND endpoint was available for the paired LCDM calculation
or the cell analysis 1774462. The next isolated test changes the slope
limiter while leaving HLLC, positivity checks and the smaller step intact.
