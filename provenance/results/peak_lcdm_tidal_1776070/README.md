# Acceleration test with 28 LCDM steps

The ratio of QUMOND to total LCDM volume RMS acceleration changed
from 0.390292 to 0.389651. The LCDM RMS changed by 0.1645%. Each
comparison used the same QUMOND reference. The native energy checks
passed at steps 27 and 28. The difference from the earlier warm-start
field fell from 16.85% to 2.89%. Job 1776065 checked converted
accelerations as strings even though the two output clocks differ
at relative order 1e-13. Job 1776070 compares physical values at the
clock tolerance of 1e-10 and verifies identical QUMOND input tables.
