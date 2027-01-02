# G451 restart after the group check

[Job 1924531](job.txt) used the same four inputs as [1924511](../g451_qdirect_capture_1924511/).
The [production comparison](promoted-comparison.json) now found identical
IDs and row order. A difference remained in the third velocity component
for one sampling cloud and its black hole, and in three components of the
black hole angular momentum. The largest difference divided by the peak
of the corresponding field was 1.39 × 10⁻¹⁵. The [strict test](failure.txt)
therefore failed. The solver skipped the ordinary singleton update outside
the capture pass. The [next test](../g451_qdirect_capture_1924549/) restores
the production arithmetic for singletons and defers actual captures.
