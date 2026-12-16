# Group 480 proximity replay from the terminal catalogue

Grammar 1761837 at 24f11c4e completed in 5 min 15 s. The [reader](../../tools/g480_buffer.py) decodes the [five-column terminal output](../g480_position_1761742/README.md), checks every ID and compares counts by initial mass and current mesh level to the two-step census. With the same [verified tag mapping](../g480_sites_1761087/README.md), the resulting [distance and radial mass statistics](buffer.csv) reproduce the [nine-column results](../g480_buffer_1761414/buffer.csv) byte for byte. Both use the continuous branch. This validates the decoding and analysis path at step two.

The [80-step job](../../tools/g480_reach.sbatch) 1761839 requires success of both this test and 1760858. It starts from the L11 initial conditions at z = 49, using the L17 adaptive ceiling, eight ranks and the position executable from 1761729. It compares the initial particle signature and first 64 mass censuses with 1760858. Only the last census writes particle positions. The expected directory is /gpfs/kjhan/RAR_QUMOND/runs/g480_reach_1761839. No result for step 80 is inferred here. Distances refer to parent-selected labels and do not establish halo membership at late times.

Verify retained files with `sha256sum -c artifacts.sha256`.
