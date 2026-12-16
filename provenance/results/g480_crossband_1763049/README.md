# Coarse trace response across two zoom depths

Grammar 1763049 at 240bce54 compares [L11](../g480_ic_1758457/README.md) and [L12](../g480_l12_1758504/README.md) one-fluid starts at z = 49. The same L8 noise and the same 2,930 site coordinates are required. Higher levels share correlated but imperfectly matched structure. The [test](../../tools/g480_crossband.py) repeats the [L11 filtered trace ratios](../g480_traceband_1763044/README.md) before comparing both starts.

In [trace.csv](trace.csv), density denotes the L8 total-matter contrast. Divergence denotes minus the spectral divergence of the displacement. Residual subtracts the uniform fourth-order response applied to density from that divergence. For each field the change is the RMS of the difference divided by L11 RMS. Cosine is the normalized dot product without mean subtraction. Discrepancy columns give the residual norm divided by the divergence norm within each realization. They repeat across the three rows of a shell.

In the shortest-wave shell (96 ≤ mode radius < 128), the discrepancy changes from 0.5138 to 0.5099. The density changes by 1.29 percent and the displacement divergence by 6.00 percent. The residual cosine is 0.9932 between the two realizations. This persistence cautions against treating the discrepancy with a uniform-grid prediction as a resolution difference. At 64–96 the density and divergence change by 0.624 and 1.03 percent respectively. Neither test assesses circular acceleration on the finest active mesh.

Verify with `sha256sum -c artifacts.sha256`.
