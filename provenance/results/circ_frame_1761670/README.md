# Uniform acceleration freedom in the Circinus radial window

Grammar 1761670 at 6eff05ee keeps the [stellar sector reconstructions](../circ_odd_1761639/README.md), [gas maps](../lvhis_ring_1761575/README.md) and the same 17 overlapping triples fixed. No observed velocities enter.

For each opposing pair a,b use the mean m and half difference d. An arbitrary in-plane acceleration u changes d to d + n·u, where n is the unit ray direction. It leaves m unchanged. Minimize the maximum absolute corrected half difference divided by m. The [linear program](../../tools/n13bounds.py) checks the dual optimum and converts the result to dex. A nonpositive mean or an optimum at or above unity admits no strictly positive paired solution. The [driver](../../tools/circ_frame.py) tests a known removable offset and a radial inconsistency. It verifies invariance under a further constant shift and recomputes each finite window mismatch directly.

The [trials](trials.csv) list all passing middle radii when allowed a separate offset for each triple. Each triple still requires a uniform vector across three rings and eleven ray pairs per ring. The window column instead requires one vector over the entire set of triples within that reconstruction. Its components ax and ay are in units of 10⁻¹¹ m/s² along the deprojected axes. A free offset is a diagnostic of frame sensitivity. It has no independent physical calibration and cannot qualify a candidate for a velocity test.

In the [summary](summary.csv), any_trial counts labels with at least one passing triple, every_triple allows a separate offset for each triple, common counts triples passing for every label and one_frame requires a single offset throughout the window per label. Each group has 256 correlated sensitivity cases.

## Results

No trial has any passing triple even with independent frame fits. For the full reconstruction the best individual mismatch is 0.05377 dex at 16 sectors and 0.05130 dex at 32. The best window mismatches are 0.14943 and 0.25409 dex. Suppressing central odd light gives individual minima of 0.05561 and 0.05160 dex and window minima of 0.15109 and 0.25523 dex.

Within these fixed maps a uniform frame offset alone cannot recover the matches. The individual minima lie close to 0.05 dex. These tests sample only M/L = 0.5 and 0.7. Foreground treatment and deprojection remain uncertain.

Verify with `sha256sum -c artifacts.sha256`.
