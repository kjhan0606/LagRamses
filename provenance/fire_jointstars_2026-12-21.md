# A joint constraint from stellar motions in and above the disc

[Experimental design](fire_jointstars_plan_2026-12-21.md) ·
[Vertical recovery](fire_stellar_jeans_2026-12-21.md) ·
[Midplane acceleration and vertical gravity](fire_zforce_2026-12-21.md)

## What does matching the in-plane force remove?

In a given stellar window, let J_R and J_z be the in-plane and
vertical gravitational moments. Both use the same stars and the
same taper. For each Cartesian component i we sum −m B (x_i−C_i) a_i,
where C is the stellar centroid under mass times taper B. We divide
by ΣmB and add the two components in the plane to obtain J_R. Its
value generally differs from the squared circular speed at the
centre of the window.

In Newtonian gravity these moments are additive. Write b for the
baryonic field, d for the native dark field and p for the QUMOND
excess. Set α = J_z(d) / J_R(d). We compute

    D(X) = X_z − J_z(b) − α [X_R − J_R(b)].

For any constant λ, D evaluated on b + λd vanishes. Thus a dark
normalization inferred entirely from the in-plane moment predicts
the vertical moment. For QUMOND the remaining signal is
D(Q) = J_z(p) − α J_R(p). This signal asks how well each halo's
shape matches the QUMOND excess when we allow its amplitude to
change. The factor λ may differ between overlapping windows. We
have not established that a global halo realizes these factors.

The stationary Jeans estimate T replaces each gravitational moment
with a stellar kinetic moment, including the derivatives of B.
D(T) then gives the residual of the simulated stellar tracer relative
to the Newtonian expectation. The same stars contribute to the two
components. Using the actual simulated dark field to compute α gives
us information that observations alone would not provide.

![Joint residual and model difference](results/rar_fire_jsummary_1799643/joint.png)

[PDF](results/rar_fire_jsummary_1799643/joint.pdf) ·
[By host](results/rar_fire_jsummary_1799643/hosts.csv) ·
[Sample and controls](results/rar_fire_jsummary_1799643/sample.csv)

We divide |D(Q)| and |D(T)| by the native vertical moment in each
window and plot their separate medians. The vertical half-width h
is 3 kpc in the main comparison. Asterisks mark MHD+ systems.
The half-gap test compares 2|D(T)| with |D(Q)| in each individual
window before taking counts. It describes sensitivity under these
conditions. It supplies no statistical significance.

## Results for the original velocity frame

| Host | Eligible | Within half the gap | Median error | Median separation | Inferred λ |
|---|---:|---:|---:|---:|---:|
| m11b | 13 | 13 | 34.9% | 122.8% | 1.03 |
| m11c | 13 | 13 | 8.0% | 52.0% | 1.07 |
| m11d | 13 | 13 | 21.7% | 74.3% | 0.65 |
| m11e | 13 | 0 | 67.9% | 27.3% | 2.27 |
| m11h | 13 | 13 | 3.2% | 48.6% | 1.00 |
| m11i | 12 | 9 | 5.6% | 19.3% | 1.22 |
| m11q | 13 | 2 | 13.0% | 1.2% | 0.97 |
| m11v | 13 | 12 | 12.9% | 65.2% | 1.15 |

λ here is the median amplitude inferred from stellar motions in the
plane. The input simulated halo corresponds to λ = 1. All inferred
amplitudes were positive. The sample medians of the eight median
errors and separations are 12.9% and 50.3%. For Core alone they are
17.3% and 37.9%. The QUMOND residual is positive in 99 of 103 windows.
Each sign agrees on the three grids. The four negative values all
belong to m11q. These results apply to mass-weighted stellar windows.
They differ from the circular averages at fixed height.

A total of 75 windows pass the half-gap criterion, including 50 of 77
in Core and 25 of 26 in MHD+. Six hosts pass in a majority of windows.
The radial windows overlap and the simulations use different physics.
The 103 measurements do not constitute 103 independent tests.
Changing the vertical half-width to 2 or 4 kpc gives 64 or 73 passes.
Changing the velocity origin to the stellar bulk leaves 75 passes.
Using the true in-plane moment in place of the kinetic estimate gives
68 passes. Errors in the two kinetic moments can cancel or reinforce
each other. The change in the count does not imply that adding noise
improves the reconstruction.

## Limits of this result

In m11e the median stellar error exceeds twice the median separation.
The residual is closer to zero than to D(Q) in all 13 windows but
passes the half-gap test in none. Its disc orientation also changes by
80 degrees between the two gas apertures. In m11q the native vertical
difference was about 40% before matching the in-plane moment. The
median absolute difference falls to 1.2% here. Accuracy in estimating
the in-plane normalization alone cannot guarantee separation.

The experiment conditions on the native dark force shape. Unknown
flattening, orientation, disequilibrium, tracer selection and
projection can remove this leverage in data. We cannot infer a
preference for ΛCDM from stars that evolved under its gravity. A
test in new galaxies must predict or bound α independently of the
target motions and use observables projected along the line of sight.
This is a simulation diagnostic to carry into the paired zooms.

## Provenance

[Grammar 1799633](tools/rar_fire_jointstars.py) checked the Cartesian
form on a periodic orbit, the original three midplane profiles, the
vertical stellar moments on each mesh and cancellation at three halo
amplitudes. Array indices run from zero in table order. The
[first host](results/rar_fire_jointstars_1799633_0/grids.csv) gives the
component moments. [Grammar 1799643](tools/rar_fire_jsummary.py)
independently recomputed D(T) and D(Q) from the tabulated components.
These jobs postprocessed snapshot 600. No new simulation or observed
rotation curves entered.
