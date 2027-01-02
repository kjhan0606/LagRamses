# Rotation curves and the radial acceleration relation in G451

An interval at common proper radii lets us compare two rotation curves.
For the radial acceleration relation (RAR), the independent variable is
the Newtonian acceleration from stars and gas. Two discs can reach the
same baryonic acceleration at different radii. The [original summary](https://github.com/kjhan0606/LagRamses/blob/d7d13fe0556f3064308ebe61ff93b5d6732ad17b/provenance/tools/g451_stellar_watch.py)
reported `no_common_rar_interval` whenever the two radial intervals were
disjoint, even if the measured RARs overlapped.

The [revised summary](../../tools/g451_stellar_watch.py) reports three
decisions. The underlying velocities, forces and interpolated accelerations
are unchanged.

| Field | Requirement for a candidate |
| --- | --- |
| `fixed_radius_status` | Both stellar frames have resolved rotation over the same two adjacent radii. |
| `native_rar_status` | The two declining branches overlap below the reference acceleration on all three source grids. Each model can use its own pair of adjacent radii. |
| `projected_rar_status` | A common inclination supports the same acceleration interval with valid rotation fits at both endpoints in each model. |

All three require a lower bound of one million fine CDM particles in
the bracketed ΛCDM halo and stellar axes that remain defined when any
one star is removed. This CDM count has no counterpart in the baryon-only
run. The resolution comparison still has to establish convergence.
The legacy field `status` describes the fixed-radius comparison.
A failed projection has a separate code. It does not erase the result
for the native gas velocities.

## Evidence

[Six synthetic pairs](cases.json) use the same projected and native
profiles in both versions. A ΛCDM interval at 1–2 proper kpc and a
QUMOND interval at 4–8 proper kpc have a common range of baryonic
accelerations and a shared inclination of 60 degrees. The old summary
missed this comparison. A second pair with a common interval at 1–2 kpc
has disjoint accelerations. It permits a rotation-curve comparison
alone. The [regression tests](checked.log) also cover a change of
inclination, a failed projection, an unstable stellar axis, a count of
999,999 particles and altered inputs.

The archived [redshift 48.982](review_1923728.json) and
[redshift 39](review_1923742.json) measurements each have zero active
stars in both models. The revised summary reports no stellar frame at
either time. The synthetic discs do not give an RAR for G451.

## Applying the correction to existing outputs

Grammar observer 1924299 and its descendants were registered with
revision `d7d13fe05`. The revised reader checks the original completion
markers, manifests and pair identities. It reads only the small reports.
The observer and the hydro controller continue under their original
revisions. The early stop in the original hydro sequence still concerns
a rotation comparison at common radii. Use the separate RAR decisions
when interpreting such a stop.

From the repository root with the project Python environment, run the
following commands for the two completed observations. For a later
observation use its completed stellar observer ID, distinct from the
writer or the paired controller.

```bash
tools=provenance/tools
d=provenance/results/g451_watch_comparison_d02c237ca
base=/gpfs/kjhan/RAR_QUMOND/analysis
for id in 1923728 1923742; do
    python -sB "$tools/g451_stellar_watch.py" review "$base" "$id" | cmp - "$d/review_$id.json"
done
```

The [comparison script](compare.py) uses the new code at
`d02c237ca34b9c29d317da69eadd5ddfb05b99a1` and the pinned version.

```bash
tmp=$(mktemp -d)
git show d7d13fe0556f3064308ebe61ff93b5d6732ad17b:provenance/tools/g451_stellar_watch.py >"$tmp/pinned_watch.py"
PYTHONPATH="$tmp:$PWD/$tools:$PWD/tests" python -sB "$d/compare.py" | cmp - "$d/cases.json"
(cd "$d" && sha256sum --strict -c bundle.sha256)
```
