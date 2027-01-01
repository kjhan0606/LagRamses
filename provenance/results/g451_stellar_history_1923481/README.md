# Does the stellar association change between rotation measurements?

The G451 analysis selects an association independently at each epoch.
A change in the mass ranking can change the object supplying the
rotation curve. The minimum stellar ID can also change when a single
star leaves. We follow all stellar IDs within one run to separate a
change in the selected object from a change in gas rotation.

## Measurement in the control boxes

[Grammar job 1923481](accounting.psv) read the two outputs of each
continuous trajectory and the corresponding stopped and restarted
outputs. We used the 1 proper kpc linking length from the G451
analysis. In the controls we chose the most massive association with
a defined spin, without applying the G451 tracer selection. We compared
the ID of each star, the formation and proper birth clocks and the
initial mass between epochs. The [reported associations](controls.json)
agree between the continuous and restarted runs in all four comparisons.

| Control | Stars in the box | Associations of two or more stars | Shared stars in the selected association | New members |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 75 to 126 | 0 to 0 | unavailable | unavailable |
| QUMOND L12 executable | 33 to 65 | 8 to 8 | 4 | 4 |
| QUMOND L13 executable | 33 to 65 | 8 to 8 | 4 | 4 |

In the QUMOND controls all four original members of the selected
association stayed together. Four stars born during the interval
supplied 45.59 per cent of the final membership by birth mass. Both
L13 restart readers gave the same result. In the ΛCDM control each
star was isolated at the chosen linking length. The two boxes have
different setups. Neither a galaxy comparison nor a difference in
disc formation follows from the counts. L12 and L13 identify binaries
used for the QUMOND test, not the mesh levels of the small box.

The [ΛCDM records](../peak_l_p3r_1792182/logs.sha256) and the
[QUMOND outputs](../g451_q_transition_1919507/snapshots.sha256) are
independent controls. The [QUMOND replay](../g451_feedback_age_1923192/)
quantifies small differences in metallicity, gas and gravity after
restart. Equality here applies to the reported membership statistics.
The [first submission](accounting.psv) 1923459 never ran. The
replacement includes exhausted stars and reads the continuous and
restarted histories on separate CPUs. It created no simulation output.

## Applying the comparison to G451

The [reader](../../tools/g451_stellar_sequence.py) accepts adjacent
original zoom results from `g451_rar_epoch_<job>`, starting with the
pair of epochs 29 and 24. It verifies both epochs, input manifests,
the direct checkpoint ancestry in each gravity branch and the saved
stellar selections. It never compares particle IDs across gravity
models or across initial resolutions. It uses the saved gas tracer
fractions and reconstructs the stellar associations from each
checkpoint. An absent stellar frame yields no temporal comparison.

The [matching procedure](../../tools/g451_stellar_history.py) uses
the shared birth mass of the surviving stars. For each selected early
group we rank all later destinations, including isolated stars. We
also rank all sources of inherited stars for the later group. A
reciprocal choice requires a unique maximum in both directions.
New stars enter the later mass denominator but cannot select a
progenitor. Stars with zero current mass have no spatial association.
The report separates exhausted members, splits, ties, and new births.
A reciprocal choice can still contain a small fraction of the final
stellar mass. Inspect both mass fractions before interpreting a link.

For reciprocal choices we list the common pairs of adjacent resolved
radii from the [gas rotation diagnostic](../g451_stellar_rotation_1910616/)
and the signed velocities relative to each epoch's stellar spin.
The diagnostic tests temporal continuity. It cannot certify dynamical
equilibrium or identify counterparts across cosmologies. A gap in
the sampled radii supplies no interpolated velocity.

No production stellar pair was available at registration. For adjacent
verified RAR jobs in the original trajectory, check the live queue
for a duplicate and submit the [analysis](../../tools/g451_stellar_sequence.sbatch)
on Grammar with the earlier job first.

```bash
sbatch g451_stellar_sequence.sbatch 5fe046ced400e1ddc0c2bdea07747959c33987e8 "$first_rar_job" "$next_rar_job"
```

The [software tests](suite.txt) use synthetic inputs. The end-to-end
cases verify matching radii in two artificial epochs and rejection of
a changed snapshot or an unrelated restart. Run the following commands
in the archive to check the recorded comparisons.

```bash
sha256sum --strict -c bundle.sha256
python3 -IsB verify.py
```
