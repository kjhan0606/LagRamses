# G451 continuation from redshift nine to seven

The redshift-nine pair goes through the same stellar-frame
rotation and particle-count review used at redshifts 19 and 14.
A pair qualifies for direct comparison when both systems show
consistent rotation at two adjacent sampled radii and the lower
count of finest ΛCDM particles within the selected \(R_{200\mathrm c}\)
is at least one million. If the review leaves the comparison pending,
the measured rate, memory and storage decide whether to launch
the paired interval from \(z=9\) to \(z=7\).

Each continuation keeps its parent MPI domains and physics. It
writes one checkpoint at \(a=0.125\) per model and zero backups.
The stellar population, sinks, and pending feedback are checked
as part of each restart.

Grammar tests 1912271 and 1912272 passed at revision
768c1a541638cb82e5ca3044b2d08dfe899538e9. The [dispatch and restart
examples](review.json) exercise both decisions at \(z=9\) and
the existing domain and particle checks at \(z=7\). They use
example headers and the archived G451 inputs. The live integrations
must reach \(z=9\) before the controller can decide on the new runs.

Grammar controller 1912306 uses this continuation. It waits for
the existing mass and kinematic analyses, 1910331 and 1910332.
The [deployment record](deployment.psv) shows the replacement
of pending controller 1912215 before it started. The active
integrations are 1804895 and 1910324.
