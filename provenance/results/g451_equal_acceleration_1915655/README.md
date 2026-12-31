# G451 comparison at shared baryonic accelerations

After a pair passes the stellar-frame rotation and particle count
criteria, the projection job writes `equal_acceleration.json`
alongside the radial comparison. Consecutive accepted annuli define
a segment in each galaxy. We interpolate in logarithmic coordinates
only where both segments cover the same gas-plus-stars baryonic
acceleration on all three force reconstruction meshes. The report
gives the two radii and the difference in log acceleration for the
native gravitational field, intrinsic rotation, and fitted rotation.
If the baryonic profile turns across the annuli, the report lists
overlapping radial segments individually.

A projected track uses the same sightline at both ends of a segment.
Both fits must pass the existing resolution and rotation-sense checks.
At each inclination the range describes the change across the accepted
sightlines and the three reconstructions of the baryonic field. Each
paired projection reads the scheduled snapshots and saves compact
measurements with zero new simulation dumps or backups.

Eighteen tests passed for the shared-acceleration analysis and its
native and projected inputs. Replaying the verified G451 pair from
before star formation returned no common stellar streaming. The
[replay record](pre_stellar_replay.json) identifies the source pair.

Planner 1915655 uses the analysis revision and waits for the common
output jobs 1915476 and 1915477. It replaces pending planner 1915602.
The first paired report and the matched-resolution comparison keep
their existing registrations. The [Slurm record](slurm.psv) gives
the state of each job after this replacement.
