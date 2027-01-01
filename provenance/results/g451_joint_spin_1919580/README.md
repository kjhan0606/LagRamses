# Stellar rotation axes in the matched G451 comparison

Grammar job 1919580 waits for the existing first-RAR registrar, 1919470.
It pins revision `45eddf933e39e0965f9e58d877ed4ede547c3a9d` and replaces
observer 1919497, which was cancelled with zero runtime. The native
writers, both sets of resolution planners, and the first-output timing
and reporting jobs keep their original dependencies. The observer uses
one CPU and 2 GiB for at most ten minutes. It writes no snapshots or
backups.

When both resolutions supply a common projected interval, the RAR
measurement records the sensitivity of each galaxy's stellar spin
axis to the omission of one star particle at a time. It also reports
the angle between the stellar spin axes at the two resolutions in
each cosmology. The analysis uses the association that defined the
original rotation curve. For a profile from an earlier revision, it
checks the reconstructed stellar association and velocity frame against
the archived profile before including its spin diagnostic. The RAR
support and continuation criteria are evaluated independently.

Eighty-four regression tests passed. The integrated test reads four
small HDF5 particle tables, checks both archived and updated stellar
catalogues, and verifies a 90-degree rotation of one model's stellar
axis between the resolutions. The new analysis awaits native galaxies.

[Slurm registration](binding.json) and [accounting](accounting.psv).
