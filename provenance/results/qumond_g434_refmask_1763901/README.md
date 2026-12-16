# Group 434 zoom refinement from gas density

Grammar job 1763901 read the verified Group 434 QUMOND checkpoint from job
1763642 at scale factor 0.01000222816632185. The calculation read the child
flags and gas density in the same grid-major order. At every measured level,
the number of flagged cells matched the number of child octs.

At level 8, a gas density cut that retains all 25,888 existing child octs
also selects all 16,751,328 currently unrefined cells. Selecting the same
number of octs as the initial geometry instead replaces every existing oct.
At levels 9 through 11, cuts with matched counts replace 48,976 of 145,057,
182,879 of 945,644, and 710,785 of 6,773,303 octs, respectively. Every
measured level has unrefined cells denser than the least dense refined cell.
Since cell volume is constant within a level, no single gas mass cut per
level reproduces the initial zoom geometry. The counts precede neighbour
buffering and apply to the recorded checkpoint. Buffering cannot make a cut
that selects the entire base mesh preserve the original base footprint.

The analysis wrote no snapshots. The receipt includes hashes for the source
and runner from the recorded revision. Grammar jobs 1763891 and 1763896
exited when the system Python could not import HDF5. Job 1763901 used the
HDF5-enabled interpreter and completed the measurement.
