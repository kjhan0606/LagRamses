# Input preparation for the G451 high-resolution pair analysis

The batch job copies input files from a specific Git revision.
The first local rehearsal copied only the modules named in the main
copy loop. The job itself also stages the history module before
reading checkpoint ancestry. The next check tested the repository
paths used by the batch script. The lookup for the Hilbert source
incorrectly added a provenance prefix. The fixed script reads
the Hilbert source from patch/cuRamses at the repository root.

The [pinned revision](revision.txt) applies the staging changes
to the original planner tree. The [source comparison](source-diff.txt)
lists the changed files. We exercised the actual Git lookup for the
Hilbert source and verified the checksum of the parent cell catalogue.
The [test log](tests.log) records 62 passing tests including the staging
test, which ran all six pair tests in an isolated directory.

The final planner is 1919835. The first RAR registrar is 1919846
and the joint observer is 1919848. The [live queue](queue.psv)
shows their dependencies on the original writers and matching jobs.
The [registration](replacements.json) records all seven replacements.
The [accounting record](retired.psv) gives zero elapsed time for the
intermediate registrations. The [initial transition](initial/mapping.json)
records how the original pending jobs were replaced.
