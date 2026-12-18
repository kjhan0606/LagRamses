# Regression of dwarf halo pairing after changing snapshot lookup

Job 1773528 at 23d6faf7 reproduced all four products of 1757055 byte
for byte. The parent and artifact manifests passed on Grammar. Only
the original 256³ snapshot and synthetic links enter this replay.
The new 512³ path needs a verified z = 0 endpoint, its catalogue,
particle traces and coarse-to-fine overlap table. Pass their job IDs
as the catalogue, trace and link arguments of dwarf_pair_check.sbatch
in cross mode. Use the same analysis revision throughout.
