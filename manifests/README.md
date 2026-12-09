# External-data manifests

Do not commit initial conditions, simulation outputs, catalogue dumps, or
large yield tables. For each external asset, add a JSON or YAML manifest with:

- immutable absolute path;
- producing code repository and commit;
- producing namelist or configuration checksum;
- file or directory SHA256 checksum;
- simulation target, redshift, and resolution;
- owner and creation date.

The current migration registry is
[`lrd_jwst_external_assets.json`](lrd_jwst_external_assets.json). It records
both assets available on the external filesystems and large artifacts that
were intentionally not copied into this repository. Do not submit a run while
an input has `missing`, `not_migrated`, or `hash_pending` status.

A run directory must reference its input manifest before submission.


For an approved native M5 launch, `complete_tested_input_inventory` points
to a `sha256sum` listing of absolute input files. The preflight verifies the
listing's own hash, the chosen executable and effective namelist, the declared
source contracts and the runtime table paths against that listing. It
follows the effective namelist to its stellar release history and radioactive
companion, when selected, and follows the stellar SED contract to its spectral
nodes. Their file hashes belong to the same listing. The FS2010 secondary
contract pins its own table manifest, which supplies the hashes of all 14
numeric tables checked at preflight. When the native executable links
`libchimes.so`, preflight also traces its resolved path and matches it to
the verified inventory. Run preflight in the environment used to invoke
RAMSES, including its library search paths. The M5 reference launcher
inventories its saved per-run script so worktree edits cannot change a
finished run's recorded launcher identity.
