# Initial mass assignment in Group 973

Grammar job 1757160 used 50b2465e after the [level 12 initial conditions](../g973_ic_1757119/README.md) passed their checks. At z = 99, the maximum absolute component of the CDM displacement is 7.8844 fine cells over the trace. All 4,050,944 displaced sites land in the marked region with all eight cloud-in-cell neighbours present.

| Parent selection | Sites | Minimum layers before displacement | Minimum layers at the stencil | Stencils below four layers |
|---|---:|---:|---:|---:|
| Inside all five virial spheres | 2,015,232 | 6 | 5 | 0 |
| Inside any of the five | 2,064,384 | 6 | 5 | 0 |
| Union to three virial radii | 3,485,696 | 4 | 4 | 0 |
| Full trace | 4,050,944 | 4 | 3 | 8 |

All eight smaller margins lie in the outermost parent shell. Requiring four layers around every displaced stencil would fail there. No corner is missing. The groups overlap. They refer to the [parent selection](../dwarf_trace_members_1757133/README.md) before rerunning the dynamics. Check contamination and the actual number of bound high-resolution particles after evolution.

[Summary](products/groups.csv) · [Per parent](products/parents.csv)
