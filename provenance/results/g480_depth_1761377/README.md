# Mass by adaptive mesh depth at coarse step 64

Grammar 1761377 at f8470d53 verified the [completed 64-step history](../g480_growth_1760858/README.md), including every mass bin. The first 306 rows of [depth.csv](depth.csv) are byte-identical to the [51-step interim table](../g480_depth_1761376/README.md). The columns count the number of particles at or above the indicated mesh level over the whole box. No L8 particles occur in the final selections. Weight L9, L10 and L11 by 64, 8 and 1 respectively.

| Mesh cut | L9 | L10 | L11 | Heavy mass fraction |
|---|---:|---:|---:|---:|
| ≥12 | 96 | 33162 | 4390409 | 5.823% |
| ≥13 | 4 | 8518 | 1344726 | 4.840% |
| ≥14 | 0 | 1865 | 431246 | 3.344% |
| ≥15 | 0 | 161 | 87760 | 1.446% |
| ≥16 | 0 | 1 | 3250 | 0.246% |
| ≥17 | 0 | 0 | 0 | undefined |

At step 51 the ≥12 fraction was 3.559% and the L16 sample consisted of 264 L11 particles. The last interval again used 128 fine updates. The changing global selections preclude interpreting this increase as infall into the target. The [position replay](../g480_reach_test_1761837/README.md) enables a separate spatial measurement in job 1761839. Its effective namelist at /gpfs/kjhan/RAR_QUMOND/runs/g480_reach_1761839/effective.nml confirms the 80-step limit, L8–L17 range and inactive output schedule.

Verify with `sha256sum -c artifacts.sha256`.
