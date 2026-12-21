# Epoch matching for the running 100 comoving Mpc/h pair

Grammar job 1805141 compared the scale factor recorded after each gas update with the [uniform QUMOND reference](../peak_clock_replay_1790754/). The active integrations restart after 160 completed updates. The native log numbers updates from zero. The comparison uses completed-update counts and the frozen prefixes from the [01:47 KST sample](../zoom_outlook_1805127/).

| QUMOND run | Completed updates compared | Final measured scale factor | Maximum fractional difference from reference |
| --- | ---: | ---: | ---: |
| Galaxy-formation physics 1793734 | 161 through 260 (100 records) | 0.01299223361612832 | 0 at logged precision |
| Level-14 control 1796620 | 161 through 202 (42 records) | 0.01221810674774896 | 0 at logged precision |

The reference reaches 0.01387312356273937 after 320 updates. The actual ΛCDM deck for 1793735 requests exactly this value. The scheduled epochs are consistent through the measured QUMOND history, including the change in refinement and wall time. A future reduction in physical time step could move the QUMOND endpoint. Job 1793742 waits for both integrations before comparing the outputs. The six candidate galaxy zooms in the separate 25 comoving Mpc/h volume have their own clocks.
