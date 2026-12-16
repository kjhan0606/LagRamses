# Group 480 earlier-start reader preflight

The [reader](../../tools/g480_hread.py) runs against the archived Group 434 log at z = 99 before it prepares the four-level deck. Grammar 1762932 at 88711470 uses one rank and 2 GiB for this regression. The initial leaf total must equal the 75,559,226 particles across eight ranks in that earlier log. The [prepared configuration](effective.nml) differs from the [z = 49 control](../g480_hread_1762839/effective.nml) only in the label. GRAFIC headers determine the actual starting scale factor. No solver is executed by this test.

The two initializations use fixed maps at levels 8–11, CPU FFTW and multigrid, MUSCL with LLF and gamma 5/3. Cooling, star formation, feedback, enrichment, sinks, dust and radiation transfer are off for these checks. The paired raw [trace analysis](../../tools/g480_epoch.py) must finish before the earlier-start reader can run. A nonpositive raw gas cell is recorded for comparison with the floor incidence on actual AMR leaves. This is not a production acceptance test.

The regression passed. Reader 1762949 waits on 1762927 and 1762932. The reader requests eight ranks, 192 GiB and one hour. Its configuration path is /gpfs/kjhan/RAR_QUMOND/runs/g480_hread_1762949/effective.nml. Check this file against the prepared file when it runs. The sole aout of 1.1 lies beyond the run, tout is 10¹⁰⁰ and periodic output and backup frequencies are 10⁹. Expected snapshot and backup bytes are zero. The filesystem had 174 TiB available at submission.

Verify the preparation with `sha256sum -c artifacts.sha256`.
