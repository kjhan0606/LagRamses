# G451 QUMOND at step 480

[Job 1898663](jobs.psv) ran on Grammar for 51 seconds. It read two independent sets of data. The [input comparison](cells.json) uses the original 16-rank checkpoint and the copy prepared for 128 ranks. The [time series](inventory.json) comes from a previous 64-rank experiment. The 128-rank calculation had yet to start.

## The input for 128 ranks

Reordering the octs moved 6,902,459 rows in the file. Matching the AMR octs by level and coordinates recovered the same refinement flags and the same values in all 19 gas variables, the potential and each acceleration component on the leaves. Both velocity and acceleration had zero relative L₂ difference across the 48,499,508 leaves, including the 30,860,933 leaves selected by the tracer. The [sum of the absolute contributions](conditioning.json) to each component of gas momentum was between 1.57 × 10⁷ and 6.59 × 10⁷ times the absolute net value. This makes the relative error in the net value sensitive to the summation order.

## The two comparisons for 64 ranks

Job 1895771 stopped at the comparison of four updates. It never reached the separate comparison with the parent at step 480. The [new check](../../tools/g451_q480.py) reads the original log of each calculation and tests both comparisons without changing either tolerance.

* The four updates reproduce the [ten rejections](../g451_q480_1898581/inventory.json) in the momentum components after the stellar birth routine. The resulting file matches the original diagnostic byte for byte.
* For the [first update](first_update.json), the two logs record the gas before stellar returns. Only the y and z components of the net momentum exceeded the original tolerance. Their absolute differences were 5.51 × 10⁻²⁰ and 7.09 × 10⁻¹⁹ in code units. The rms force just before the checkpoint and on restart agreed to 14 significant figures. Changes to gas mass, energy, tagged mass and leaf count each triggered a separate failure in the [control tests](job.sbatch).

The MPI step succeeded and the original batch job remains failed. The two comparisons of global quantities cannot establish spatial agreement after four updates. A [different trial with the native reader](../g451_q4_check_1897349/) compared the evolved fields on 16 and 64 ranks at steps 621–625.

## Follow-up

[Job 1898668](queue.psv) depends on termination of 1896552, including a failed comparison. It checks the MPI exit code, input identity, solver clocks and force publication before interpreting the momentum sums. The job records each failed comparison separately and stops if other quantities disagree. It has no authority to start a production job. The [timing report](../g451_scale128_1896551/) has its own dependency on 1896552.

Check these files with `sha256sum --strict -c grammar.sha256 continuation.sha256`.
