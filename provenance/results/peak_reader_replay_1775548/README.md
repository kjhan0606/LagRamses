# Paired L13 reader preparation

Grammar 1775548 replayed the LCDM mesh and inventory checks at revision
74d22db7. The [25 Mpc/h result](../lcdm_peak_base_tree_1772772/summary.json)
is byte-identical after making the header spacing check depend on the
registered box size. This replay reads existing inputs and logs.

Jobs 1775559 (LCDM) and 1775560 (QUMOND) use the 100 Mpc/h l_PP pilot.
Both require 1775524 after successful generation in 1775518. The run
directories under /gpfs/kjhan/RAR_QUMOND/runs are peak_pilot_l13_1775518_l
and peak_pilot_l13_1775518_q. Both effective.nml files specify a single
step, noutput=1, aout=1.1, tout=1e100 and foutput=fbackup=1000000000.
No snapshots or backups are scheduled. Each job allows 8 GiB for prepared
fields and diagnostics. Free space at staging was 184456933539840 bytes.

The two executables and decks come from the tested 1772772 and 1772596
readers. Both use L8–13 initial fields. LCDM permits adaptive L14 with
the high-resolution birth mask. QUMOND uses the native L13 composite
solver and a two-cell cloud width at L13. The absolute cloud width scales
with the new box. Both enable primordial gas, cooling and UV heating,
stellar yields, stellar and AGN feedback with dust and RT disabled.
Refinement policies and time steps differ. These jobs test initialization
and inventories only. The replay result is no evidence that either new
job completed, that stars formed or that the two runs reached equal times.
