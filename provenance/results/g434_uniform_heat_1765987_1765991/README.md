# Origin of the Group 434 mean thermal timestep offset

Grammar job 1765987 integrated six gas boxes from z=99 to the
same supercomoving endpoint as the Group 434 comparison. All
six native runs reached their requested endpoint. The first
postprocessor used the wrong kick phase labels and the Slurm
wrapper exited with status 1. The independent read-only job
1765991 corrected the phase labels, validated the complete
native runs, and recorded the actual kick and cooling histories.
No simulation snapshot or backup was written. The raw diagnostic
text occupies about 498 MiB.

The 16³ meshes start at the same mean density and temperature
with a 1e-5 fractional density wave. Each branch runs with the
0.170, 0.085 and 0.0425 timestep caps. The two branches have
the same HLLC, QUMOND, expansion, and initial conditions.
The radiative branch uses the original cooling module, the
same UV prescription as the Group 434 calculation, and the
integral of the FRW clock. The other branch disables cooling.
Stellar feedback, black holes, radiation transport and dust
are inactive in both.

|Energy diagnostic|Radiative|Adiabatic|
|---|---:|---:|
|Final log internal energy, 0.170 minus 0.085|+1.9101e-4|-1.4949e-10|
|Final log internal energy, 0.0425 minus 0.085|-9.4829e-5|+7.3154e-11|

The fall in the radiative difference is consistent with a
leading first-order dependence across the sampled intervals.
The homogeneous run reproduces the sign and scale of the
nearly uniform shift in the zoom. The result localizes the
offset to the radiative update. The experiment does not
identify a particular coefficient or an individual term
in the rates as responsible for the truncation error.

In the actual matched zoom logs, the accumulated difference
in radiative total gas energy updates is +3.44864e-15 in code
units. The final total gas energy differs by +3.50299e-15.
Radiative updates account for 98.45 per cent of that difference.
This is an energy-ledger attribution in the evolved fields.
It does not change the earlier conclusion about the absolute
thermal difference between gravity models. See the
[matched spatial thermal analysis](../g434_thermal_split_1765931/).
