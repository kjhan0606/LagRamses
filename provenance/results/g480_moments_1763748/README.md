# Thermal evolution at three expansion steps

Grammar 1763748 checked all three input manifests and compared [reference](../g480_region_run_1763743/README.md), [half](../g480_region_run_1763746/README.md) and [quarter](../g480_region_run_1763747/README.md) integrations at four common expansion factors. The [comparison](comparison.csv) reports successive signed differences and fractional changes relative to the coarser value.

At the fourth epoch the marked mean T/μ falls by 5.22 percent and then 2.30 percent. The marked dispersion falls by 44.02 percent and then 45.42 percent. The absolute change in dispersion shrinks from 12.93 to 7.47 K, while the relative change remains large. The marked mass fraction changes by less than 0.007 percent at either halving. A stable total marked mass cannot establish thermal convergence. Test the next halving and examine pressure corrections before a longer integration.

Verify with `sha256sum -c artifacts.sha256`.
