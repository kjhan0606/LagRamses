# External Newtonian fields in the QUMOND pilot

The current fixed-source RAR results use a zero external field. In the full two-stage QUMOND implementation, `g_ext_mond` is a Newtonian acceleration vector in \(\mathrm{cm\,s^{-2}}\). LagRamses adds the vector to the internal Newtonian acceleration when evaluating the phantom-density flux. The second periodic Poisson stage returns the internal force with no uniform component. A published magnitude from a baryonic environment model can set the vector norm. Its direction needs independent information or a controlled orientation comparison. [QUMOND formulation](https://doi.org/10.1111/j.1365-2966.2009.16184.x) · [LagRamses force source](../../../patch/cuRamses/force_fine.kjhan.f90)

## Observational acceleration ranges

We retained SPARC radii with \(R\ge 1\) kpc, positive rotation speed, \(0<\epsilon_V/V\le 0.1\), and positive Newtonian baryonic acceleration. The mass model uses \(\Upsilon_{\rm disk}=0.5\), \(\Upsilon_{\rm bulge}=0.7\), the sign of the tabulated H I contribution, and \(a_0=1.2\times 10^{-10}\,\mathrm{m\,s^{-2}}\). The table lists the smallest internal radial acceleration in each galaxy. We used the environmental estimates of Chae et al. Table 3 for the targets in the publication's footprint. The estimates come from the surrounding baryonic matter model. The two clustering prescriptions are separate model cases. [SPARC mass models](https://astroweb.case.edu/SPARC/MassModels_Lelli2016c.mrt) · [Chae et al., Table 3](https://astroweb.case.edu/ssm/papers/Chae_2021_ApJ_921_104.pdf#page=19)

| Galaxy | Retained radii | Radius at minimum (kpc) | Minimum \(g_{\rm bar}/a_0\) | \(g_{\rm N,ext}/g_{\rm bar,min}\), no clustering | Same ratio, maximum clustering |
|---|---:|---:|---:|---:|---:|
| DDO 154 | 10 | 5.92 | 0.0121 | 0.074 | 0.57 |
| NGC 2403 | 64 | 20.87 | 0.0342 | — | — |
| NGC 2976 | 14 | 1.01 | 0.392 | — | — |
| NGC 3198 | 37 | 44.08 | 0.0257 | 0.022 | 0.18 |
| NGC 7793 | 25 | 7.87 | 0.110 | — | — |

For DDO 154, the maximum-clustering estimate has \(\log_{10}(g_{\rm N,ext}/a_0)=-2.166\pm0.344\). The upper end of that interval gives \(g_{\rm N,ext}/g_{\rm bar,min}\simeq1.25\) on the SPARC radius scale. Thus a weakly perturbed or external-field-dominated analytic formula alone cannot describe the whole DDO 154 curve under both environmental cases. A full QUMOND field comparison with fixed baryons can test the zero-field case and the two environmental magnitudes. The ratio is a regime diagnostic from the SPARC mass model. It does not measure a speed shift, and it does not resolve the DDO 154 radius or gas-profile uncertainties. The other pilot targets absent from Table 3 lack an environmental estimate from that table.

## Periodic reference across field directions

The existing [compiled AMR continuum test](../../rar_qumond_continuum_force_2026-11-07.md) used a transverse field. The new [FFT reference](../../tools/analyze_qumond_spherical_reference.py) accepts a constant external vector. Its [analytic check](audit.py) uses a plane wave with wavevector \(2\pi(1,1,0)/L\), Newtonian acceleration \(A\sin(\boldsymbol{k}\cdot\boldsymbol{x})\hat{\boldsymbol{k}}\), and \(A=0.02g_{\rm N,ext}\). The external magnitude is the central DDO 154 maximum-clustering value. For a periodic wave, the exact longitudinal internal force is the longitudinal component of \(\nu(|\boldsymbol{g}_{\rm N}+\boldsymbol{g}_{\rm N,ext}|/a_0)(\boldsymbol{g}_{\rm N}+\boldsymbol{g}_{\rm N,ext})\) with the spatial mean removed. The mean subtraction fixes the periodic zero mode. In the small-amplitude limit the longitudinal gain is
\[
\nu_e\left[1+
\left.\frac{{\rm d}\ln\nu}{{\rm d}\ln y}\right|_{y=g_{\rm N,ext}/a_0}
\cos^2\theta\right],
\]
where \(\theta\) is the angle between the wavevector and the external field. The directional derivative term distinguishes the parallel and transverse cases.

The prepared [Grammar job](../../tools/rar_qumond_efe_reference.sbatch) tests \(0^\circ\), \(45^\circ\), and \(90^\circ\) on \(16^3\), \(32^3\), and \(64^3\) grids. It requires a decrease near second order in the relative RMS force error at each angle, and compares the first harmonic of the exact force with the linear gain. It also checks the explicit zero-vector limit. The allocation is one CPU, 2 GiB, and ten minutes. It retains the compact summary, input checksums, and no RAMSES snapshots or ICs. This numerical test and the compiled oblique-direction comparison remain to be run.
