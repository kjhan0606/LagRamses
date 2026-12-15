# DDO 133 synthetic third harmonic from quadrupole forcing

Grammar 1753959 used the [mass fields](../ddo133_mass_1753409/README.md) and [joint harmonic transfer](../ddo133_joint_modes_1753940/README.md). The input and product manifests passed. No observed speed entered. [Paired forecasts](products/forecast.csv) · [Complex coefficient components](products/modes.npz) · [Summary](analysis.log)

On six rings from 110 to 165 arcsec we interpolated the in-plane acceleration at 4096 angles and recovered the archived 256-angle inward means on the nested subset. For each force component the complex amplitude is twice the angular mean of the force times exp(−2iφ). Radial forcing is positive outwards. The QUMOND field includes the full prescribed stellar and gas source. Each spherical halo adds to the Newtonian monopole alone. No individual gas mode is isolated.

We linearized pressureless planar motion about circular speed V from the azimuthal mean inward force. Use Ω = V/R, K = dV/dR + Ω, and z = γΩ + 2i(Ω − Ωp). For a rigidly rotating perturbation proportional to exp[2i(φ − Ωp t)], radial velocity u and tangential perturbation w solve

    z u − 2 Ω w = F_R,2
    K u + z w = F_φ,2 .

The LOS projection is sin(i) times u sin φ + w cos φ inside the complex expansion. The third harmonic is sin(i)(w − i u)/2. We tested the signs by explicit angular projection of a forced solid-body example. Each NPZ key names a mass task and source. Axes give six pattern and damping settings, the QUMOND row then nine NFW and nine DC14 assignments in grid order, then six cosines and six sines in km/s. Pattern speeds 0, 5 and 10 km/s/kpc each use drag coefficients 0.2 and 0.5. The two models share a setting. Neither parameter is measured.

After applying the synthetic beam transfer we project away all intrinsic first-harmonic coefficients, then four additional first-harmonic edge perturbations. The first projection reproduces the precision matrix from the joint inversion. With independent Gaussian errors of common standard deviation σ on the measured coefficients and equal prior odds for two fixed projected predictions separated by distance d, optimal recovery is Φ(d/(2σ)). The column sigma90 gives d/(2Φ⁻¹(0.9)) in km/s. The weak flag requires K/Ω positive and the quadrature sum of radial and tangential velocity amplitudes below 20 per cent of V at every ring for both models. This exploratory cut does not guarantee linear accuracy.

At 62.5 pc, 1602 of 2592 settings passed per beam and halo family. The median σ for 90 per cent recovery was 0.471 and 0.405 km/s for NFW and DC14 with the robust beam and 0.465 and 0.392 km/s with the natural beam. None reached 1 km/s. The settings share a single galaxy. The percentiles describe a parameter grid without population weights. The calculation omits gas pressure, warps, variation of pattern speed with radius, correlated observational noise and live halo response. The model forecasts do not constitute a blind observational detection.
