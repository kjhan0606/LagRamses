# Radial freedom in the odd NGC 3351 signal

Grammar 1764315 at 6c02d209 reproduced all 90 earlier [one-shell tests](../tharm3351_1764312/README.md). The first shell spans r1 to r2, the second r2 to r3, the third 0.4 r1 to r1. The radii correspond to 40, 72 and 104 arcsec. Each shell uses a sin² radial arch with independently fitted sectoral harmonics. One shell fits the odd bend, two also fit outer minus inner, and three also fit the three-radius mean. The first two combinations cancel a constant frame acceleration. The mean does not. The [coefficients](coefficients.csv) use cos and sin in disc azimuth and a factor sin(theta)^m in polar angle.

The [table](fits.csv) reports residual RMS normalized to each target RMS. Fractional density peak is sampled on 4096 azimuths and upper adds a derivative bound over half a sample interval. A harmonic polynomial in the unit disc reaches its maximum absolute value on the boundary, corresponding to the equator. Shell interiors do not overlap. Odd parity gives the opposite sign half a turn away, so peak above one implies negative density somewhere. Only upper below one certifies strict positivity here.

For the four fine CO cases, two shells through m=15 leave 34.2–36.9 percent of bend RMS and 21.5–23.5 percent of outer minus inner RMS. They require peak fractional excursions of 0.754–0.861. The unfitted mean residual exceeds its original RMS. Two shells at m=25 or three at m=9 already yield negative densities in these exact inversions. This does not exclude other radial profiles. A flexible density can absorb much of the angular signal when fitted to it. No prior on cosmological prevalence, dynamical equilibrium or observational detectability is implied.

Verify with `sha256sum -c artifacts.sha256`.
