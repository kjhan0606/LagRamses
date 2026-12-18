# Same-gas force comparison at a common expansion epoch

Grammar 1776458 reads periodic 256 cubed parent snapshots near z=49. The site lists and radius choices are inherited from the earlier paired analysis. Each aperture covers 33 or 257 cells. Subtract its mean vector before taking the RMS. The spatially uniform acceleration does not enter these numbers. The QUMOND field comes from the two periodic Poisson solves, with relative residuals below 2e-13 for the LCDM gas. The original LCDM gas acceleration is recovered to better than 1e-10 in relative L2.

Let L(g) use Newtonian gas g plus the actual LCDM particle field and let Q(g) solve QUMOND for gas g alone. Define A=L(l), B=Q(l), C=L(q), D=Q(q) with lower case letters denoting the two evolved gas distributions. The particle field is held fixed even in C. Only A and D use their own evolved matter. B and C are instantaneous field calculations. They do not represent self-consistent formation histories.

Each row in cross.tsv gives componentwise medians across the named site list. The NPY files follow the corresponding input site order and contain the numeric columns after n. Ratios are D/A, B/A and D/C in RMS magnitude. Cosines compare the mean-subtracted vector fields within each aperture. For the force and gas projections we use

    F = ((B-A) + (D-C))/2
    G = ((C-A) + (D-B))/2
    gap = D-A = F+G

The shares are signed projections onto the gap divided by its squared norm. The two paths use B-A and D-C separately. The interaction column is the norm of their difference divided by the gap norm. The program verifies both closure identities for every site. This split depends on which gas map is held fixed. The shares are not causal fractions.

For 8,192 random sites and radius two the median ratios are 0.0752, 0.6134 and 0.0869. Holding the LCDM gas fixed gives median alignment 0.979. Holding the QUMOND gas fixed with the LCDM particle field gives 0.140. The two paths yield median force projections of 0.401 and 0.863. Thus comparing independent gas maps alone cannot isolate the instantaneous force prescription. These high-redshift apertures do not measure rotation curves, a late-time RAR or resolved galaxy accelerations.
