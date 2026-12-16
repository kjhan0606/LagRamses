# Input catalogues for a THINGS independence check

[Walter et al. 2008, Table 1](https://doi.org/10.26093/cds/vizier.51362563) via [VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/136/2563/table1&-out=Name,RAJ2000,DEJ2000,Dist&-out.max=40). Only object names, positions and distances were requested. The [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync) CSV uses this query:

```sql
select object,ra,dec,sma1_25p5,pa1_25p5,ellip1_25p5,sma1_26p5,pa1_26p5,ellip1_26p5,sma2_25p5,pa2_25p5,ellip2_25p5,sma2_26p5,pa2_26p5,ellip2_26p5 from s4gcat
```

Both retrieved 16 December 2026. No spectra or velocity fields enter. Check the projected beams and prior project use separately before treating any coordinate match as an independent system.
