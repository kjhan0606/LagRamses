# Additional MHONGOOSE candidates

Use the [geometry and moment-zero identifiers](../mhongoose_centres/README.md) for four galaxies with no listed angular exclusions or SPARC overlap and no named S4G counterpart. The earlier use of r15_t00 headers established positions. This test uses positive integrated intensity for preliminary coverage only. No velocities, cubes or spectra enter.

[IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync) query in CSV format

```sql
SELECT object,ra,dec,mag1,sma1_25p5 FROM s4gcat
```

For [AllWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec4_1.html) query `https://irsa.ipac.caltech.edu/ibe/search/wise/allwise/p3am_cdd?POS={pos}&INTERSECT=CENTER&columns=coadd_id,band`. Use every W1 tile. Cutout URL template is `https://irsa.ipac.caltech.edu/ibe/data/wise/allwise/p3am_cdd/{first2}/{first4}/{tile}/{tile}-w1-int-3.fits?center={pos}&size=0.2deg`.

| ID | pos (deg) | Tile |
|---|---|---|
| J0008-34 | 2.055667,-34.578333 | 0018m349_ac51 |
| J0031-22 | 7.843792,-22.765972 | 0081m228_ac51 |
| J0310-39 | 47.543667,-40.002917 | 0483m394_ac51 |
| J1106-14 | 166.55,-14.407139 | 1659m152_ac51 and 1660m137_ac51 |

[Hashes](inputs.sha256) are relative to /home/kjhan/BackUP/rar/data/mhongoose. Use the two published origins independently. Keep all eleven ray pairs and positive nearest pixels. Round the deprojected major beam width up to the next multiple of 16 arcsec on the 8 to 248 arcsec lattice. Use the same spacing on both sides of the middle radius. This geometry differs from the prior 32 arcsec comparison. Treat W1 background contrast as a diagnostic only.
