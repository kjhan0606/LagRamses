# S4G backgrounds for ten THINGS candidates

[IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync) CSV query on 16 December 2026

```sql
select object,ra,dec,sky1,ssky1,esky1,mag1 from s4gcat where object in ('NGC0628','NGC3031','NGC3077','UGC05423','NGC3184','NGC3351','NGC3627','NGC4736','NGC4826','NGC5194')
```

The TAP_SCHEMA.columns descriptions identify sky1, ssky1 and esky1 as the 3.6 micron sky level, local pixel noise and large-scale sky noise, all in MJy/sr. The stellar screen subtracts sky1 and tests against esky1. Use the [S4G P1 images and P2 masks](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html) and retain only finite pixels with a zero mask. No kinematic columns are requested.
