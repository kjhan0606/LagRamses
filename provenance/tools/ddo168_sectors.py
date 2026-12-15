"""Remove opposite wedges together from DDO 168 rotation and pressure estimates."""
import sys
from pathlib import Path
import numpy as np
from ddo168_moments import maps,fit,pressure,read,root,SkyCoord,PA,R,W,write_table

base,out,src = map(Path,sys.argv[1:])
out.mkdir()
ref = read(base/'ddo168_moments_1756264/products/summary.csv')
row, = [d for d in read(root/'ddo168_light_1755630/products/summary.csv') if d['method']=='all']
centre = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
rows,summary = [],[]
for name in ('NA','R'):
    e,n,I,v,s = maps(src,name,centre)
    for inc in sorted({float(d['inc']) for d in ref}):
        x = e*np.sin(PA)+n*np.cos(PA)
        y = (e*np.cos(PA)-n*np.sin(PA))/np.cos(np.deg2rad(inc))
        r,t = np.hypot(x,y),np.arctan2(y,x)
        sector = np.floor((t+np.pi/16)%np.pi*8/np.pi).astype(int)
        cases = [d for d in ref if d['map']==name and float(d['inc'])==inc]
        for omit in range(-1,8):
            use = sector!=omit
            rr,tt,ii,vv,ss = (a[use] for a in (r,t,I,v,s))
            for width in (.16,.24):
                for m in (1,3):
                    rot,amp,coverage,cond = fit(rr,tt,ii,vv,inc,width,m)
                    assert max(cond)<5
                    for h in (.25,.40):
                        d, = [u for u in cases if float(u['width'])==width and int(u['order'])==m
                              and float(u['smoothing'])==h]
                        dp,_ = pressure(rr,ii,ss,h)
                        assert min(rot**2+dp)>0
                        raw = W@np.log10(rot**2/R)
                        b = W@np.log10((rot**2+dp)/R)
                        if omit<0:
                            np.testing.assert_allclose([raw,b],[float(d['raw']),float(d['corrected'])],atol=1e-12,rtol=0)
                        rows.append(dict(map=name,inc=inc,omit=omit,width=width,order=m,h=h,raw=raw,
                                         bend=b,pressure_shift=b-raw,sector_shift=b-float(d['corrected']),
                                         q_res=b-float(d['q']),h_res=b-float(d['halo']),
                                         condition=max(cond)))
        for flag in ('full','omit'):
            selected = [d for d in rows if d['map']==name and d['inc']==inc and (d['omit']<0)==(flag=='full')]
            a = dict(map=name,inc=inc,mode=flag,n=len(selected))
            for k in ('raw','bend','pressure_shift','sector_shift','q_res','h_res'):
                z = [d[k] for d in selected]
                a[k+'_min'],a[k+'_max'] = min(z),max(z)
            a['above_both'] = sum(min(d['q_res'],d['h_res'])>0 for d in selected)
            summary.append(a)
assert len(rows)==1152 and len(summary)==32
write_table(out/'cases.csv',rows)
write_table(out/'summary.csv',summary)
