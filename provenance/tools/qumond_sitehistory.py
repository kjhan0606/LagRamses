"""Reconstruct stellar-site dispersions with common positions and physical widths."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
from scipy.optimize import linear_sum_assignment
from qumond_liveparts import close,save


def measure(data,sel):
    mass,v,initial,cohort=data
    m=mass[sel]
    assert len(m)>0 and min(m)>0
    w=m/m.sum()
    vel=v[sel]
    def cov(x):
        d=x-w@x
        return (d.T*w)@d
    C=cov(vel)
    sig=np.sqrt(C.diagonal())
    initial_sig=np.sqrt(cov(initial[sel]).diagonal())
    kick=np.sqrt(cov(vel-initial[sel]).diagonal())
    assert np.all(abs(sig-initial_sig)<=kick+1e-7)
    axis=np.argmax(sig)
    within=0.
    for age in np.unique(cohort[sel]):
        mask=cohort[sel]==age
        d=vel[mask,axis]
        within+=np.sum(w[mask]*(d-np.average(d,weights=w[mask]))**2)
    assert within<=sig[axis]**2+1e-8
    return dict(count=len(m),mass=m.sum(),max_sigma=max(sig),axis='xyz'[axis],
                start_max=max(initial_sig),kick_max=max(kick),
                between=1-within/sig[axis]**2 if sig[axis]>0 else None,
                **dict(zip(('xx','yy','zz','xy','xz','yz'),C[[0,1,2,0,0,1],[0,1,2,1,2,2]])))


def history(root,level):
    log=(root/'run.log').read_text().splitlines()
    first={}
    result={}
    for step in range(1,5):
        a=np.loadtxt(root/f'particle_step_{step:05d}.tsv',ndmin=2)
        close(a[:,23:26]-a[:,8:11],.5*a[:,4,None]*(a[:,11:14]+a[:,20:23]),atol=1e-15)
        for row in a:
            i=int(row[1])
            if i in first:
                close(last[i],row[8:11],rtol=0,atol=1e-14)
            first.setdefault(i,(step,row[8:11]))
        last={int(row[1]):row[23:26] for row in a}
        assert len(last)==len(a)
        if step==1:
            continue
        end=np.loadtxt(root/f'particles_epoch_{2*step+2:05d}.tsv')
        ids={int(row[1]):row for row in end}
        assert len(ids)==len(end)
        joined=np.array([ids[i] for i in last])
        close(joined[:,4:7],a[:,17:20],rtol=0,atol=1e-14)
        close(joined[:,7:10],a[:,23:26],rtol=0,atol=1e-14)
        sites=np.array([list(map(float,line.split()[1:])) for line in log
                        if line.split()[:2]==['RAR_SINK_SITE_V1',str(step)]])
        scale=sites[0,6]
        assert np.all(sites[:,6]==scale) and np.all(sites[:,2]==level)
        factor=16*float(np.float32(67.36))/scale
        data=(joined[:,3],joined[:,7:10]*factor,np.array([first[i][1] for i in last])*factor,
              np.array([first[i][0] for i in last]))
        pos=joined[:,4:7]
        n=2**(level-5)
        assert len(sites)==n**3
        ix=np.floor((pos-.5)*16*n).astype(int)
        rows=[]
        for cell in product(range(n),repeat=3):
            row=measure(data,np.all(ix==cell,axis=1))
            rows.append(dict(level=level,step=step+1,cell=''.join(map(str,cell)),**row))
        values=np.array([[x[k] for k in ('xx','yy','zz','xy','xz','yz')] for x in rows])
        i,j=linear_sum_assignment(np.linalg.norm(values[:,None]-sites[None,:,11:],axis=2))
        close(values[i],sites[j,11:],rtol=1e-6,atol=1e-6)
        np.testing.assert_array_equal([x['count'] for x in rows],sites[j,4])
        np.testing.assert_array_equal([x['max_sigma']>20 for x in rows],sites[j,5])
        calibration=sites[j,7]/np.array([x['mass'] for x in rows])/(16*n)**3
        close(calibration,calibration[0],rtol=1e-7)
        for row,k in zip(rows,j):
            row.update(grid=int(sites[k,3]),density=sites[k,7])
        result[step]=(pos,data,scale,calibration[0],rows)
    return result


def main(live,seven):
    sink=np.loadtxt(seven/'l7/seed/sinks_epoch_00010.tsv')[4:7]
    native=[]
    common=[]
    for level,folder in ((6,live/'l6/seed'),(7,seven/'l7/seed')):
        for step,(pos,data,a,calibration,rows) in history(folder,level).items():
            native.extend(rows)
            kpc=16000*a
            selected=[x for x in rows if x['max_sigma']>20]
            print('native',level,step+1,len(selected),len(rows),
                  sum(x['start_max']>20 for x in rows),max(x['max_sigma'] for x in rows))
            if level==7 and step==4:
                index=''.join(map(str,np.floor((sink-.5)*64).astype(int)))
                print('birth grid',next(x for x in rows if x['cell']==index))
            for size in (5.,10.,20.):
                for name,center in [('site',sink),('central',np.full(3,.53125))]:
                    choose=(abs(pos-center)*kpc<size/2).all(1)
                    if not choose.any():
                        common.append(dict(level=level,step=step+1,center=name,kpc=size,
                                           density=0.,passes=False,count=0,mass=0.))
                        continue
                    row=measure(data,choose)
                    density=calibration*row['mass']*(kpc/size)**3
                    common.append(dict(level=level,step=step+1,center=name,kpc=size,density=density,
                                       passes=density>.1 and row['max_sigma']>20,**row))
    save('native.csv',native)
    assert len(common)==36
    # Keep empty regions in the table with undefined moments.
    save('common.csv',sorted(common,key=lambda x:-len(x)))


if __name__=='__main__':
    main(*map(Path,sys.argv[2:]))
