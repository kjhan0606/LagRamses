"""Recompute endpoint work and refit halos on fixed-mean and flared DDO 154 discs."""
import csv
import json
from pathlib import Path
import numpy as np
from ddwork import evaluate
from ddflare import flare,write
from ddcap import optimize,read


def main():
    cfg = json.loads(Path('source_contract.json').read_text())
    masses = {x['anchor']:float(x['mstar']) for x in read('fits')}
    transferred = []
    with open('fits_new.csv','w') as out,open('speeds.csv','w') as detail:
        a,b = [csv.writer(x,lineterminator='\n') for x in (out,detail)]
        a.writerow(['geometry']+list(read('parent')[0])[1:])
        b.writerow('geometry anchor cap radius_kpc qumond_kms model_kms difference_kms'.split())
        for tag,ms in masses.items():
            points = [x for x in read('forces') if x['mesh']=='1024' and x['anchor']==tag]
            avg = float(points[0]['mean_kpc'])
            starts = {x['case']:x for x in read('scan') if x['anchor']==tag and x['height']=='0.2'}
            for mode,profile in [('fixed',avg),('flare',flare)]:
                r,bar,q = np.array([[float(x[k]) for k in ('radius_kpc','B_'+mode,'Q_'+mode)]
                                    for x in points]).T
                for x in read('parent'):
                    if x['anchor']!=tag:
                        continue
                    cap,original = float(x['cap']),float(x['fraction'])
                    def ratio(profile,order):
                        work = evaluate(x,cfg,order,gas_profile=profile)
                        work[1] *= ms/cfg['stellar_mass_msun']
                        return work.sum()*.6/(ms*1e49)
                    np.testing.assert_allclose(ratio(None,32),original,rtol=1e-10)
                    value = ratio(profile,32)
                    np.testing.assert_allclose(value,ratio(profile,16),rtol=1e-4)
                    transferred.append([mode,tag,x['height'],cap,original,value,value/cap,int(value>cap)])
                optimize(avg,tag,ms,cfg,r,bar,q,starts,Prefix(a,mode),Prefix(b,mode),profile=profile)
    assert len(transferred)==60 and len(read('speeds'))==360
    write('transfer','geometry anchor parent_height cap original fraction fraction_over_cap exceeds',transferred)
    report = []
    for mode in ('fixed','flare'):
        for cap in (.01,.03,.05,.10,.20):
            prev = [x for x in transferred if x[0]==mode and x[3]==cap]
            new = [x for x in read('fits_new') if x['geometry']==mode and float(x['cap'])==cap]
            assert len(prev)==6 and len(new)==3
            for x in new:
                row = dict(x,height=avg)
                ew = evaluate(row,cfg,16,gas_profile=avg if mode=='fixed' else flare)
                ms = masses[x['anchor']]
                ew[1] *= ms/cfg['stellar_mass_msun']
                np.testing.assert_allclose(ew.sum()*.6/(ms*1e49),float(x['fraction']),rtol=1e-4)
                assert 0<float(x['fraction'])<=cap
            report.append([mode,cap,sum(x[-1] for x in prev),max(x[-2] for x in prev),
                           *[next(x['rms_kms'] for x in new if x['anchor']==tag)
                             for tag in ('sparc_m_l_0p5','KINGFISH','zhang_photometry')]])
    write('report','geometry cap original_exceeds max_ratio sparc_rms kingfish_rms zhang_rms',report)


class Prefix:
    def __init__(self,writer,mode):
        self.writer,self.mode = writer,mode

    def writerow(self,row):
        self.writer.writerow([self.mode,*row[1:]])


if __name__=='__main__':
    main()
