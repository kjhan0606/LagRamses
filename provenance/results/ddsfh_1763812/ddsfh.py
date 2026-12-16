"""DDO 154 fixed halo work against photometric star formation timescales."""
import csv
import math
from pathlib import Path

# Zhang et al. 2012, https://arxiv.org/pdf/1111.3363#page=17
# Tables 1 and 3, DDO 154. Rate is a 13.7 Gyr mean, not present stellar mass.
distance, mstar, rate = 3.70, 0.835e7, 1.131e-3
bins = [(0.1,3.82,0.83),(1.,0.91,0.17),(13.7,1.,0.)]
tag = 'zhang_photometry'


def read(run,name):
    with (Path('provenance/results')/run/name).open() as f:
        return list(csv.DictReader(f))


def save(path,header,rows):
    with open(path,'w') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    scale = (4.04/distance)**2
    masses = {float(r['mstar']) for r in read('ddjointmass_1763220','fits.csv') if r['anchor']==tag}
    assert len(masses)==1 and math.isclose(masses.pop(),mstar*scale,rel_tol=1e-12)
    fits = [r for r in read('ddflarefit_1763421','fits_new.csv') if r['anchor']==tag]
    tests = [r for r in read('ddanchor_1763782','transfer.csv') if r['source']==r['target']==tag]
    assert len(fits)==10 and len(tests)==20
    life = rate*scale*13.7e9
    history, costs = [], []
    for years,b,err in bins:
        nominal = rate*scale*b
        formed = nominal*years*1e9
        history.append([years,b,err,nominal,formed,formed/life,mstar*scale,1-mstar*scale/life])
        for r in fits:
            cap,old = float(r['cap']),float(r['fraction'])
            assert 0 < old <= cap
            work = old*mstar*scale/0.6*1e49
            needed = [work/(formed*1e49)*b/u for u in (b+err,b,b-err)]
            assert 0<needed[0]<=needed[1]<=needed[2]
            assert math.isclose(needed[1]*formed*1e49,work,rel_tol=1e-12)
            passes = {p['image']:int(p['pass_of_12']) for p in tests if
                      p['geometry']==r['geometry'] and float(p['cap'])==cap}
            costs.append([years,r['geometry'],cap,old,r['core_kpc'],r['rms_kms'],work,*needed,
                          passes['natural'],passes['robust']])
    assert history[0][4]<history[1][4]<history[2][4]
    save('history.csv','lookback_Gyr b b_err sfr_msun_yr formed_msun share_lifetime present_msun implied_return',history)
    save('costs.csv','lookback_Gyr geometry original_cap original_fraction core_kpc rms_kms work_erg '
         'required_high_sfr required_nominal required_low_sfr natural_pass_of12 robust_pass_of12',costs)


if __name__=='__main__':
    assert __debug__
    main()
