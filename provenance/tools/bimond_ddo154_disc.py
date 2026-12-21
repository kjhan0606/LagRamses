"""Native rational BIMOND versus the QUMOND-equivalent branch on prescribed DDO 154 discs."""
import argparse
import ctypes as c
import csv
import json
from pathlib import Path

import numpy as np

from analyze_qumond_spherical_reference import UNITS_TIME_S
from ngc2403_fr02_periodic_boxes import KPC_CM, disc_source, phantom_rhs, poisson, ring_speeds

# Previously used outer measured radii. No velocity values enter this test.
RADII=np.arange(120.,301.,15.)*4040*np.pi/648000
FRACTIONS=(0.,.25,1.)


def full_cube(octant):
    result=octant
    for axis in range(3): result=np.concatenate((np.flip(result,axis=axis),result),axis=axis)
    return np.asfortranarray(result)


def native(kernel,rho,fraction,a0):
    n=len(rho)
    ordinary=np.empty(rho.shape,order='F'); difference=np.empty(rho.shape,order='F')
    count,status,residual=c.c_int(),c.c_int(),c.c_double()
    kernel(c.byref(c.c_int(n)),rho,np.asfortranarray(fraction*rho),c.byref(c.c_double(a0)),
           ordinary,difference,c.byref(count),c.byref(residual),c.byref(status))
    result=dict(iterations=count.value,status=status.value,residual=residual.value)
    if status.value!=0 or not 0<=residual.value<=1.e-9: return result,None,None
    if not np.isfinite(ordinary).all() or not np.isfinite(difference).all():
        raise ValueError('Nonfinite converged rational potential')
    return result,ordinary,difference


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library',type=Path)
    parser.add_argument('source',type=Path)
    parser.add_argument('--box',type=float,required=True)
    parser.add_argument('--mesh',type=int,required=True)
    args=parser.parse_args()
    box,n=args.box,args.mesh
    assert (box,n) in ((20.,64),(20.,128),(40.,128),(40.,256),(80.,256))
    contract=json.loads((args.source/'source_contract.json').read_text())
    stars,gas=(np.loadtxt(args.source/p,skiprows=1) for p in ('star_profile_code.dat','hi_profile_code.dat'))
    length=contract['unit_length_cm']; rho_unit=contract['unit_density_g_cm3']
    np.testing.assert_allclose(length/KPC_CM,64.,rtol=1.e-13)
    assert contract['stellar_mass_to_light']==.5 and contract['gas_exp_scaleheight_code']==.2/64
    assert box/2>contract['gas_taper_end_code']*64 and max(RADII)<box/2
    a0=1.2e-8/(length/UNITS_TIME_S**2)
    scale=box/64.
    dx=scale/n
    make_rhs,masses=disc_source(stars,gas,contract,.5,n//2,dx=dx)
    rhs=make_rhs()
    phi=poisson(rhs.copy(),2,dx=dx)
    # The native solver uses a unit cube. Keep the potential unit fixed,
    # transform its Laplacian source by scale squared and a0 by scale.
    rho=full_cube(rhs*(scale**2/(4*np.pi)))
    native_mass=rho.sum()/n**3/scale**2 * (box*KPC_CM)**3*rho_unit/1.98847e33
    np.testing.assert_allclose(native_mass,sum(masses),rtol=2.e-13)
    kernel=c.CDLL(str(args.library.resolve())).bimond_rational_grid_
    array=np.ctypeslib.ndpointer(dtype=np.float64,ndim=3,flags=('F_CONTIGUOUS','ALIGNED'))
    integer,real=c.POINTER(c.c_int),c.POINTER(c.c_double)
    kernel.argtypes=[integer,array,array,real,array,array,integer,real,integer]; kernel.restype=None
    def speed(potential): return ring_speeds(potential,RADII,length,UNITS_TIME_S,dx=dx)
    vbar=speed(phi)
    rows=[]; summary=[]
    full_newton=full_cube(phi)
    for fraction in FRACTIONS:
        # The co-spatial twin fraction is an explicit diagnostic, not a
        # cosmological abundance or a fitted RAR parameter. At f=1 the
        # difference source vanishes in both nonrelativistic branches.
        diff=(1-fraction)*phi
        source=(1-fraction)*rhs
        phantom_rhs(diff,a0,source,dx=dx)
        q=poisson(source,2,dx=dx)+fraction*phi
        v_q=speed(q)
        result,ordinary,difference=native(kernel,rho,fraction,a0*scale)
        result.update(fraction=fraction)
        if ordinary is not None:
            sum_potential=2*ordinary-difference
            expected=(1+fraction)*full_newton
            error=sum_potential-expected; error-=error.mean()
            result['sum_potential_relative_l2']=float(np.linalg.norm(error.ravel())/np.linalg.norm(expected.ravel()))
            if result['sum_potential_relative_l2']>1.e-11:
                raise ValueError('Unit-scaled Newtonian sum verification failed')
            # Reflection is a property of the prescribed baryon and twin sources.
            for axis in range(3):
                difference_error=ordinary-np.flip(ordinary,axis=axis)
                if np.linalg.norm(difference_error.ravel())/np.linalg.norm(ordinary.ravel())>1.e-8:
                    raise ValueError('The native force solution broke source reflection symmetry')
            v_r=speed(ordinary[n//2:,n//2:,n//2:])
            if fraction==1:
                np.testing.assert_allclose(v_r,vbar,rtol=1.e-11,atol=0)
                np.testing.assert_allclose(v_q,vbar,rtol=1.e-11,atol=0)
            result.update(min_rational_over_qumond=float(min(v_r/v_q)),max_rational_over_qumond=float(max(v_r/v_q)))
            for radius,baryon,simple,rational in zip(RADII,vbar,v_q,v_r,strict=True):
                rows.append(dict(radius_kpc=radius,fraction=fraction,bar_kms=baryon,
                                 opposite_eh_kms=simple,positive_eh_kms=rational))
        summary.append(result)
        print(result,flush=True)
    with Path('curves.csv').open('x') as f:
        writer=csv.DictWriter(f,fieldnames=['radius_kpc','fraction','bar_kms','opposite_eh_kms','positive_eh_kms'])
        writer.writeheader(); writer.writerows(rows)
    Path('summary.json').write_text(json.dumps(dict(box_kpc=box,mesh=n,stellar_mass_msun=masses[0],
                                                  gas_mass_msun=masses[1],results=summary),indent=2,allow_nan=False)+'\n')
    if len(rows)!=len(FRACTIONS)*len(RADII) or any(item['status']!=0 for item in summary):
        raise RuntimeError('At least one native rational disc field failed to converge')


if __name__=='__main__': main()
