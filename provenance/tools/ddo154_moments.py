"""DDO 154 velocity moments on the fixed brightness footprint."""
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS


def load_profile(path):
    data = np.loadtxt(path)
    if (data.shape != (26,12) or not np.isfinite(data).all() or np.any(data<0)
            or not np.array_equal(data[:,0],np.arange(15,391,15))
            or np.max(abs(np.hypot(data[:,2],data[:,4])-data[:,6]))>.015):
        raise ValueError("Invalid Iorio rotation table")
    return data[:,[0,2,8]].T


def read_pair(path,valid,common):
    sky = WCS(fits.getheader(path),naxis=[1,2]).to_header(relax=True)
    values = []
    for order in (1,2):
        name = path.with_name(path.name.replace("X0_P_R",f"XMOM{order}"))
        with fits.open(name) as hdul:
            hdul.verify("exception")
            h = hdul[0].header
            data = hdul[0].data.squeeze()
            if (h["OBJECT"].strip()!="DDO154" or h["BUNIT"].strip()!="METR/SEC"
                    or h["VELREF"]!=2 or sky!=WCS(h,naxis=[1,2]).to_header(relax=True)
                    or np.isinf(data).any() or not np.array_equal(np.isfinite(data),valid)):
                raise ValueError(f"Invalid velocity map {name}")
            values.append(data[common].astype(float)/1000)
    if np.any(values[1]<0):
        raise ValueError("Negative line width")
    return values


def velocity(radius,x,sini,profile):
    r,vr,vd = profile
    cosine = np.divide(x,radius,out=np.zeros_like(radius),where=radius>0)
    return (sini*cosine*np.interp(radius,np.r_[0,r],np.r_[0,vr]),
            np.interp(radius,r,vd))


def decompose(weight,v,width,column,sample):
    """Apply conditional variance before and after beam and pixel sampling."""
    mass = column(weight)
    flux = sample(mass)
    if np.any(flux<=0) or not np.isfinite(flux).all():
        raise ValueError("Invalid projected flux")
    first = column(weight*v)
    squared = np.divide(first**2,mass,out=np.zeros_like(mass),where=mass>mass.max()*1e-13)
    mean = sample(first)/flux
    beam = sample(squared)/flux-mean**2
    los = sample(column(weight*v**2)-squared)/flux
    intrinsic = sample(column(weight*width**2))/flux
    if not np.isfinite([mean,beam,los,intrinsic]).all() or min(beam.min(),los.min(),intrinsic.min()) < -1e-6:
        raise ValueError("Invalid moment decomposition")
    return flux,(mean,np.maximum(beam,0),np.maximum(los,0),np.maximum(intrinsic,0))


def score(pair,prediction,rings,major):
    obs,disp = pair
    mean,beam,los,intrinsic = prediction
    offsets = {sign:float(np.mean(obs-sign*mean)) for sign in (1,-1)}
    total = np.sqrt(beam+los+intrinsic)

    def region(mask):
        def rms(values):
            return float(np.sqrt(np.mean(values[mask]**2)))

        return dict(pixels=int(mask.sum()),zero_width=int((disp[mask]==0).sum()),
                    velocity_rms={str(s):rms(obs-offsets[s]-s*mean) for s in offsets},
                    width_rms=rms(total-disp),observed_rms_width=rms(disp),
                    model_rms_width=rms(total),beam_var=float(beam[mask].mean()),
                    los_var=float(los[mask].mean()),intrinsic_var=float(intrinsic[mask].mean()))

    return dict(offset_kms={str(s):a for s,a in offsets.items()},all_pixels=region(rings>=0),
                major=region(major),minor=region(~major),
                rings=[dict(arcsec=120+30*j,**region(rings==j)) for j in range(7)])
