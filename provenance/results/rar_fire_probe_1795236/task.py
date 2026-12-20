import sys
sys.path.insert(0,'.')
from remote import BASE, RUNS, Remote
import h5py
with open("ranges.tsv","x") as log:
    for name in RUNS:
        for suffix in ("track/host_coordinates.hdf5","output/snapshot_600.hdf5"):
            url=BASE+name+'/'+suffix
            print(url,flush=True)
            with Remote(url,log,32*1024**2) as stream,h5py.File(stream,'r') as f:
                if suffix.startswith("track"):
                    print(list(f))
                    for key in f:
                        if key.endswith("position") and f[key].shape[0]<=601:
                            print(key,f[key].shape,f[key][-1])
                else:
                    a=f['Header'].attrs
                    for key in ('Time','HubbleParam','BoxSize','NumPart_ThisFile','NumFilesPerSnapshot','MassTable','Redshift'):
                        print(key,a[key])
                    print(list(f))
                    for k in ('PartType0','PartType1','PartType2','PartType4'):
                        for d in ('Coordinates','Masses'):
                            if d in f[k]:
                                t=f[k][d]
                                print(k,d,t.shape,t.dtype,t.chunks,t[0])
            print('done',flush=True)
