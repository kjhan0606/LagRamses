"""Review optical counterparts of independent high-resolution H I detections."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

from astropy import units as u
from astropy.coordinates import SkyCoord
from matplotlib.backends.backend_pdf import PdfPages
from mocpy import MOC
import numpy as np
from PIL import Image

from rar_paper2_wallaby_counterparts import crossmatch, sheet_panel, plt
from rar_paper2_wallaby_optical_preview import fetch


def read(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    columns=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=columns,lineterminator='\n');writer.writeheader();writer.writerows(rows)


def decaps_preview(source,destination):
    beam=float(source['beam_major_arcsec'])
    fov=max(180.,float(source['mask_span_beams'])*beam+4*beam)/3600.
    url='https://alasky.cds.unistra.fr/hips-image-services/hips2fits?'+urlencode(dict(
        hips='CDS/P/DECaPS/DR2/color',width=512,height=512,projection='TAN',coordsys='icrs',
        fov=f'{fov:.8f}',ra=source['ra'],dec=source['dec'],format='jpg'))
    row=dict(name=source['name'],url=url,file='',bytes=0,sha256='',status='unavailable',detail='')
    try:
        with urlopen(url,timeout=60) as stream:
            data=stream.read(2*1024**2+1)
        if len(data)>2*1024**2 or not data.startswith(b'\xff\xd8'):
            raise ValueError('Unexpected JPEG response')
        with Image.open(io.BytesIO(data)) as image:
            if image.size!=(512,512) or not np.any(np.asarray(image)):
                raise ValueError('Empty or invalid preview')
        filename=source['name'].replace(' ','_')+'_DECaPS2.jpg'
        (destination/filename).write_bytes(data)
        row.update(file=filename,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),status='downloaded')
    except (HTTPError,OSError,ValueError) as error:
        row['detail']=str(error)
    return row


def main(args):
    frame={r['name']:r for r in read(args.frame) if r['disposition']=='review_imaging'}
    if len(frame)!=55:raise ValueError('Registered independent frame changed')
    audits={};hi={}
    for parent in (args.first,args.retry):
        for row in read(parent/'map_audit.csv'):
            if row['name'] not in audits or row['status']=='measured':audits[row['name']]=row
        for row in read(parent/'manifest.csv'):
            if row['name'] not in hi or row['status']=='downloaded':hi[row['name']]=dict(row,map_dir=str(parent/'maps'))
    if set(audits)!=set(frame) or set(hi)!=set(frame):raise ValueError('Merged map identities incomplete')
    write(Path('merged_audit.csv'),list(audits.values()));write(Path('merged_manifest.csv'),list(hi.values()))
    rows=[dict(r,qflag=frame[r['name']]['qflag']) for r in audits.values() if r['status']=='measured']
    sky=SkyCoord([float(r['ra']) for r in rows]*u.deg,[float(r['dec']) for r in rows]*u.deg,frame='icrs')
    radius=np.array([float(r['mask_span_beams'])*float(r['beam_major_arcsec'])/2 for r in rows])*u.arcsec
    ring=sky[:,None].directional_offset_by(np.arange(8)[None,:]*45*u.deg,radius[:,None])
    mocs=[MOC.from_fits(args.dr10/f'{band}.fits') for band in 'grz']
    centre=np.logical_and.reduce([m.contains_skycoords(sky) for m in mocs])
    perimeter=np.logical_and.reduce([m.contains_skycoords(ring).all(axis=1) for m in mocs])
    decaps=MOC.from_fits(args.decaps).contains_skycoords(sky)
    primary=[float(r['qflag'])==0 and float(r['corrected_span_i0_beams'])>=6 for r in rows]
    footprints=[dict(name=r['name'],team_release=r['team_release'],qflag=r['qflag'],primary_priority=int(primary[i]),
                     dr10_centre=int(centre[i]),dr10_ring8=int(perimeter[i]),decaps_centre=int(decaps[i])) for i,r in enumerate(rows)]
    write(Path('footprint.csv'),footprints)
    optical_dir=Path('previews');optical_dir.mkdir();decaps_dir=Path('decaps');decaps_dir.mkdir()
    opt=[];alt=[];legacy_limited=False;decaps_limited=False
    for i,source in enumerate(rows):
        if not primary[i]:continue
        if centre[i]:
            if legacy_limited:
                row=dict(name=source['name'],status='not_attempted_rate_limit',detail='Previous HTTP 429')
            else:
                row=fetch(source,optical_dir)
                legacy_limited='429' in row['detail']
                if not legacy_limited:time.sleep(8)
            opt.append(row)
            print(source['name'],'DR10',row['status'],flush=True)
        elif decaps[i]:
            if decaps_limited:
                row=dict(name=source['name'],status='not_attempted_rate_limit',detail='Previous HTTP 429')
            else:
                row=decaps_preview(source,decaps_dir)
                decaps_limited='429' in row['detail']
                if not decaps_limited:time.sleep(4)
            alt.append(row)
            print(source['name'],'DECaPS2',row['status'],flush=True)
    if opt:write(Path('manifest.csv'),opt)
    else:Path('manifest.csv').write_text('name,status,detail\n')
    if alt:write(Path('decaps_manifest.csv'),alt)
    else:Path('decaps_manifest.csv').write_text('name,status,detail\n')
    opt_by_name={r['name']:r for r in opt}
    results,matches=crossmatch(rows,read(args.xsc),opt_by_name)
    rendered=[i for i,r in enumerate(rows) if opt_by_name.get(r['name'],{}).get('status')=='downloaded']
    with PdfPages('optical_hi_review.pdf') as pdf:
        for start in range(0,len(rendered),9):
            fig=plt.figure(figsize=(11.1,11.3));fig.subplots_adjust(left=.01,right=.99,bottom=.01,top=.955,wspace=.015,hspace=.015)
            fig.suptitle('High-resolution counterpart review | H I contours 0.5, 1, 2 M☉ pc⁻² | + H I centre | ○ XSC',fontsize=11)
            for position,i in enumerate(rendered[start:start+9],1):
                r=rows[i];name=r['name'];receipt=hi[name]
                sheet_panel(fig,position,r,matches[i],opt_by_name[name],receipt,optical_dir,Path(receipt['map_dir']))
            pdf.savefig(fig,dpi=125);fig.savefig(f'sheet_{start//9+1:02d}.png',dpi=110);plt.close(fig)
    print('Measured H I',len(rows),'primary imaging priorities',sum(primary))
    print('Primary Legacy grz coverage',sum(p and c for p,c in zip(primary,centre)),'Legacy previews',len(rendered))
    print('Primary alternative DECaPS2 previews',sum(r['status']=='downloaded' for r in alt))
    print('Unique XSC matches',sum(r['xsc_matches_45']==1 and r['xsc_matches_120']==1 for r in results))
    print('No resolved velocities requested; visual associations still require review.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('frame','first','retry','dr10','decaps','xsc'):
        parser.add_argument(name,type=Path)
    main(parser.parse_args())
