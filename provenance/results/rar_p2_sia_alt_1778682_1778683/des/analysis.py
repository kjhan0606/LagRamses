"""Query optical image metadata only for fixed RAR candidates and a control."""
import csv
import io
import json
import math
import sys
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen
from xml.etree import ElementTree

from astropy.io.votable import parse_single_table

NAMES=('WALLABY J130311-172230','WALLABY J130323-172339','WALLABY J131331-160600')
SERVICES={
    'des_dr2': ('https://datalab.noirlab.edu/sia/des_dr2','73.4708333','-50.3763611'),
    'splus_dr1': ('https://datalab.noirlab.edu/sia/splus_dr1','335.0','0.0'),
}
FIELD_DEG=512*.262/3600
LIMIT=2*1024**2


def main():
    if len(sys.argv)!=2 or sys.argv[1] not in SERVICES:
        raise ValueError('Specify a supported optical survey')
    service=sys.argv[1]
    endpoint,control_ra,control_dec=SERVICES[service]
    with open('merged_audit.csv',newline='') as f:
        sources=list(csv.DictReader(f))
    source={r['name']:r for r in sources}
    if len(source)!=len(sources) or any(n not in source for n in NAMES):
        raise ValueError('Unexpected fixed input list')
    targets=[(n,source[n]) for n in NAMES]
    targets.append(('survey_documentation_control',dict(ra=control_ra,dec=control_dec)))
    report=[]
    limited=False
    for index,(name,row) in enumerate(targets):
        ra,dec=float(row['ra']),float(row['dec'])
        size_ra=FIELD_DEG/math.cos(math.radians(dec))
        url=endpoint+'?'+urlencode(dict(POS=f'{ra:.8f},{dec:.8f}',SIZE=f'{size_ra:.8f},{FIELD_DEG:.8f}',VERB=2))
        result=dict(name=name,url=url,status='not_attempted' if limited else 'unavailable')
        if not limited:
            try:
                with urlopen(url,timeout=90) as response:
                    if response.headers.get('Content-Length') and int(response.headers['Content-Length'])>LIMIT:
                        raise ValueError('Metadata exceeds size limit')
                    payload=response.read(LIMIT+1)
                if len(payload)>LIMIT:
                    raise ValueError('Metadata exceeds size limit')
                root=ElementTree.fromstring(payload)
                status=[node.attrib.get('value','') for node in root.iter()
                        if node.tag.split('}')[-1]=='INFO' and node.attrib.get('name','').upper()=='QUERY_STATUS']
                if not status or status[-1].upper()!='OK':
                    raise ValueError(f'VOTable query status: {status}')
                table=parse_single_table(io.BytesIO(payload)).to_table(use_names_over_ids=True)
                lookup={n.lower():n for n in table.colnames}
                if 'obs_bandpass' not in lookup:
                    raise ValueError('Missing obs_bandpass metadata')
                bands={}
                for item in table[lookup['obs_bandpass']]:
                    label=str(item).strip()
                    bands[label]=bands.get(label,0)+1
                filename=f'metadata_{index}.xml'
                Path(filename).write_bytes(payload)
                result.update(status='ok',file=filename,rows=len(table),bands=bands,
                              r_band_rows=sum(count for band,count in bands.items() if band.lower().startswith('r')),
                              column_names=table.colnames,query_status=status)
            except HTTPError as e:
                result.update(status='http_error',detail=str(e.code))
                if e.code==429:
                    limited=True
            except (URLError,TimeoutError,OSError,ValueError,KeyError,ElementTree.ParseError) as e:
                result.update(status='unavailable',detail=f'{type(e).__name__}: {e}')
            if index<len(targets)-1 and not limited:
                time.sleep(5)
        report.append(result)
    Path('inventory.json').write_text(json.dumps(dict(endpoint=endpoint,service=service,field_dec_deg=FIELD_DEG,
        query='Optical image metadata only; positive control and three fixed positions',results=report,
        limitations='SIA overlap is not measured pixel coverage or validated stellar photometry.'),indent=2)+'\n')


if __name__=='__main__':
    main()
