"""Public catalogue metadata only. Save no spectra, cubelets or velocity maps."""
import csv
import io
from pathlib import Path
import sys
from urllib.parse import urlencode
from urllib.request import urlopen

out = Path(sys.argv[1])
out.mkdir()
services = dict(casda="https://casda.csiro.au/casda_vo_tools/tap/sync",
                cadc="https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
                nrao="https://data-query.nrao.edu/tap/sync")
targets = [("J124350",190.960790694053,-0.562425282446717),
           ("J124531",191.382418479966,-0.534336394866355)]
with (out/"queries.csv").open("x") as f:
    w = csv.writer(f,lineterminator="\n")
    w.writerow(("id","endpoint","query","status"))
    for name,ra,dec in targets:
        for key,base in services.items():
            if key == "casda":
                cols = "obs_collection,obs_id,obs_publisher_did,s_resolution,em_min,em_max,em_xel,quality_level,filename"
                where = f"1=CONTAINS(POINT('ICRS',{ra},{dec}),s_region) AND em_min<0.214 AND em_max>0.211 AND em_xel>1"
            elif key == "cadc":
                cols = "obs_collection,obs_id,obs_publisher_did,s_resolution"
                where = f"obs_collection='WALLABY' AND obs_publisher_did LIKE '%/source_data%' AND INTERSECTS(CIRCLE('ICRS',{ra},{dec},0.04),s_region)=1"
            else:
                cols = "obs_publisher_did,s_ra,s_dec,s_fov,em_min,em_max"
                where = f"1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{ra},{dec},0.35)) AND em_min<0.214 AND em_max>0.211"
            query = "SELECT TOP 1000 "+cols+" FROM ivoa.obscore WHERE "+where
            url = base+"?"+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query))
            tag = name+"_"+key
            try:
                with urlopen(url, timeout=25) as resp:
                    data = resp.read(2000001)
                assert len(data)<2000001
                if b"CannotGetJdbcConnectionException" in data:
                    state = "TAP database unavailable"
                else:
                    records = list(csv.reader(io.StringIO(data.decode("utf-8"))))
                    if not records or [s.lower() for s in records[0]]!=cols.split(","):
                        state = "Unexpected TAP response"
                    else:
                        assert len(records)<1001
                        state = str(len(records)-1)+" rows"
                        with (out/(tag+".csv")).open("x") as g:
                            csv.writer(g,lineterminator="\n").writerows(records)
            except OSError as exc:
                state = type(exc).__name__
            print(tag,state,flush=True)
            w.writerow((tag,base,query,state))
