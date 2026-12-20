"""Verify the continuation clock, both real step-160 dumps and all restart numbers."""
import json
from pathlib import Path
from peak_z49_leg import STEPS, ROUTES, deck, clock, boundary, check_clock, schedule


def reject(fn,*args):
    try:
        fn(*args)
    except (ValueError,AssertionError,KeyError):
        return 1
    raise RuntimeError("Incorrect input accepted")


template = Path("template.nml").read_text()
c = clock(Path("clock.log").read_text(),json.loads(Path("anchor.json").read_text()))
Path("clock.json").write_text(json.dumps(c,indent=2)+"\n")
rejected = 0
records = []
for site in ROUTES:
    other = "l_PP" if site=="q_PP" else "q_PP"
    root = Path(site)
    info = boundary(root,site,2,160,c)
    check_clock(8,160,info["epochs"],c)
    assert json.loads((root/"replay.json").read_text())==info
    rejected += reject(boundary,root,other,2,160,c)
    rejected += reject(boundary,root,site,2,320,c)
    for origin in ROUTES[site]:
        rejected += reject(schedule,other,origin,400)
        rejected += reject(schedule,site,origin,320)
        rejected += reject(schedule,site,origin,620)
        prev = 4 if origin==1796621 else 3
        for stop in STEPS[1:]:
            start,end,num = schedule(site,origin,stop)
            assert num==prev+1 and end==stop and start<end
            name = f"{origin}_{stop}.nml"
            txt = deck(template,site,origin,stop)
            assert txt.replace(f" nrestart={prev}\n"," nrestart=3\n").replace(
                f" nstepmax={stop+1}\n"," nstepmax=622\n").replace(
                f" foutput={stop}\n"," foutput=621\n")==template
            Path(name).write_text(txt)
            prev = num
            epochs = [c["scale_factors"][str(i)] for i in range(start+1,stop+1)]
            epochs.append(c["scale_factors"].get(str(stop+1),epochs[-1]+.00001))
            check_clock(start,stop,epochs,c)
            for j in (0,len(epochs)//2,-2):
                bad = epochs.copy()
                bad[j] += 1.e-8
                rejected += reject(check_clock,start,stop,bad,c)
            records.append(dict(site=site,producer=origin,start=start,stop=stop,
                                restart=num-1,output=num,epoch=epochs[-2],deck=name))
rejected += reject(deck,template.replace(" fbackup=1000000000"," fbackup=2"),"q_PP",1797577,400)
assert len(records)==20 and rejected==80
print(json.dumps(dict(real_replays=2,rejected=rejected,schedules=records),indent=2))
