import json
from test_g451_first_rar import FirstProjectedRAR
from g451_first_rar import first_rar
from g451_z49_registration import registration
import sys
low_kind = sys.argv[1]
for phase in ('z39', 'z29', 'z24'):
    case=FirstProjectedRAR()
    case.setUp()
    try:
        for z in ('z39','z29','z24'):
            case.high(z,projected=z==phase,inclinations=(60,),outward=(60,))
        for z,job,plan,l,q in [('z39','80','81','401','402'),('z29','90','91','403','404')]:
            case.fixture.planner('l12-'+z,plan,'G451_L12_'+z.upper()+'_RUNS_SUBMITTED',
                                 **{'children.txt':f'l {l}\nq {q}\n'})
            case.node(case.analysis/f'g451_ic_resolution_register-{z}_{job}',
                      'G451_IC_RESOLUTION_'+z.upper()+'_SUBMITTED', case.fixture.stage_record,
                      **{'analysis_job.txt':str(int(job)+2)+'\n','z49-registration.json':json.dumps(dict(
                          l12=dict(kind='l12-'+z,state='ready',job=plan,writers=[l,q])))})
        action,_,_=first_rar(case.base,'99','10','23','90' if low_kind=='l12-z29-comparison' else '80','z39',low_kind)
        if action[0]=='register-from-l12':
            _,target,kind,low,high,_=action
        elif action[0]=='register':
            _,target,low,high,_=action
            kind='l12-z29'
        else:
            print(phase,action)
            continue
        next_action,_,_=registration(case.base,'98','10',kind,low,'l13-'+target,high,target=target)
        print(phase,action,next_action)
    finally:
        case.doCleanups()
