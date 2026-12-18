"""Capture a failed leaf from the pinned run, and replay the archived solver object."""
from pathlib import Path
import json, math, re, shlex, subprocess, sys
build=Path('/gpfs/kjhan/RAR_QUMOND/builds/peak_dual_birth_1781639')
parent=Path('/gpfs/kjhan/RAR_QUMOND/runs/peak_disc_cdm_1781769')
fields=['cool','heat','cool_com','heat_com','metal']
fields=['nH','T2']+fields+[f+'_prime' for f in fields]


def compile_drivers():
    src=build/'source/patch/cuRamses'
    mod=(src/'cooling_module.f90').read_text()
    fine=(src/'cooling_fine.kjhan.f90').read_text()
    # Single thread/rank. Save metadata only, keep the iteration limit intact.
    mod=mod.replace('  logical :: verbose_cooling=.false.', '''  real(8)::capture_a=-1,capture_table=-1,capture_step_seconds=-1
  integer::capture_level=-1,capture_step=-1,capture_cells(1:nvector)
  logical :: verbose_cooling=.false.''')
    mod=mod.replace('\nend subroutine cmp_table','\n  capture_table=aexp\nend subroutine cmp_table')
    key="        write(*,*) 'Too many iterations in solve_cooling',iter,n"
    assert mod.count(key)==1
    mod=mod.replace(key,'''        if(n/=1.or.capture_level<3)error stop 33
        i=ind(1)
        open(91,file='cell.bin',form='unformatted',status='new',access='stream')
        write(91)table%n1,table%n2,X,cooling_varmax,nH(i),T2(i),zsolar(i),boost(i),dt
        write(91)table%nH,table%T2,table%cool,table%heat,table%cool_com,table%heat_com,table%metal, &
             table%cool_prime,table%heat_prime,table%cool_com_prime,table%heat_com_prime,table%metal_prime
        close(91)
        open(91,file='failure.txt',status='new')
        write(91,'(5(I0,1X),*(ES26.17E3,1X))')capture_step,capture_level,capture_cells(i),ncell,i, &
             capture_a,capture_table,X,cooling_varmax,nH(i),T2(i),zsolar(i),boost(i),dt, &
             capture_step_seconds,time(i)/time_max(i),tau(i)
        close(91)
'''+key)
    call="        if(cooling.and..not.neq_chem) &\n             call solve_cooling(nH,T2,Zsolar,boost,dtcool,delta_T2,nleaf)"
    assert fine.count(call)==1
    fine=fine.replace(call,'''        capture_a=aexp;capture_level=ilevel;capture_step=nstep_coarse
        capture_cells(:nleaf)=ind_leaf(:nleaf)
        capture_step_seconds=dtnew(ilevel)*scale_t
'''+call)
    Path('capture.f90').write_text(mod)
    Path('context.f90').write_text(fine)
    commands=[shlex.split(s) for s in (build/'make.log').read_text().splitlines() if s.startswith('mpiifx ') and (' -o ramses_final3d ' in s or s.endswith((' -o cooling_module.o',' -o cooling_fine.kjhan.o',' -o ramses.o')))]
    link,=[s for s in commands if 'ramses_final3d' in s]
    with open('commands.txt','w') as fp:
        def run(argv):
            print(shlex.join(argv),file=fp,flush=True)
            subprocess.run(argv,check=True)
        for name,new in [('cooling_module.o','capture'),('cooling_fine.kjhan.o','context'),('ramses.o','replay')]:
            command,=[s for s in commands if s[-1]==name]
            run(command[:command.index('-c')]+['-I'+str(build/'source/patch/lagRamses'),'-I'+str(build/'source/patch/cuRamses'),'-c',new+'.f90','-o',new+'.o'])
        for exe,repl in [('capture',{'cooling_module.o':'capture.o','cooling_fine.kjhan.o':'context.o'}),
                         ('replay',{'ramses.o':'replay.o'})]:
            run([repl.get(s,exe if s=='ramses_final3d' else s) for s in link])


def check():
    key='Too many iterations in solve_cooling'
    def failure(text):
        assert key in text and 'Run completed' not in text
        return list(map(float,text.split(key)[1].split()[:7]))
    old=(parent/'on/run.log').read_text()
    live=Path('on/run.log').read_text()
    assert failure(old)==failure(live)
    assert re.findall(r'(?:Main|Fine) step=.*',old)==re.findall(r'(?:Main|Fine) step=.*',live)
    keys='step level cell batch_size batch_index aexp table_aexp X varmax nH T2 Zsolar boost dt_seconds dtnew_scale_t fraction_at_500 tau_at_500'.split()
    values=list(map(float,Path('on/failure.txt').read_text().split()))
    assert len(keys)==len(values) and all(map(math.isfinite,values))
    record=dict(zip(keys,values))
    assert record['table_aexp']>0 and 0<record['fraction_at_500']<1
    data={}
    for v in (256,4):
        cases=[]
        for j in range(15):
            n=2**j
            p=subprocess.run(['./replay',str(n),str(v)],capture_output=True,text=True)
            Path(f'cell_{v}_{n}.log').write_text(p.stdout+p.stderr)
            assert p.returncode==0
            if key in p.stdout:
                if n==1 and v==256:
                    assert failure(p.stdout)==failure(old)
                assert 'FINISHED' not in p.stdout
                cases.append(dict(n=n,status='iteration_limit'))
            else:
                _,count,total,part,end=p.stdout.strip().split()
                assert _=='FINISHED' and int(count)==n and float(total)==record['dt_seconds']==float(part)*n
                cases.append(dict(n=n,status='ok',T2=float(end)))
        assert cases[-1]['status']=='ok'
        data[v]=cases
    assert data[256][0]['status']=='iteration_limit'
    print(json.dumps(dict(captured=record,by_varmax=data),indent=2,allow_nan=False))


if __name__=='__main__':
    {'compile':compile_drivers,'check':check}[sys.argv[1]]()
