"""Decouple diagnostic IC mass labels from the permitted AMR depth."""
from pathlib import Path


def patch(path,pairs):
    file = Path(path)
    text = file.read_text()
    for old,new in pairs:
        assert text.count(old)==1,old
        text = text.replace(old,new)
    file.write_text(text)


patch('source/patch/lagRamses/init_part.f90',[
    ('trace_xyz(3),trace_w,trace_k','trace_xyz(3),trace_w,trace_k,trace_last'),
    ("""        if(hydro.or.levelmin/=8.or.(nlevelmax/=11.and.nlevelmax/=12))error stop 'G480 reader only'
        trace_w=2**(nlevelmax-levelmin)""",
     """        if(hydro.or.levelmin/=8.or.nlevelmax>18)error stop 'G480 DMO only'
        trace_last=levelmin-1
        do trace_i=levelmin,nlevelmax
           if(len_trim(initfile(trace_i))==0)cycle
           if(trace_i/=trace_last+1)error stop 'noncontiguous IC hierarchy'
           trace_last=trace_i
        enddo
        if(trace_last/=11.and.trace_last/=12)error stop 'unexpected IC top'
        if(myid==1)write(*,*)'G480_IC_TOP',trace_last,nlevelmax
        trace_w=2**(trace_last-levelmin)"""),
    ('if(ilevel==nlevelmax)then\n                             trace_xyz=',
     'if(ilevel==trace_last)then\n                             trace_xyz='),
    ('do lev=levelmin,nlevelmax\n        if(row(7)', 'do lev=levelmin,12\n        if(row(7)'),
    ('if(lev>nlevelmax)bad=bad+1','if(lev>12)bad=bad+1')])
patch('census.inc',[
    ('bins(8:12,8:12),counts(8:12,8:12)','bins(8:12,8:18),counts(8:12,8:18)'),
    ('nlevelmax>12','nlevelmax>18'),
    ('do b=8,nlevelmax','do b=8,12'),
    ('if(b>nlevelmax)','if(b>12)')])
