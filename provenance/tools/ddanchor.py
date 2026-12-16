"""Test DDO 154 projected-slope transfer between stellar normalizations."""
from pathlib import Path
import csv
import sys

import numpy as np
from ddflarenoise import CAPS, TAGS, classify, read, run, write


def audit(folder):
    records = []
    def collect(window, block, data):
        for cap in CAPS:
            for geometry in ('fixed','flare'):
                for i, label in enumerate(('natural','robust')):
                    for train,test in [('low','high'),('high','low')]:
                        def pair(tag, side):
                            return [data[tag,geometry,k,side][:,i] for k in [(0,0),('refit',cap)]]
                        pooled = [np.concatenate(a) for a in zip(*(pair(t,train) for t in TAGS))]
                        for source in (*TAGS,'pooled'):
                            fit = pooled if source=='pooled' else pair(source,train)
                            for target in TAGS:
                                rates = classify(*fit,*pair(target,test))
                                records.append([window,block,cap,geometry,label,train,test,source,target,*rates])

    old = run(folder,read('speeds'),audit_block=collect)
    control = [r[:2]+r[3:] for r in old if r[2]=='refit']
    with open('control.csv') as f:
        assert list(csv.reader(f))[1:]==[list(map(str,r)) for r in control]
    expected = {(w,b,c,g,i,s,t,a):rates for w,b,c,a,i,s,t,g,h,*rates in control if g==h}
    assert len(expected)==720 and len(records)==2880
    for row in records:
        if row[7]==row[8]:
            assert expected.pop(tuple(row[:8]))==row[9:]
    assert not expected
    write('cases','window block cap geometry image train test source target Q_correct Q_wrong H_correct H_wrong pass',records)
    summary, transfer = [], []
    for cap in CAPS:
        for geometry in ('fixed','flare'):
            for label in ('natural','robust'):
                sub = [r for r in records if r[2:5]==[cap,geometry,label]]
                for source in (*TAGS,'pooled'):
                    for target in TAGS:
                        part = [r for r in sub if r[7:9]==[source,target]]
                        assert len(part)==12
                        transfer.append([cap,geometry,label,source,target,sum(r[-1] for r in part),
                                         sum(r[10]>.05 for r in part),sum(r[12]>.05 for r in part),
                                         *np.mean([r[9:13] for r in part],axis=0)])
                for name,part,n in [('matched',[r for r in sub if r[7]==r[8]],36),
                                    ('shifted',[r for r in sub if r[7]!=r[8] and r[7]!='pooled'],72),
                                    ('pooled',[r for r in sub if r[7]=='pooled'],36)]:
                    assert len(part)==n
                    flags = {}
                    for r in part:
                        flags.setdefault((r[0],r[1],r[5]),[]).append(r[-1])
                    assert len(flags)==12 and all(len(v)==n//12 for v in flags.values())
                    wrong = sum(max(r[10],r[12])>.05 for r in part)
                    passed = sum(r[-1] for r in part)
                    abstain = np.mean([[1-r[9]-r[10],1-r[11]-r[12]] for r in part],axis=0)
                    summary.append([cap,geometry,label,name,n,passed,wrong,n-passed-wrong,
                                    sum(all(v) for v in flags.values()),*abstain])
    write('summary','cap geometry image mode n pass wrong_over_limit low_correct_only pass_all_of_12 mean_Q_abstain mean_H_abstain',summary)
    write('transfer','cap geometry image source target pass_of_12 Q_wrong_over H_wrong_over mean_Q_correct mean_Q_wrong mean_H_correct mean_H_wrong',transfer)


if __name__=='__main__':
    assert __debug__
    audit(Path(sys.argv[1]))
