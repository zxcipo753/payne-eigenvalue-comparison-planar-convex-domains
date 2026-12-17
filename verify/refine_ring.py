"""Refine every subunit result in the annular Fourier screen."""
from ring import *
import json

def main():
    src=[json.loads(l) for l in (OUT/'ring_30_18.jsonl').open()]
    selected=[d for d in src if d['min_even_ratio']<1 or d['ratio2']<1.035]
    print(len(selected),'cases including',sum(d['min_even_ratio']<1 for d in selected),'below one',flush=True)
    with (OUT/'ring_refined.jsonl').open('w') as fp:
        for m,n in ((60,23),(120,30),(210,36)):
            for x in selected:
                p=x['params']
                if m>120 and p['c']<.95:continue
                s=time.time()
                d=ring(x['shape'],p['q'],p['c'],p['b'],m,n)
                print(m,p['q'],p['c'],p['b'],round(time.time()-s,2),round(d['ratio2'],8),round(d['B'][3]/d['D'][4],8),d['min_even_ratio'],flush=True)
                save(d,fp)
if __name__=='__main__':main()
