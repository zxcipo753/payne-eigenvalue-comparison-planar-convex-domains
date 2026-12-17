"""Consistency checks of the diagnostics. No eigenvalue enclosures."""
from pathlib import Path
from collections import Counter
import json,sys
root=Path(__file__).resolve().parent/'diagnostics'

def update_geometry(a):
    from free_shape import np,curve,simple
    p=a['params']
    x=np.array(p['coefficients'])
    b,e=curve(p['c'],p['deg'],x)
    p.update(polyline_simple=bool(simple(b)),endpoint_error=float(e),
             area=float(.5*np.sum((np.conj(b)*np.roll(b,-1)).imag)))

def main(recalculate=False):
    high=[]
    for g in (0,1):
        file=root/('free_%d.jsonl'%g)
        rows=[json.loads(l) for l in file.read_text().splitlines()]
        assert len(rows)==64
        for i in range(0,64,2):
            a,b=rows[i:i+2]
            assert a['params']['coefficients']==b['params']['coefficients']
            if recalculate:
                update_geometry(b)
                for key in ('polyline_simple','endpoint_error','area'):
                    a['params'][key]=b['params'][key]
            for trial in (a,b):
                d=trial['D'];v=trial['B'];p=trial['params']
                assert 0<d[0] and 0<v[0] and sorted(d)==d and sorted(v)==v
                assert len(d)==13 and len(v)==12 and p['endpoint_error']<1.e-9
                assert p['area']>0
                assert abs(trial['min_even_ratio']-min(v[j-1]/d[j] for j in range(2,13,2)))<1.e-12
            assert b['params']['p']==9
            high.append(b)
        if recalculate:
            file.write_text(''.join(json.dumps(t,separators=(',',':'),allow_nan=False)+'\n' for t in rows))
    ok=[b for b in high if b['params']['polyline_simple']]
    print(len(high),'pairs. Screened', len(ok),'simple. Largest closure error',
          max(b['params']['endpoint_error'] for b in high))
    print('Minimum overall', min(b['min_even_ratio'] for b in high))
    for k in range(2,13,2):
        print('k',k,'minimum among screened curves',
              min((b['B'][k-1]/b['D'][k],b['params']['c'],b['params']['mode'],b['params']['index']) for b in ok))
    fine=[json.loads(l) for l in (root/'free_refined.jsonl').read_text().splitlines()]
    assert len(fine)==6
    for k,a in zip(range(2,13,2),fine):
        score=lambda t:t['B'][k-1]/t['D'][k]
        b=min(ok,key=score)
        assert b['params']['coefficients']==a['params']['coefficients']
        assert a['params']['dense_screen'] and a['params']['dense_residual']<1.e-9
        assert a['params']['p']==11 and a['params']['index']==k and score(a)>1
        assert abs(score(a)-score(b))<.00003
    print('Six degree-11 checks passed.')
    print('Gap controls' ,min((b['B'][1]-b['D'][1])/b['D'][0] for b in ok),
          max((b['D'][2]-b['D'][1])/b['D'][0] for b in ok))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    main('--recompute-boundary' in sys.argv)
