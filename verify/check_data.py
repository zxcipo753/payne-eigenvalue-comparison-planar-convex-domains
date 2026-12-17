"""Read-only cross-checks of the exploratory data snapshot. No scientific packages."""
import json
import math
from pathlib import Path
from collections import Counter

DATA = Path(__file__).resolve().parent / 'data'


def rows(stem):
    with (DATA / (stem+'.jsonl')).open() as f:
        return [json.loads(line) for line in f]


def close(x, y, tol=2e-12):
    return math.isclose(x, y, rel_tol=tol, abs_tol=tol)


def geometric_key(r):
    omitted = {'nodes','n','components','cells','core_components'}
    return (r['shape'],r['dim'],json.dumps({k:v for k,v in r['params'].items()
                                           if k not in omitted}, sort_keys=True))


def params(r, keys):
    return tuple(r['params'][k] for k in keys)


def check():
    beams = rows('beams')
    assert len(beams)==12
    for row in beams:
        for label in ('forward','pair','reversed'):
            a,b,c = row[label]
            assert b>0 and close(a-b,c)
            assert c>0 if label=='pair' else c<0
    shape = rows('shape_branches')
    assert len(shape)==4095
    for row in shape:
        assert close(row['B']-row['D'],row['gap'])
        if row['p']==1:
            assert abs(row['gap'])<1e-7
        else:
            assert row['gap']>=-1e-7

    records = {p.stem:rows(p.stem) for p in sorted(DATA.glob('*.jsonl'))
               if p.stem not in ('beams','shape_branches')}
    # Retain a single interval as a negative control. Each refinement counts as a run.
    spectra = [(key,row) for key,a in records.items() for row in a]
    assert len(spectra)==1993
    assert sum(r['dim']==1 for _,r in spectra)==1
    below = Counter()
    grids, rings, lobes = set(),set(),set()
    for key,r in spectra:
        d,b,k = r['D'],r['B'],r['kmax']
        assert len(d)==k+1 and len(b)==k
        for a in (d,b):
            assert a[0]>0 and all(map(math.isfinite,a)) and a==sorted(a)
        if 'P' in r:
            assert len(r['P'])==len(r['pointed_ratios'])==k
            assert all(close(x/y,z) for x,y,z in zip(r['P'],d[1:],r['pointed_ratios']))
        ratios = [(b[j-1]/d[j],j) for j in range(2,k+1,2)]
        ratio,j = min(ratios)
        assert close(r['ratio2'],b[1]/d[2])
        assert close(r['min_even_ratio'],ratio)
        assert r['argmin_even']%2==0 and 2<=r['argmin_even']<=k
        assert close(ratio,dict((jj,x) for x,jj in ratios)[r['argmin_even']])
        if ratio>=1-1e-8:
            continue
        below[key]+=1
        if key.startswith('grid'):
            assert j<=8
            grids.add(geometric_key(r))
        elif key in ('ring_30_18','ring_refined'):
            assert r['shape']=='two channels' and j<=8
            rings.add(params(r,'qcb'))
        elif key=='lobes_70':
            assert j==4
            lobes.add(params(r,'cb'))
        else:
            assert key=='separated' and r['dim']==1 and j==2 and .909<ratio<.910

    for d,n in [(2,60),(3,11)]:
        fine = records[f'spline{d}_{n}']
        assert all(row['min_even_ratio']>1 for row in fine)
        assert {g for g in grids if g[1]==d}<={geometric_key(row) for row in fine}
    fine = records['ring_hp_11_1.85']
    assert all(row['min_even_ratio']>1 for row in fine)
    assert len(rings)==7 and rings<={params(row,'qcb') for row in fine}
    strip = records['strip_11_1.3_2_16.0']
    assert all(row['min_even_ratio']>1 for row in strip)
    assert lobes=={(.95,0.)} and lobes<={params(row,'cb') for row in strip}
    zero = next(row for row in strip if params(row,'cb')==(0.,0.))
    ball = next(row for row in records['separated'] if row['shape']=='ball' and row['dim']==2)
    for kind in ('D','B'):
        assert all(close(x,y,1e-8) for x,y in zip(zero[kind],ball[kind]))
    near = next(row for row in strip if params(row,'cb')==(.999,0.))
    assert 1<near['ratio2']<1.000002
    print('PASS data snapshot:',len(spectra)-1,'Euclidean spectral runs, 1 interval control,',
          len(shape),'Taylor and',len(beams),'packet rows.')
    print('Apparent even-index reversals by file at tolerance 1e-8:',dict(below))
    print('Cross-checked geometric parameters for',len(grids),'grid,',
          len(rings),'annular and',len(lobes),'rational shapes.')
    print('Finest corresponding independent screens give positive gaps. These are not enclosures.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    check()
