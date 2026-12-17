"""Higher-degree checks for candidates retained by check_free.py."""
from free_shape import Search, OUT, save, curve, simple, np
import json

def main():
    h=[]
    for j in (0,1):
        data=[json.loads(l) for l in (OUT/f'free_{j}.jsonl').read_text().splitlines()]
        for b in data[1::2]:
            if b['params']['polyline_simple']:h.append(b)
    with (OUT/'free_refined.jsonl').open('w') as fp:
        for k in range(2,13,2):
            obj=lambda b:b['B'][k-1]/b['D'][k]
            b=min(h,key=obj);p=b['params']
            x=np.array(p['coefficients'])
            z,e=curve(p['c'],p['deg'],x,n=10000)
            hi=Search(p['c'],p=11,q=22,nt=2,maxh=1.15,tail=16.,deg=p['deg'])
            a=hi.record(x)
            a['params'].update(index=k,dense_screen=bool(simple(z)),dense_residual=e)
            save(a,fp)
            print('degree check',k,p['c'],obj(b),obj(a),a['params']['dense_screen'],e,flush=True)
            del hi
if __name__=='__main__':main()
