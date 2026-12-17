from spectra import *
from scipy import sparse as sp
from scipy.sparse.linalg import eigsh
def build(A,N,buckling,parity=None):
    a=A**-2;f=(1+a)/2;g=(a-1)/4
    w1=[1] if not buckling else [f,g]
    w2=[f,g] if not buckling else [f*f+2*g*g,2*f*g,g*g]
    ll=[];mm=[]
    order=int(buckling)+1
    d={}
    for l in range(order,N+1):
        for m in range(-l+order,l-order+1,2):
            if parity!=None and (l+m)%2!=parity:continue
            d[l,m]=len(d)
            ll.append(l);mm.append(m)
    def mat(energy):
        data=[];ii=[];jj=[]
        w=w2 if energy else w1
        for (l,m),idx in d.items():
            for r,j in ([(0,4*(l+1))] if energy else [(0,1/l+1/(l+2)),(-2,-1/l),(2,-1/(l+2))]):
                for u in range(1-len(w),len(w)):
                    b=d.get((l+r,m+2*u))
                    if b is None:continue
                    data.append(w[abs(u)]*j);ii.append(idx);jj.append(b)
        return sp.csc_matrix((data,(ii,jj)),(len(d),)*2)
    return mat(True),mat(False)
def ev(A,N,k):
    out=[]
    for mode in (False,True):
        G,H=build(A,N,mode)
        out.append(np.sort(eigsh(G,M=H,k=k+4,sigma=0,return_eigenvectors=False,tol=2.e-10)))
    return out[0],out[1]
from verify_ellipses import F,count
from pathlib import Path
import json,sys,time

bounds={2:1.17,4:1.22,5:1.18,6:1.16,7:1.29,8:1.15,9:1.21,10:1.21,11:1.12,
        12:1.08,13:1.19,14:1.2,15:1.14,16:1.15,17:1.08,18:1.18,19:1.1,20:1.16}
def certify(k,ratio):
    x=1.; r=F(str(ratio))
    rows=[]
    for i in range(1000):
        N=max(22,int(2.4*max(k,2*x)+4),int(3.4*x+12))
        D,B=ev(x,N,k)
        t0=D[k]*ratio
        if t0<9.2695:
            cut=int(np.ceil(np.sqrt(D[k])*x))+7
            while count(F(str(x)),F('9.27')/r,False,cut)<k+1:cut+=3
            return dict(bound=str(ratio),rows=rows,tail=cut)
        t=np.ceil(t0*10050)/10000 if B[k-1]>t0*1.06 else np.ceil(t0*1000005)/1000000
        if B[k-1]<=t:
            print('rejected ratio',ratio,'k',k,'index',i,'A',x,'numerical',B[k-1]/D[k],flush=True)
            return None
        X=F(str(x));T=F(str(t));L=int(np.ceil(np.sqrt(D[k])*x))+6
        while count(X,T/r,False,L)<k+1:
            L+=3
            if L>N+12:raise ArithmeticError((k,x,L,t,'dir'))
        scale=(B[k-1]/t)**.79-1
        y=round(x*(1+min(scale,.31)),6)
        while True:
            M=int(np.ceil(np.sqrt(t)*y))+5
            Y=F(str(y))
            b=count(Y,T,True,M)
            if b>=k and y-x<x*.02:
                M+=6
                b=count(Y,T,True,M)
            if b<k:break
            y=round(x+.72*(y-x),7)
            if y-x<1.e-6:
                print('stalled',k,x,M,t,flush=True)
                return None
        rows.append([str(y),str(t),L,M])
        x=y
    raise ArithmeticError(k)
if __name__=='__main__':
    file=Path(__file__).with_name('ellipse_cert.json')
    res={}
    if len(sys.argv)>1 and file.exists():res=json.loads(file.read_text())
    for k in (map(int,sys.argv[1:]) if len(sys.argv)>1 else bounds):
        start=time.monotonic()
        r=bounds[k]
        while True:
            out=certify(k,r)
            if out:break
            r=round(r-.005,4)
            assert r>=1.04
        print('finished',k,r,'rows',len(out['rows']),'last',out['rows'][-1],out['tail'],time.monotonic()-start, flush=True)
        res[str(k)]=out
        file.write_text(json.dumps(res,indent=2)+'\n')
