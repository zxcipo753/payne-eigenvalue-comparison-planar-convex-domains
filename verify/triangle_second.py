"""Search the triangle certificate. Exact checks run separately."""
from unconditional import np,eigh,phival,njit,ceil,json,Path,lru_cache
from verify_all_triangles import (verify,affine_forms,FACTOR,TIME,DEG,CELLS)
tab=np.asarray(json.loads(Path(__file__).with_name("unconditional_cert.json").read_text())["table"])/1000

@lru_cache(None)
def mf(k):
    n,D=affine_forms(k)
    out=np.zeros((4,n,n))
    for i,j,*v in D:out[:,i,j]=out[:,j,i]=v
    return out
@njit(cache=True)
def ev(v,c,L):
    l=np.min(v)
    if np.min(c)<1.e-7:return l,l
    n=len(v)
    D=c*(n/(2*L))**2
    out=np.empty(2)
    for k in range(2):
        h=max(1000.,l+3000.)
        for _ in range(27):
            s=(l+h)*.5
            cnt=0
            z=0.
            for j in range(n):
                t=(v[j]-s)/D[j]
                if t<=-9.8696:cnt=3;break
                x=t/(1+t/9.8696)/6
                a=(1+2*x)*D[j];b=(-1+x)*D[j]
                if j==0:z=a
                else:
                    d=z+a
                    if d<0:cnt+=1
                    if d==0 or cnt>k:cnt=3;break
                    z=a-b*b/d
            if cnt<=k:l=s
            else:h=s
        out[k]=l
    return out[0],out[1]
def upper(A,r,k):
    a,b,c,d=mf(k)
    return eigh(a*(1/A**2+r**2)+b-r*c,d,subset_by_index=(2,2),eigvals_only=True)[0]

@njit(cache=True)
def trial_bound(y,Z,t,tab,x,d):
    n=len(y);A=Z
    vx=np.empty(n);vy=np.empty(n);cx=np.empty(n);cy=np.empty(n)
    for i in range(n):
        w=A*(1.-i/n);h=y[i]
        u=(t+x)*w*w;v=(t+d)*h*h
        if max(u,v)>318:return (-1.e6,0.,0.)
        vx[i]=min(phival(tab,0,v),phival(tab,1,v))/h**4
        vy[i]=min(phival(tab,0,u),phival(tab,1,u))/w**4
        cx[i]=x+9.8696/(2*h*h);cy[i]=d
    j,r=ev(vx,cx,A);k,s=ev(vy,cy,1.)
    return min(r+k,j+s),j,r

@njit(cache=True)
def probe_(Z,a,b,t,tab,n):
    y=np.empty(n)
    for i in range(n):
        p=(i+1)/n
        q=i/n
        y[i]=min(1.,p/max(1.e-10,a),(1-q)/(1-b))
    start=t*t/72.
    opt=-1.e6;u=v=0.;j=r=0.
    for x,d in [(1.,5.),(2.75,7.5),(-1.,3.),(4.,11.),(4.,15.),(7.,25.),(-3.,1.)]:
        f,l,h=trial_bound(y,Z,t,tab,x,d)
        if f>opt:opt=f;u=x;v=d;j=l;r=h
        if opt>.5:break
    if opt<=.5 and opt>-15.:
        for dx in (2.,1.,.5,.25,.1,.05):
            for m,nn in [(1.,0.),(-1.,0.),(0.,1.),(0.,-1.)]:
                x=max(-4.8,u+dx*m)
                d=max(.1,v+2*dx*nn)
                f,l,h=trial_bound(y,Z,t,tab,x,d)
                if f>opt:opt=f;u=x;v=d;j=l;r=h
    return opt,u,v,j,r


def generate():
    def node(L,R,a,b,dep):
        m=(a+b)*.5;delta=m-a
        tau=ceil(TIME*upper(L,m,DEG)*(1+L*delta+(L*delta)**2)*float(FACTOR))+2
        t=tau/TIME
        if t<=9.27:return [tau,[]]
        opt,u,v,j,r=probe_(R,a,b,t,tab,CELLS)
        if opt>.02:return [tau,[str(round(h,6)) for h in [u,v,j-.01,r-.01]]]
        if dep>30:raise ArithmeticError((L,R,a,b,t,opt))
        if R-L>L*L*(b-a):
            M=(L+R)*.5
            return ['A',node(L,M,a,b,dep+1),node(M,R,a,b,dep+1)]
        else:
            return ['r',node(L,R,a,m,dep+1),node(L,R,m,b,dep+1)]
    return node(1.,6.,0.,.5,0)
if __name__=='__main__':
    cert=generate()
    Path(__file__).with_name('triangle_second_cert.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    print('Search complete. Starting rational checks.',flush=True)
    verify(cert)
