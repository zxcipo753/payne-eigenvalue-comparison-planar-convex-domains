"""Second-order, cluster-mean ball perturbation screen, normalized by 2t.
Exploratory floating point only, not part of the proof in main.tex, Section 8.
"""
from spectra import bessel_zeros, OUT, harmonic_mult,save
def times_x(d,coeffs):
    out={}
    for j,w in coeffs.items():
        down=j/(2*j+d-2) if j else 0.
        if down:out[j-1]=out.get(j-1,0.)+w*down
        out[j+1]=out.get(j+1,0.)+w*(1-down)
    return out

def weights(d,l,p):
    """Product linearization for zonal spherical harmonics normalized at 1."""
    l,p=max(l,p),min(l,p)
    a={l:1.}
    if p==0:return a
    b=times_x(d,a)
    for j in range(1,p):
        c=times_x(d,b)
        a,b=b,{i:((d+2*j-2)*v-j*a.get(i,0.))/(d+j-2) for i,v in c.items() if i>=l-j-1}
    assert abs(sum(b.values())-1)<1.e-9 and min(b.values())>=-1.e-12
    return b

def trace(d,L,p):
    assert p%2==1 or p>2*L
    t=float(bessel_zeros(d/2+L-1,1)[0]**2)
    q={L-1:0.,L:float('inf')}
    for l in range(L-2,-1,-1):q[l]=t/(d+2*l-q[l+1])
    # Forward recurrence is unstable in the subturning range.
    J=L+p+max(80,int(13*(d+t**.5)**(1/3)))
    q[J]=0.
    for l in range(J-1,L,-1):q[l]=t/(d+2*l-q[l+1])
    assert abs(q[L+1]-(d+2*L))<1.e-8*d
    c=weights(d,L-1,p)
    g=weights(d,L,p)
    B=sum(w*t/q[l] for l,w in c.items())-(d+2*L-3)/2
    D=sum(w*(l-q[l]) for l,w in g.items())+(d-1)/2
    return B,D,B-D
def main():
    with (OUT/'shape_branches.jsonl').open('w') as fp:
        for d in list(range(2,51))+[64,80,100,200,500,1000,2000,10000]:
            L=1;k=0
            while bessel_zeros(d/2+L-1,1)[0]<bessel_zeros(d/2-1,2)[1]:
                k+=harmonic_mult(d,L-1)
                for p in range(1,2*L+15):
                    if p%2==0 and p<=2*L:continue
                    B,D,gap=trace(d,L,p)
                    save(dict(dim=d,k=k,L=L,p=p,B=B,D=D,gap=gap),fp)
                L+=1
if __name__=='__main__':main()
