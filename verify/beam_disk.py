"""Exploratory disk beam tests, not used in the disk proof of main.tex, Section 8.

Unit disk, centered at (0,1). Angular plane wave quadrature + trapezoidal
boundary quadrature + exact Fourier multipliers |n| for harmonic energy.
The Gaussian density is smoothly truncated away from the edge of the angular chart.
"""
from spectra import np, OUT, save, pi

def traces(R, size, sigma, near=True):
    # A fixed compact frequency support, smooth cutoff to suppress endpoint ringing.
    eta=R**(-.25)
    pmax=5.5*sigma
    assert eta+pmax/R**.5<1
    dp=pi/(1.75*R**.5)
    p=dp*np.arange(-int(pmax/dp),1+int(pmax/dp))
    # The bump is exp(-1/(1-x^2)), divided by its center value.
    g=np.exp(-.5*(p/sigma)**2+1-1/(1-(p/pmax)**2))
    g=g/(dp*(g@g))**.5
    slope=eta+p/R**.5
    vec=np.r_[np.sqrt(1-slope**2),-np.sqrt(1-slope**2)]
    wt=np.tile(dp*g/np.sqrt(2*pi)*R**.25,2)
    k=np.tile(slope,2)
    X=np.arange(size)*2*pi/size
    y,z=np.sin(X),1-np.cos(X)
    w=np.zeros((2,size),complex)
    dn=np.zeros_like(w)
    # Direct quadrature only, no stationary-phase approximation in this test.
    for l in range(0,size,256):
        sl=slice(l,l+256)
        angle=y[sl,None]*k+(z[sl,None]-1)*vec
        phase=np.exp(1j*R*(angle+vec))*wt
        norm=(1j*angle)*phase
        for j in (0,1):
            ss=slice(j*len(g),(j+1)*len(g))
            w[j,sl]=phase[:,ss].sum(1)
            dn[j,sl]=norm[:,ss].sum(1)
    return w,dn

def measure(W,N,R):
    n=W.size
    flux=2*pi*np.vdot(W,N).real/n
    coeff=np.fft.fft(W)/n
    harm=2*pi*np.sum(np.abs(np.fft.fftfreq(n)*n)*np.abs(coeff)**2)/R
    return [float(x) for x in (flux,harm,flux-harm)]

def run(R,size,sigma=1.4):
    w,dn=traces(R,size,sigma)
    out={'frequency':R,'samples':size,'sigma':sigma}
    for tag,u in [('forward',0),('pair',-1j),('reversed',1j)]:
        out[tag]=measure(w[0]+u*w[1],dn[0]+u*dn[1],R)
    return out

if __name__=='__main__':
    with (OUT/'beams.jsonl').open('w') as fp:
        for R in (144,256,512,1024,2048,4096):
            a,b=[run(R,n*R) for n in (4,6)]
            for name in ('forward','pair','reversed'):
                assert np.max(np.abs(np.subtract(a[name],b[name])))<1.e-9
            assert b['pair'][2]>0>b['reversed'][2] and b['forward'][2]<0
            print(R,b['pair'],flush=True)
            save(a,fp);save(b,fp)
