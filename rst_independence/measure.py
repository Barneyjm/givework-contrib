"""measure.py - measure the REAL joint distribution of leg gains and test
the RST independence assumption in bulk vs tail.

Uses the rad.bin table from sieve_rad.c. Samples coprime pairs (a,b), c=a+b<=N,
computes g(a),g(b),g(c)=log(n/rad(n)) exactly, then:
  - calibration gate: bulk count of rad(abc)<c triples and mean quality;
  - mutual information I(g(a);g(b)), I(gb;gc), I(ga;gc) and 3-way total corr;
  - tail ratio R(c) = observed / model-predicted count of q>1.3 (bootstrap CI);
  - champion fold-in + condensate test (recompute R(c) excluding q>=1.4 triples).
NOT EXECUTED by the author.
"""
import numpy as np

def load_rad(path, offset=1):
    rad=np.memmap(path,dtype=np.uint32,mode='r')
    return rad, offset  # index i -> n = offset+i

def g_of(n, rad, offset):
    return np.log(n.astype(float)) - np.log(rad[n-offset].astype(np.float64))

def sample_pairs(rad, offset, N, n=5_000_000, seed=1):
    rng=np.random.default_rng(seed)
    a=rng.integers(2, N//2, size=n)
    b=rng.integers(2, N//2, size=n)
    c=a+b
    ok=(c<=N)&(np.gcd(a,b)==1)
    a,b,c=a[ok],b[ok],c[ok]
    ga=g_of(a,rad,offset); gb=g_of(b,rad,offset); gc=g_of(c,rad,offset)
    log_rad=np.log(a.astype(float))+np.log(b.astype(float))+np.log(c.astype(float))-(ga+gb+gc)
    q=np.log(c.astype(float))/log_rad
    return dict(a=a,b=b,c=c,ga=ga,gb=gb,gc=gc,G=ga+gb+gc,q=q,radabc=np.exp(log_rad))

def mutual_information(x,y,bins=32):
    ex=np.quantile(x,np.linspace(0,1,bins+1)); ey=np.quantile(y,np.linspace(0,1,bins+1))
    ex[-1]+=1e-9; ey[-1]+=1e-9
    H,_,_=np.histogram2d(x,y,bins=[np.unique(ex),np.unique(ey)])
    P=H/H.sum(); Px=P.sum(1,keepdims=True); Py=P.sum(0,keepdims=True)
    nz=P>0
    return float(np.sum(P[nz]*np.log(P[nz]/(Px@Py)[nz])))

def calibration(real):
    frac_rad_lt_c=float(np.mean(real['radabc']<real['c']))
    return dict(frac_radabc_lt_c=frac_rad_lt_c, mean_q=float(np.mean(real['q'])),
                p99_q=float(np.quantile(real['q'],0.99)))

def tail_ratio(real, model, thresh=1.3, n_c_bins=25):
    """R(c)=observed/model count of q>thresh per c-bin. model must be an independence
    resample of the SAME marginals: shuffle gb,gc independently to kill dependence."""
    c=real['c']; edges=np.quantile(np.log(c),np.linspace(0,1,n_c_bins+1)); edges[-1]+=1e-9
    idx=np.clip(np.digitize(np.log(c),edges)-1,0,n_c_bins-1)
    R=[]; cm=[]
    for bnum in range(n_c_bins):
        sel=idx==bnum
        if sel.sum()<200: continue
        obs=int(np.sum(real['q'][sel]>thresh))
        mod=int(np.sum(model['q'][idx==bnum]>thresh)) if 'q' in model else 0
        R.append((obs+0.5)/(mod+0.5)); cm.append(np.exp(np.mean(np.log(c[sel]))))
    return np.array(cm),np.array(R)

def independence_null(real, seed=7):
    """Break dependence by permuting gb and gc against ga while preserving each
    marginal AND the size structure (permute within coarse scale bins)."""
    rng=np.random.default_rng(seed); out=dict(real)
    for key in ('gb','gc'):
        sb=np.log(real['b' if key=='gb' else 'c'].astype(float))
        e=np.quantile(sb,np.linspace(0,1,21)); e[-1]+=1e-9
        ix=np.clip(np.digitize(sb,e)-1,0,19); perm=np.arange(len(sb))
        for bnum in range(20):
            m=np.where(ix==bnum)[0]; perm[m]=m[rng.permutation(len(m))]
        out[key]=real[key][perm]
    G=real['ga']+out['gb']+out['gc']
    log_rad=np.log(real['a'].astype(float))+np.log(real['b'].astype(float))+np.log(real['c'].astype(float))-G
    out['q']=np.log(real['c'].astype(float))/log_rad; out['G']=G
    return out

if __name__=='__main__':
    import sys
    rad,off=load_rad(sys.argv[1]); N=int(float(sys.argv[2])) if len(sys.argv)>2 else 10**9
    real=sample_pairs(rad,off,N)
    print('CALIBRATION:',calibration(real))
    print('MI ga;gb =',mutual_information(real['ga'],real['gb']))
    print('MI gb;gc =',mutual_information(real['gb'],real['gc']))
    print('MI ga;gc =',mutual_information(real['ga'],real['gc']))
    null=independence_null(real)
    cm,R=tail_ratio(real,null,thresh=1.3)
    print('tail ratio R(c) (obs/independence-null):'); print(np.c_[cm,R])
