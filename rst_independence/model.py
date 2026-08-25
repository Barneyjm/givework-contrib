"""model.py - RST mean-field INDEPENDENCE model for abc triples.

Core fact (exact): for coprime a+b=c the legs a,b,c are pairwise coprime, so
rad(abc)=rad(a)rad(b)rad(c) exactly, and g(n)=log(n/rad(n))=log(P/rad(P))
depends ONLY on the powerful part P(n). Thus the RST assumption is EXACTLY
that g(a),g(b),g(c) are independent draws from the empirical gain distribution
at each leg's scale. This module implements that literally.

Input: a rad-table produced by sieve_rad.c (concatenated chunks -> rad.bin).
NOT EXECUTED by the author; run after building rad.bin.
"""
import numpy as np

def load_gain_by_scale(rad_path, N, n_scale_bins=40, offset=1):
    """Return (scale_edges, list-of-gain-samples-per-scale-bin).
    g(n)=log(n)-log(rad(n)); scale = log(n). offset = first n in the file."""
    rad = np.memmap(rad_path, dtype=np.uint32, mode='r')
    n = np.arange(offset, offset+len(rad), dtype=np.int64)
    m = n >= 2
    ln_n = np.log(n[m]); g = ln_n - np.log(rad[m].astype(np.float64))
    edges = np.linspace(np.log(2), np.log(N), n_scale_bins+1)
    idx = np.clip(np.digitize(ln_n, edges)-1, 0, n_scale_bins-1)
    return edges, [g[idx==b] for b in range(n_scale_bins)]

def _sample_g(scale_bins, edges, ln_x, rng, k):
    b = int(np.clip(np.digitize(ln_x, edges)-1, 0, len(scale_bins)-1))
    pool = scale_bins[b]
    if len(pool)==0: return np.zeros(k)
    return pool[rng.integers(0, len(pool), size=k)]

def model_triples(edges, scale_bins, N, n_samples=2_000_000, seed=0):
    """Monte-Carlo the INDEPENDENCE model. Draw coprime (a,b), c=a+b<=N,
    then draw g(a),g(b),g(c) independently from the scale-conditioned pools.
    Returns dict of arrays: c, q, G (gain), radabc.
    Sizes are drawn log-uniformly in a and b to populate the tail; reweight
    downstream if an unbiased density over integers is required.
    """
    rng = np.random.default_rng(seed)
    out_c=[]; out_q=[]; out_G=[]; out_r=[]
    got=0
    while got < n_samples:
        la = rng.uniform(np.log(2), np.log(N/2), size=100000)
        a = np.exp(la).astype(np.int64)
        b = (a * np.exp(rng.uniform(0, np.log(N/2)/1.0, size=a.size))).astype(np.int64)
        c = a + b
        ok = (c<=N) & (a>=2) & (b>=2) & (np.gcd(a,b)==1)
        a,b,c = a[ok],b[ok],c[ok]
        if a.size==0: continue
        ga = np.array([_sample_g(scale_bins,edges,np.log(x),rng,1)[0] for x in a])
        gb = np.array([_sample_g(scale_bins,edges,np.log(x),rng,1)[0] for x in b])
        gc = np.array([_sample_g(scale_bins,edges,np.log(x),rng,1)[0] for x in c])
        G = ga+gb+gc
        log_abc = np.log(a.astype(float))+np.log(b.astype(float))+np.log(c.astype(float))
        log_rad = log_abc - G
        q = np.log(c.astype(float))/log_rad
        out_c.append(c); out_q.append(q); out_G.append(G); out_r.append(np.exp(log_rad))
        got += a.size
    return {k:np.concatenate(v) for k,v in
            (('c',out_c),('q',out_q),('G',out_G),('radabc',out_r))}

def extremal_frontier(res, n_c_bins=30, quantile=0.999):
    """Upper-quantile quality vs c; the envelope should scale like
    exp(C * sqrt(log k / log log k)), k=rad(abc). Returns (c_mid, q_hi, k_mid)."""
    c=res['c']; q=res['q']; k=res['radabc']
    edges=np.quantile(np.log(c), np.linspace(0,1,n_c_bins+1))
    idx=np.clip(np.digitize(np.log(c),edges)-1,0,n_c_bins-1)
    cm=[];qh=[];km=[]
    for bnum in range(n_c_bins):
        sel=idx==bnum
        if sel.sum()<50: continue
        cm.append(np.exp(np.mean(np.log(c[sel]))))
        qh.append(np.quantile(q[sel], quantile))
        km.append(np.median(k[sel]))
    return np.array(cm),np.array(qh),np.array(km)

if __name__=='__main__':
    import sys
    N=int(float(sys.argv[2])) if len(sys.argv)>2 else 10**9
    edges,bins=load_gain_by_scale(sys.argv[1], N)
    res=model_triples(edges,bins,N)
    cm,qh,km=extremal_frontier(res)
    # scaling check against sqrt(log k / log log k)
    x=np.sqrt(np.log(km)/np.log(np.log(km)))
    C=np.polyfit(x, (np.log(res['c'].mean())-0)*0 + qh*np.log(km) - np.log(km), 1)[0]
    print('model frontier c_mid,q_hi:'); print(np.c_[cm,qh])
    print('fitted C_model (functional-form slope, compare to RST C~4sqrt3):', C)
