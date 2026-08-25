"""frontier_plot.py - overlay model vs observed extremal-quality frontier.
Run after model.py/measure.py have produced (c, q) arrays saved to .npz.
Renders nothing meaningful until real sieved data exists.
"""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def upper_envelope(c,q,nb=30,qtl=0.999):
    e=np.quantile(np.log(c),np.linspace(0,1,nb+1)); e[-1]+=1e-9
    ix=np.clip(np.digitize(np.log(c),e)-1,0,nb-1); cm=[];qh=[]
    for b in range(nb):
        s=ix==b
        if s.sum()<50: continue
        cm.append(np.exp(np.mean(np.log(c[s])))); qh.append(np.quantile(q[s],qtl))
    return np.array(cm),np.array(qh)

if __name__=='__main__':
    import sys
    d=np.load(sys.argv[1])  # expects model_c,model_q,obs_c,obs_q
    mc,mq=upper_envelope(d['model_c'],d['model_q'])
    oc,oq=upper_envelope(d['obs_c'],d['obs_q'])
    plt.figure(figsize=(7,5))
    plt.semilogx(mc,mq,'-',label='independence model (0.999 quantile)')
    plt.semilogx(oc,oq,'o',label='observed (sieved) + champions')
    plt.xlabel('c'); plt.ylabel('quality q=log c/log rad(abc)')
    plt.title('RST frontier: mean-field model vs observed')
    plt.legend(); plt.tight_layout(); plt.savefig('frontier.png',dpi=140)
    print('wrote frontier.png')
