import json, numpy as np
from scipy.stats import norm
from lib import poly2trellis as P
res = json.load(open('res.json'))
Q = lambda x: norm.sf(x)
def cross(x, y, thr):
    x=np.array(x); y=np.array(y)
    for i in range(1,len(y)):
        if y[i] < thr <= y[i-1] and y[i]>0:
            return x[i-1] + (x[i]-x[i-1])*(np.log10(thr)-np.log10(y[i-1]))/(np.log10(y[i])-np.log10(y[i-1]))
    return None
def spectre(t, K, wmax):
    ns, S, m = t['ns'], t['S'], t['m']
    nb = np.zeros((S, wmax+1)); nb[0,0] = 1
    for l in range(1, K+m+1):
        new = np.zeros_like(nb)
        for s in range(S):
            for e in range(2):
                s2 = t['nx'][s,e]
                if l > K and s2 >= 2**(m-1): continue
                w = bin(t['ou'][s,e]).count('1')
                new[s2, w:] += nb[s, :wmax+1-w]
        nb = new
    A = nb[0].copy(); A[0]=0; return A
if __name__ == '__main__':
    # seuil non code
    xs=np.arange(0,12,0.01); print('BPSK 1e-5 a', cross(xs, Q(np.sqrt(2*10**(xs/10)))[::1], 1e-5))
    cc = {'(2,3)':P(2,[2,3]),'(5,7)':P(3,[5,7]),'(13,15)':P(4,[13,15]),'(133,171)':P(7,[133,171])}
    for k,r in sorted(res.items()):
        print(k, 'R=%.4f N=%d'%(r['R'],r['N']), 'last pt', r['EbN0dB'][-1], 'n=',len(r['TEB']),
              'EbN0@1e-5=', cross(r['EbN0dB'], r['TEB'], 1e-5), '@TEP1e-2=', cross(r['EbN0dB'], r['TEP'], 1e-2))
    for n,t in cc.items():
        A = spectre(t, 1024, 14); w = np.nonzero(A)[0]
        print(n, 'dmin', w[0], 'A', A[w[:4]], 'R1024', 1024/((1024+t['m'])*2), 'G asympt', 10*np.log10(1024/((1024+t['m'])*2)*w[0]))
