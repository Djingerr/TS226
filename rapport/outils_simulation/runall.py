import json, numpy as np, sys
from multiprocessing import Pool
from lib import *
P = poly2trellis
codes = {  # nom: (K, trellis codeur, trellis decodeur, g_crc)
 ('(2,3)',1024): (P(2,[2,3]),)*2+(None,), ('(5,7)',1024): (P(3,[5,7]),)*2+(None,),
 ('(13,15)',1024): (P(4,[13,15]),)*2+(None,), ('(133,171)',1024): (P(7,[133,171]),)*2+(None,),
 ('(1,5/7)',1024): (P(3,[7,5],7),)*2+(None,), ('(1,15/13)',1024): (P(4,[13,15],13),)*2+(None,),
 ('(2,3)',64): (P(2,[2,3]),)*2+(None,), ('(5,7)',64): (P(3,[5,7]),)*2+(None,),
 ('(13,15)',64): (P(4,[13,15]),)*2+(None,), ('(133,171)',64): (P(7,[133,171]),)*2+(None,),
 ('(13,17)',64): (P(4,[13,17]),)*2+(None,),
 ('CRC+(13,17)',64): (P(4,[13,17]), P(8,[331,245]), [1,1,1,1,1]),
}
def job(key):
    nom, K = key; te, td, g = codes[key]
    m1 = len(g)-1 if g else 0
    N = (K+m1+te['m'])*te['ns']; R = K/N
    EbN0dB = np.arange(-2, 10.01, 0.5); TEB=[]; TEP=[]; EB=[]
    for i, eb in enumerate(EbN0dB):
        s2 = 1/(2*R*10**(eb/10))
        be, pe, pq = point(te, td, K, g, s2, 100, 1e8, 1000+i)
        TEB.append(be/(pq*K)); TEP.append(pe/pq); EB.append(be)
        if TEB[-1] < 3e-6: break
    return key, dict(nom=nom, K=K, R=R, N=N, EbN0dB=list(EbN0dB[:len(TEB)]), TEB=TEB, TEP=TEP, bitErr=EB)
if __name__ == '__main__':
    keys = sorted(codes, key=lambda k: -(2**codes[k][1]['m'])*k[1])
    with Pool(12) as p: res = dict(p.imap_unordered(job, keys))
    json.dump({f"{k[0]}|{k[1]}": v for k, v in res.items()}, open('res.json', 'w'))
    print('done')
