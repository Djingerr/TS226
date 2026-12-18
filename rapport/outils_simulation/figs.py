import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ana import res, spectre, Q, P
plt.rcParams.update({'font.size':10,'mathtext.fontset':'cm','font.family':'serif','axes.grid':True,'grid.alpha':.35,'legend.fontsize':9})
OUT='/home/marco/Documents/ENSEIRB 2A/info/code/Codage_Canal/TS226/figures/'
import os; os.makedirs(OUT,exist_ok=True)
EbN0dB=np.arange(-2,10.01,.5); Pb=Q(np.sqrt(2*10**(EbN0dB/10)))
def R(n,K): return res[f'{n}|{K}']
def lab(n): return '$'+n.replace('CRC+','\\mathrm{CRC}+')+'_8$'
def fin(ax,yl='TEB',loc='lower left'):
    ax.set_ylim(1e-6,1); ax.set_xlabel('$E_b/N_0$ en dB'); ax.set_ylabel(yl); ax.legend(loc=loc)
# 1 : memoire
fig,ax=plt.subplots(figsize=(6.2,4.2)); ax.semilogy(EbN0dB,Pb,'k--',lw=1.5,label='BPSK non codée')
for n in ['(2,3)','(5,7)','(13,15)','(133,171)']:
    r=R(n,1024); ax.semilogy(r['EbN0dB'],r['TEB'],lw=1.5,label=lab(n))
ax.axhline(1e-5,color='gray',ls=':',lw=1); fin(ax); ax.set_xlim(-2,10); fig.tight_layout(); fig.savefig(OUT+'fig1_TEB_memoire.pdf'); plt.close()
# 2 : recursif
fig,axs=plt.subplots(1,2,figsize=(10,4.0))
for n,st in zip(['(5,7)','(1,5/7)','(13,15)','(1,15/13)'],['b-','b--','r-','r--']):
    r=R(n,1024)
    for ax,k in zip(axs,['TEB','TEP']): ax.semilogy(r['EbN0dB'],r[k],st,lw=1.5,label=lab(n))
for ax,k in zip(axs,['TEB','TEP']): fin(ax,k); ax.set_xlim(-2,8)
fig.tight_layout(); fig.savefig(OUT+'fig2_recursif.pdf'); plt.close()
# 3 : codes courts
fig,ax=plt.subplots(figsize=(6.2,4.2))
for n,c in zip(['(2,3)','(5,7)','(13,15)','(133,171)'],'brgm'):
    r1=R(n,1024); r2=R(n,64)
    ax.semilogy(r1['EbN0dB'],r1['TEB'],c+'-',lw=1.5,label=lab(n)+', $K=1024$'); ax.semilogy(r2['EbN0dB'],r2['TEB'],c+'--',lw=1.5,label=lab(n)+', $K=64$')
fin(ax); ax.set_xlim(-2,9); fig.tight_layout(); fig.savefig(OUT+'fig3_codes_courts.pdf'); plt.close()
# 4 : expurges
fig,ax=plt.subplots(figsize=(6.2,4.2))
tr={'(13,17)':P(4,[13,17]),'CRC+(13,17)':P(8,[331,245]),'(133,171)':P(7,[133,171])}
EbN0=10**(EbN0dB/10)
for n,c in zip(tr,'brg'):
    r=R(n,64); A=spectre(tr[n],64,20); w=np.nonzero(A)[0]
    Pe=sum(A[k]*Q(np.sqrt(2*k*r['R']*EbN0)) for k in w)
    ax.semilogy(r['EbN0dB'],r['TEP'],c+'-o',lw=1.5,ms=4,label='TEP simulé '+lab(n)); ax.semilogy(EbN0dB,np.minimum(Pe,1),c+':',lw=1.5,label='formule (1) '+lab(n))
fin(ax,'TEP'); ax.set_xlim(-2,8); fig.tight_layout(); fig.savefig(OUT+'fig4_codes_expurges.pdf'); plt.close()
