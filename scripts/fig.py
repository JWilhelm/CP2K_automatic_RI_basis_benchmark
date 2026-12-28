"""Figure of the pull request: Ga 3d levels of Ga(CH3)3, mean error of all levels, run time and memory."""
import glob,os,re,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from table import read
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':9,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic'})
old,new,ref='#d55e00','#0072b2','black'
leg=dict(frameon=True,fancybox=False,edgecolor='black',facecolor='white',framealpha=1,fontsize=8)
name={'GaMe3':'Ga(CH$_3$)$_3$','TiCl4':'TiCl$_4$','ZnMe2':'Zn(CH$_3$)$_2$','NiCO4':'Ni(CO)$_4$','Ferrocene':'Fe(C$_5$H$_5$)$_2$','Cu_acac_2':'Cu(acac)$_2$'}
kinds=['before_SMALL','before_LARGE','before_HUGE','after_SMALL','after_LARGE','after_HUGE','def2']
D={m:{k:(read(f'node/{m}/{k}/run.out') or read(f'{m}/{k}/run.out')) for k in kinds} for m in name}; mol=[m for m in name if all(v for k,v in D[m].items() if k not in('after_LARGE','after_HUGE'))]; print('molecules',mol)
fig,ax=plt.subplots(1,3,figsize=(9.8,3.3),gridspec_kw=dict(width_ratios=[1,1.5,1.1]))
a=ax[0]                                        # (a) the five Ga 3d levels
SH=[.4,.7,1]; S=['SMALL','LARGE','HUGE']; r=D['GaMe3']['def2']['E'][:5]
for x,s in enumerate(S):
    for k,c in(('before',old),('after',new)): a.hlines(D['GaMe3'][f'{k}_{s}']['E'][:5],x-.36,x+.36,color=c,lw=1.6)
a.hlines(r,2.64,3.36,color=ref,lw=1.6); a.set_xticks(range(4),S+['def2-\nQZVPP-RI']); a.set_ylabel('G$_0$W$_0$@PBE energy of Ga 3$d$ (eV)')
a.set_ylim(-19,-15); a.yaxis.set_major_locator(MultipleLocator(1)); a.yaxis.set_minor_locator(MultipleLocator(.2))
for c,l in((old,'current CP2K master'),(new,'this pull request'),(ref,'reference')): a.plot([],[],color=c,lw=1.6,label=l)
a.legend(loc='upper right',**leg)
b=ax[1]; w=.13                                 # (b) mean absolute error of all levels above -30 eV
for i,m in enumerate(mol):
    R=D[m]['def2']; sel=[j for j,s in enumerate(R['states']) if s[2]>-30]
    for j,k in enumerate(kinds[:6]):
        if not D[m][k]: b.text(i+(j-2.5)*w,1.15,'stops',rotation=90,ha='center',va='bottom',fontsize=7,color=new); continue
        e=1000*np.mean([abs(D[m][k]['E'][q]-R['E'][q]) for q in sel]); b.bar(i+(j-2.5)*w,e,w*.92,color=old if j<3 else new,alpha=SH[j%3]); print(m,k,'%.1f meV'%e,D[m][k]['n'])
b.set_xticks(range(len(mol)),[name[m] for m in mol],fontsize=7); b.set_yscale('log'); b.set_ylim(1,3000); b.set_yticks([1,10,100,1000],['1','10','100','1000']); b.set_ylabel('Mean absolute error (meV)')
c=ax[2]                                        # (c) run time on one node, slower of two runs
T=sorted({f.split('/')[1] for f in glob.glob('timing/*/')}) if glob.glob('timing/*/') else []
for i,m in enumerate(T):
    for j,(k,col,al) in enumerate((('before_LARGE',old,SH[1]),('before_HUGE',old,SH[2]),('after_SMALL',new,SH[0]),('after_LARGE',new,SH[1]))):
        t=max(read(f'timing/{m}/{k}_{q}/run.out')['time'] for q in(1,2)); c.bar(i+(j-1.5)*.21,t,.19,color=col,alpha=al); c.text(i+(j-1.5)*.21,t+.4,k.split('_')[1],rotation=90,ha='center',va='bottom',fontsize=7); print(m,k,t)
for z in(b,c): z.legend(handles=[plt.Rectangle((0,0),1,1,color='black',alpha=q) for q in SH],labels=S,loc='upper right',**leg)
c.set_ylim(0,30); c.yaxis.set_major_locator(MultipleLocator(5)); c.set_xticks(range(len(T)),[name[m] for m in T],fontsize=8); c.set_ylabel('Run time on one node (s)')
for x,l in zip(ax,'abc'): x.grid(True,color='.85',lw=.5); x.grid(True,which='minor',color='.93',lw=.4); x.set_axisbelow(True); x.text(.02,.97,f'({l})',transform=x.transAxes,va='top',bbox=dict(fc='white',ec='none',pad=1))
fig.tight_layout(); fig.savefig('figure.png',dpi=220); 
