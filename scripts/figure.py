"""Figure of the pull request: (a) error of the G0W0@PBE levels, (b) run time on one node."""
import sys; sys.path.insert(0,'.')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from table import read
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':9,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic'})
name={'TiCl4':'TiCl$_4$','NiCO4':'Ni(CO)$_4$','ZnMe2':'Zn(CH$_3$)$_2$','node/Ferrocene':'Fe(C$_5$H$_5$)$_2$','node/Cu_acac_2':'Cu(C$_5$H$_7$O$_2$)$_2$','GaMe3':'Ga(CH$_3$)$_3$'}
bars=[('before_SMALL','{m}/before_SMALL/run.out','#fdbe85','current CP2K master, SMALL'),('before_HUGE','{m}/before_HUGE/run.out','#d55e00','current CP2K master, HUGE'),('SMALL','regularized/mu_1e-9/{m}/after_SMALL/run.out','#9ecae1','this pull request, SMALL'),('HUGE','regularized/mu_1e-9/{m}/after_HUGE/run.out','#0072b2','this pull request, HUGE')]
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,3.3),gridspec_kw=dict(width_ratios=[2.3,1]))
def error(run,ref):
    e=[abs(x-y)*1000 for x,y,s in zip(run['E'],ref['E'],ref['states']) if s[2]>-30]; return sum(e)/len(e)
for i,m in enumerate(name):
    ref=read(m+'/def2/run.out')
    for j,(k,f,c,l) in enumerate(bars):
        r=read(f.format(m=m))
        if not r: print('missing',m,k); continue
        e=error(r,ref); a.text(i+(j-1.5)*.21,e+4,'%.0f'%e,ha='center',fontsize=6.5); print(m,k,'%.1f meV'%e,r['n'],'%.0f s'%r['time']); a.bar(i+(j-1.5)*.21,e,.19,color=c,label=l if i==0 else None)
        if m.startswith('node'): b.bar(list(name)[3:5].index(m)+(j-1.5)*.21,r['time']/60,.19,color=c)
a.set_ylim(0,420); a.yaxis.set_major_locator(MultipleLocator(50)); a.set_ylabel('Mean absolute deviation of\nG$_0$W$_0$@PBE energies (meV)'); a.set_xticks(range(6),name.values(),fontsize=7.5)
a.legend(loc='upper center',bbox_to_anchor=(.42,.99),frameon=True,fancybox=False,edgecolor='black',facecolor='white',framealpha=1,fontsize=8)
b.set_xticks(range(2),list(name.values())[3:5],fontsize=7.5); b.set_ylabel('Run time on one node (min)'); b.yaxis.set_major_locator(MultipleLocator(5))
for x,l in((a,'(a)'),(b,'(b)')): x.grid(True,color='.85',lw=.5); x.set_axisbelow(True); x.text(.02,.97,l,transform=x.transAxes,va='top',bbox=dict(fc='white',ec='none',pad=1))
fig.tight_layout(); fig.savefig('regularized/figure.png',dpi=220)
