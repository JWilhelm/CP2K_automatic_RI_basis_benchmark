"""Figure of the pull request: error of the G0W0@PBE levels with (a) pseudopotentials and (b) all electrons, (c) run time, against the size of the RI basis set."""
import sys; sys.path.insert(0,'.')
import re,os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from table import read
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':9,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic'})
name={'GaMe3':'Ga(CH$_3$)$_3$','node/Cu_acac_2':'Cu(C$_5$H$_7$O$_2$)$_2$','TiCl4':'TiCl$_4$','NiCO4':'Ni(CO)$_4$','node/Ferrocene':'Fe(C$_5$H$_5$)$_2$','ZnMe2':'Zn(CH$_3$)$_2$','CCl4':'CCl$_4$','SO2':'SO$_2$'}
marker=dict(zip(name,'osD^vPX*')); sizes=('SMALL','LARGE','HUGE'); AE='ratio_and_all_electron/all_electron/'
old,new=('#d55e00','current CP2K master'),('#0072b2','this pull request')
def n_ao(f): return int(re.search(r'Number of orbital functions:\s+(\d+)',open(f,errors='replace').read())[1])
def error(run,ref):
    e=[abs(x-y)*1000 for x,y,s in zip(run['E'],ref['E'],ref['states']) if s[2]>-30]; return sum(e)/len(e)
def line(ax,m,ref,pattern,c,time=None):
    P=[]
    for s in sizes:
        f=pattern.format(m=m,s=s)+'/run.out'; r=read(f)
        if r: P.append((r['n']/n_ao(f),error(r,ref),r['time']/60))
    print(m,pattern,[tuple(round(v,2) for v in p) for p in P])
    if not P: return
    ax.plot([p[0] for p in P],[p[1] for p in P],color=c,marker=marker[m],ms=5,lw=1)
    if time is not None: time.plot([p[0] for p in P],[p[2] for p in P],color=c,marker=marker[m],ms=5,lw=1)
fig,(a,b,c)=plt.subplots(1,3,figsize=(7.6,3.6),gridspec_kw=dict(width_ratios=[1.3,1,1]))
inset=a.inset_axes([.43,.13,.54,.27])   # enlarged: the errors with the pull request
for m in ('GaMe3','node/Cu_acac_2','TiCl4','NiCO4','node/Ferrocene','ZnMe2'):
    ref=read(m+'/def2/run.out'); t=c if m.startswith('node') else None
    line(a,m,ref,'{m}/before_{s}',old[0],t); line(a,m,ref,'both_corrected/{m}/{s}',new[0],t); line(inset,m,ref,'both_corrected/{m}/{s}',new[0])
for m in ('TiCl4','CCl4','GaMe3','SO2'):
    ref=read(AE+m+'/single/run.out')
    line(b,m,ref,AE+'{m}/before_{s}',old[0]); line(b,m,ref,AE+'{m}/both_{s}',new[0])
box=dict(frameon=True,fancybox=False,edgecolor='black',facecolor='white',framealpha=1,fontsize=6.5,handlelength=1.3,borderpad=.4,labelspacing=.3)
def legend(ax,ms,**k): ax.legend(handles=[Line2D([],[],color=x,lw=2,label=l) for x,l in(old,new)]+[Line2D([],[],color='black',marker=marker[m],ls='',ms=4.5,label=name[m]) for m in ms],**k,**box)
legend(a,('GaMe3','node/Cu_acac_2','TiCl4','NiCO4','node/Ferrocene','ZnMe2'),loc='upper right')
legend(b,('TiCl4','CCl4','GaMe3','SO2'),loc='upper right'); legend(c,('node/Cu_acac_2','node/Ferrocene'),loc='upper left',bbox_to_anchor=(0,.9))
a.set_ylabel('Mean absolute error of\nG$_0$W$_0$@PBE energies (meV)'); a.set_ylim(0,350); a.yaxis.set_major_locator(MultipleLocator(50)); b.set_ylim(0,150); b.yaxis.set_major_locator(MultipleLocator(50)); b.yaxis.set_minor_locator(MultipleLocator(10)); c.set_ylabel('Run time on one node (min)'); c.set_ylim(0,None); c.yaxis.set_major_locator(MultipleLocator(10))
inset.set_ylim(0,2); inset.yaxis.set_major_locator(MultipleLocator(1)); inset.set_title('enlarged: this pull request',fontsize=6.5,pad=2); inset.tick_params(labelsize=7); inset.set_facecolor('white')
a.set_title('Pseudopotentials',fontsize=9); b.set_title('All electrons',fontsize=9); c.set_title('Pseudopotentials',fontsize=9)
inset.xaxis.set_major_locator(MultipleLocator(1)); inset.grid(True,color='.85',lw=.5); inset.set_axisbelow(True)
for x,l in((a,'(a)'),(b,'(b)'),(c,'(c)')):
    x.xaxis.set_major_locator(MultipleLocator(2)); x.xaxis.set_minor_locator(MultipleLocator(1)); x.grid(True,color='.85',lw=.5); x.set_axisbelow(True); x.text(.03,.975,l,transform=x.transAxes,va='top',bbox=dict(fc='white',ec='none',pad=1))
b.set_ylabel('Mean absolute error of\nG$_0$W$_0$@PBE energies (meV)'); b.set_xlabel('RI functions per orbital basis function')
fig.tight_layout(); fig.savefig('both_corrected/figure.png',dpi=220)
