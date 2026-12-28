"""Figure of the pull request: (a) error of the G0W0@PBE levels and (b) run time against the size of the RI basis set (RI functions per orbital basis function)."""
import sys; sys.path.insert(0,'.')
import re
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from table import read
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':9,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic'})
name={'GaMe3':'Ga(CH$_3$)$_3$','node/Cu_acac_2':'Cu(C$_5$H$_7$O$_2$)$_2$','TiCl4':'TiCl$_4$','NiCO4':'Ni(CO)$_4$','node/Ferrocene':'Fe(C$_5$H$_5$)$_2$','ZnMe2':'Zn(CH$_3$)$_2$'}
marker=dict(zip(name,'osD^vP'))
versions=[('{m}/before_{s}/run.out','#d55e00','current CP2K master'),('regularized/mu_1e-9/{m}/after_{s}/run.out','#0072b2','this pull request')]
def n_ao(f): return int(re.search(r'Number of orbital functions:\s+(\d+)',open(f,errors='replace').read())[1])
def error(run,ref):
    e=[abs(x-y)*1000 for x,y,s in zip(run['E'],ref['E'],ref['states']) if s[2]>-30]; return sum(e)/len(e)
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,3.4),gridspec_kw=dict(width_ratios=[1.35,1]))
for m in name:
    ref=read(m+'/def2/run.out')
    for f,c,l in versions:
        files=[f.format(m=m,s=s) for s in('SMALL','LARGE','HUGE')]; runs=[read(p) for p in files]
        x=[r['n']/n_ao(p) for r,p in zip(runs,files)]; e=[error(r,ref) for r in runs]; t=[r['time']/60 for r in runs]
        print(m,l,'RI/AO',['%.2f'%v for v in x],'meV',['%.0f'%v for v in e],'min',['%.1f'%v for v in t],'reference RI/AO %.2f'%(ref['n']/n_ao(m+'/def2/run.out')))
        a.plot(x,e,color=c,marker=marker[m],ms=5,lw=1)
        if m.startswith('node'): b.plot(x,t,color=c,marker=marker[m],ms=5,lw=1)
a.set_ylabel('Mean absolute deviation of\nG$_0$W$_0$@PBE energies (meV)'); a.set_ylim(0,300); a.yaxis.set_major_locator(MultipleLocator(50))
b.set_ylabel('Run time on one node (min)'); b.set_ylim(0,32); b.yaxis.set_major_locator(MultipleLocator(5))
box=dict(frameon=True,fancybox=False,edgecolor='black',facecolor='white',framealpha=1,fontsize=7.5)
colours=[Line2D([],[],color=c,lw=2,label=l) for f,c,l in versions]
a.legend(handles=colours+[Line2D([],[],color='black',marker=marker[m],ls='',ms=5,label=name[m]) for m in name],loc='upper right',**box)
b.legend(handles=colours+[Line2D([],[],color='black',marker=marker[m],ls='',ms=5,label=name[m]) for m in name if m.startswith('node')],loc='upper left',bbox_to_anchor=(.0,.9),**box)
for x,l in((a,'(a)'),(b,'(b)')):
    x.set_xlim(1.8,6); x.xaxis.set_major_locator(MultipleLocator(1)); x.set_xlabel('RI functions per orbital basis function')
    x.grid(True,color='.85',lw=.5); x.set_axisbelow(True); x.text(.02,.975,l,transform=x.transAxes,va='top',bbox=dict(fc='white',ec='none',pad=1))
fig.tight_layout(); fig.savefig('error_and_run_time_against_RI_size.png',dpi=220)
