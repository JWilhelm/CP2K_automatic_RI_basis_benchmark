"""Mean and largest deviation (meV) of the G0W0@PBE levels with PBE energy above -30 eV: regularised runs against the
def2-QZVPP-RI reference and against the same RI basis set without regularisation (where that run finished)."""
import os,sys; sys.path.insert(0,'.')
from table import read
def dev(a,b):
    e=[abs(x-y)*1000 for x,y,s in zip(a['E'],b['E'],b['states']) if s[2]>-30]; return f"{sum(e)/len(e):7.1f} {max(e):7.1f}"
for m in ['GaMe3','TiCl4','ZnMe2','NiCO4','node/Ferrocene','node/Cu_acac_2','two/anth/aug']:
    ref=read(m+'/def2/run.out')
    for k in ['SMALL','MEDIUM','LARGE','HUGE']:
        plain=read(f'{m}/after_{k}/run.out')
        if plain and ref: print(f'{m:15s} {k:6s} plain  vs def2 {dev(plain,ref)}  time {plain["time"]:.0f}')
        for u in ['0','1e-10','1e-9','1e-8']:
            r=read(f'regularized/mu_{u}/{m}/after_{k}/run.out')
            if r: print(f'{m:15s} {k:6s} {u:6s}'+(f' vs def2 {dev(r,ref)}' if ref else '')+(f'  vs plain {dev(r,plain)}' if plain else '')+f'  time {r["time"]:.0f}')
