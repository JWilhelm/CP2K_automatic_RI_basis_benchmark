"""Table of all levels: G0W0 energies with the automatic RI basis before and after the fix and with two reference RI bases."""
import re,sys,os
K=['before_SMALL','before_LARGE','before_HUGE','after_SMALL','after_LARGE','after_HUGE','def2','single']
def read(f):
    if not os.path.exists(f): return None
    t=open(f,errors='replace').read()
    if 'PROGRAM ENDED' not in t: return None
    lev=[];spin=[]
    for b in re.split(r'Molecular orbital   E_SCF',t)[1:]:
        for l in b.split('\n')[1:]:
            m=re.match(r'\s+(\d+) \( (occ|vir) \)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)',l)
            if not m: break
            spin.append((int(m[1]),m[2],float(m[3]))); lev.append(float(m[6]))
    return dict(states=spin,E=lev,n=int(re.search(r'Number of auxiliary basis functions:\s+(\d+)',t)[1]),
        time=float(re.findall(r'^ CP2K +1 .* (\S+)$',t,re.M)[-1]),mem=float((re.findall(r'Estimated peak process memory \[MiB\]\s+(\d+)',t) or [0])[-1]))
if __name__=='__main__':
    for m in ['TiCl4','Ferrocene','NiCO4','Cu_acac_2','ZnMe2','GaMe3']:
        d={}
        for k in K:
            p=f"{m}/{k}/run.out"; d[k]=read('node/'+p) or read(p)
        r=d['def2']
        if not r: print(m,'no reference yet'); continue
        print('\n#',m); print('state      E_SCF'+''.join(f'{k:>14}' for k in K))
        for i,s in enumerate(r['states']):
            if s[2]<-30: continue
            print(f'{s[0]:3d} {s[1]} {s[2]:9.3f}'+''.join(f"{d[k]['E'][i]:14.3f}" if d[k] else '             -' for k in K))
        for q in('n','time','mem'): print(f'{q:17s}'+''.join(f"{d[k][q]:14.0f}" if d[k] else '             -' for k in K))
        for k in K[:-2]:
            if d[k]:
                e=[abs(a-b) for a,b,s in zip(d[k]['E'],r['E'],r['states']) if s[2]>-30]; print(f'{k:14s} mean {sum(e)/len(e)*1000:6.0f} max {max(e)*1000:6.0f} meV')
