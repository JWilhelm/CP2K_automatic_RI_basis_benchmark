import math,sys
def dfac(n):
    r=1
    while n>1: r*=n; n-=2
    return r
def read(fn,el,name):
    L=open(fn).read().splitlines()
    for i,s in enumerate(L):
        t=s.split()
        if t and t[0]==el and name in t[1:]: break
    else: raise KeyError((el,name))
    L=[x.split('#')[0].split() for x in L[i+1:]]; L=[x for x in L if x]
    ns=int(L[0][0]); k=1; sets=[]
    for _ in range(ns):
        h=list(map(int,L[k])); k+=1
        ls=[l for l,n in zip(range(h[1],h[2]+1),h[4:]) for _ in range(n)]
        rows=[list(map(float,x)) for x in L[k:k+h[3]]]; k+=h[3]
        sets.append((ls,[r[0] for r in rows],[[r[1+j] for r in rows] for j in range(len(ls))]))
    return sets
def keyfig(sets,norm):
    lmax=max(max(s[0]) for s in sets)
    zmin=[1e300]*10; zmax=[0]*10; zeff=[0]*10
    for ls,z,c in sets:
        for j,l in enumerate(ls):
            zmin[l]=min(zmin[l],*z); zmax[l]=max(zmax[l],*z)
            g=[a*(x**(.25*(2*l+3)) if norm else 1) for a,x in zip(c[j],z)]
            re=rn=0
            for a,x in zip(g,z):
                for b,y in zip(g,z):
                    re+=a*b*.5*math.factorial(l+1)/(x+y)**(l+2)
                    rn+=a*b*math.sqrt(math.pi)*.5**(l+2)*dfac(2*l+1)/(x+y)**(l+1.5)
            r=re/rn
            zeff[l]=max(zeff[l],(math.factorial(l+1)/dfac(2*l+1))**2*2**(2*l+1)/(math.pi*r*r))
    return lmax,zmin,zmax,zeff
bv=[1.8,2.0,2.2,2.2,2.3]+[3.0]*14; fv=[20.,4.,4.,3.5,2.5]+[2.]*14
def aux(sets,z,lval,cntrl,norm):
    lmax,zmin,zmax,zeff=keyfig(sets,norm)
    pmin=[1e300]*19;pmax=[0]*19;peff=[0]*19
    for a in range(lmax+1):
        for b in range(a,lmax+1):
            for l in range(b-a,a+b+1):
                pmax[l]=max(pmax[l],zmax[a]+zmax[b]); pmin[l]=min(pmin[l],zmin[a]+zmin[b]); peff[l]=max(peff[l],zeff[a]+zeff[b])
    linc=2 if z>18 else 1
    laux=[max(2*lval,lmax+linc)]*2+[max(2*lval,lmax+linc+1),max(2*lmax,lmax+linc+2)]
    laux=laux[cntrl]
    pend=[0]*19;bval=[0]*19;nval=[0]*19
    for l in range(2*lmax+1,laux+1): pmin[l]=pmax[l]=peff[l]=pend[l]=peff[2*lmax]
    for l in range(laux+1):
        if l<=2*lval: pend[l]=min(fv[l]*peff[l],pmax[l]); bval[l]=1.8
        else: pend[l]=peff[l]; bval[l]=bv[l]
        nval[l]=max(math.ceil(math.log(pend[l]/pmin[l])/math.log(bval[l])+1e-10),0)
    S=[[0,lval]]
    for l in range(lval+1,laux+1):
        if nval[l]<nval[lval]-1: break
        S[0][1]=l
    if laux>S[0][1]:
        if lval==0 or 2*lval<=S[0][1]+1: S.append([S[0][1]+1,laux])
        else:
            S.append([S[0][1]+1,min(2*lval,laux)]); lx=S[1][1]
            for l in range(lx+1,laux+1):
                if nval[l]<nval[lx]-1: break
                S[1][1]=l
            if laux>S[1][1]: S.append([S[1][1]+1,laux])
    out=[];nf=0
    for a,b in S:
        am=max(pend[a:b+1]);ai=min(pmin[a:b+1]);bm=min(bval[a:b+1])
        n=max(math.ceil(math.log(am/ai)/math.log(bm)+1e-10),0)
        out.append((a,b,n,round(ai*bm**(n-1),2) if n else 0,nval[a:b+1])); nf+=sum((2*l+1)*min(n,nval[l]) for l in range(a,b+1))
    return zeff[:lmax+1],pend[:laux+1],out,nf
if __name__=="__main__":
    d=sys.path[0]+'/data/'
    B='BASIS_AUG_MOLOPT_GTH'
    for el,z,lval,name,f in [('Zn',30,2,'aug-TZVP-MOLOPT-GTH-q20-tier-2',B),('Zn',30,2,'aug-TZVP-MOLOPT-GTH-q12-tier-2',B),('Cu',29,2,'aug-TZVP-MOLOPT-GTH-q11-tier-2',B),('Cu',29,2,'DZVP-MOLOPT-SR-GTH','BASIS_MOLOPT'),('Ti',22,2,'aug-TZVP-MOLOPT-GTH-q12-tier-2',B),('Ga',31,2,'aug-TZVP-MOLOPT-GTH-q13-tier-2',B),('Fe',26,2,'aug-TZVP-MOLOPT-GTH-q16-tier-2',B),('O',8,1,'TZV2P-MOLOPT-GTH','BASIS_MOLOPT'),('O',8,1,'aug-TZVP-MOLOPT-GTH-tier-2',B),('H',1,0,'TZV2P-MOLOPT-GTH','BASIS_MOLOPT'),('O',8,1,'cc-TZV2P-GTH','BASIS_ccGTH')]:
        try: s=read(d+f,el,name)
        except KeyError as e: print('missing',e); continue
        print('==',el,name)
        for c,cn in enumerate(['SMALL','MEDIUM','LARGE','HUGE']):
            if c==0: 
              for n in (0,1): print('   zeff','new' if n else 'old',[round(x,2) for x in aux(s,z,lval,c,n)[0]])
            for n in (0,1):
                r=aux(s,z,lval,c,n); print('  ',cn,'new' if n else 'old',r[3],[(a,b,m,e) for a,b,m,e,_ in r[2]],'pend',[round(x,1) for x in r[1]])
