"""Lowest eigenvalue of the normalised Coulomb matrix V_PQ and Cholesky decomposition with relative shifts of the diagonal
for stacks of 1, 2 and 4 molecules (distance d along the shortest axis), RI basis set after the correction."""
import sys,numpy as np,pyscf,scipy.linalg as sl,time
sys.path.insert(0,'..'); import autoaux as A
Z=dict(H=(1,0,1),C=(6,1,4),O=(8,1,6),Ti=(22,2,12),Cl=(17,1,7),Fe=(26,2,16),Ni=(28,2,18),Cu=(29,2,11),Zn=(30,2,20),Ga=(31,2,13))
D='../runtime_after/data/BASIS_AUG_MOLOPT_GTH'
def basis(el,c,norm):
    z,lval,q=Z[el]
    for n in (f'aug-TZVP-MOLOPT-GTH-q{q}-tier-2','aug-TZVP-MOLOPT-GTH-tier-2'):
        try: s=A.read(D,el,n); break
        except KeyError: pass
    out=[]
    for a,b,n,emax,nv in A.aux(s,z,lval,c,norm)[2]:
        if n==0: continue
        bm=1.8 if a<=2*lval else min(A.bv[a:b+1])
        e=[emax*bm**-j for j in range(n)]
        for l,k in zip(range(a,b+1),nv):
            k=min(k,n)
            if k==0: continue
            S=np.array([[(4*x*y)**(.25*(2*l+3))/(x+y)**(l+1.5) for y in e] for x in e])
            X=np.linalg.inv(np.linalg.cholesky(S)).T[:,:k]
            if k<n: X[k:,k-1]=1.
            out.append([l]+[[e[i]]+list(X[i]) for i in range(n)])
    return out

f,d,ns,c=sys.argv[1],float(sys.argv[2]),[int(x) for x in sys.argv[3].split(',')],sys.argv[4]
L=[x.split() for x in open(f).read().splitlines()[2:]]; L=[x for x in L if len(x)>=4]
R=np.array([[float(y) for y in x[1:4]] for x in L]); R-=R.mean(0); ax=np.argmin(np.ptp(R,axis=0)); el=[x[0] for x in L]
bas={e:basis(e,['SMALL','MEDIUM','LARGE','HUGE'].index(c),1) for e in set(el)}
for n in ns:
    t=time.time(); atoms=[(e,tuple(r+d*k*np.eye(3)[ax])) for k in range(n) for e,r in zip(el,R)]
    mol=pyscf.gto.M(atom=atoms,basis=bas,verbose=0,spin=None); V=mol.intor('int2c2e'); s=1/np.sqrt(np.diag(V)); V=V*s*s[:,None]
    out=[]
    for mu in (0,1e-12,1e-11,1e-10,1e-9):
        W=V.copy(); W[np.diag_indices(len(W))]+=mu
        try: np.linalg.cholesky(W); out.append(f'{mu:.0e} ok')
        except np.linalg.LinAlgError: out.append(f'{mu:.0e} FAILS')
    w=sl.eigh(V,eigvals_only=True); print(f,c,'molecules',n,'N',len(V),'lowest %.1e highest %.1e'%(w[0],w[-1]),'; '.join(out),'%.0fs'%(time.time()-t),flush=True)
