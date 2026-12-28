import math,os,sys
sys.path.insert(0,'..'); import autoaux as A
D=[d for d in os.listdir('../tr') if d.startswith('cp2k-')][0]; D='../tr/'+D+'/data/'
c,s=math.cos,math.sin; pi=math.pi
def td(M,X,r): k=r/3**.5; return [(M,0,0,0)]+[(X,a*k,b*k,d*k) for a,b,d in((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))]
def cp(z,off=0):
    o=[]
    for i in range(5):
        a=2*pi*i/5+off; o+=[('C',1.216*c(a),1.216*s(a),z),('H',2.30*c(a),2.30*s(a),z)]
    return o
def methyl(x,y,ux,uy):   # CH3 at (x,y) pointing outwards along (ux,uy)
    o=[('C',x,y,0)]
    px,py=-uy,ux
    for k in range(3):
        a=2*pi*k/3+pi/2
        o.append(('H',x+.36*ux+1.03*(c(a)*px),y+.36*uy+1.03*(c(a)*py),1.03*s(a)))
    return o
nico=td('Ni','C',1.84)+[('O',*x[1:]) for x in td('Ni','O',2.98)[1:]]
acac=[('Cu',0,0,0)]
for sx in(1,-1):
    for sy in(1,-1):
        acac+=[('O',sx*1.36,sy*1.38,0),('C',sx*2.63,sy*1.25,0)]+methyl(sx*3.38,sy*2.56,sx*.5,sy*.866)
    acac+=[('C',sx*3.28,0,0),('H',sx*4.37,0,0)]
mol={'TiCl4':(td('Ti','Cl',2.17),1),'Ferrocene':([('Fe',0,0,0)]+cp(1.66)+cp(-1.66),1),'NiCO4':(nico,1),'Cu_acac_2':(acac,2),
 'ZnMe2':([('Zn',0,0,0)]+methyl(1.93,0,1,0)+methyl(-1.93,0,-1,0),1),
 'GaMe3':([('Ga',0,0,0)]+sum([methyl(1.97*c(a),1.97*s(a),c(a),s(a)) for a in(0,2*pi/3,4*pi/3)],[]),1)}
q={'H':1,'C':4,'O':6,'Cl':7,'Ti':12,'Fe':16,'Ni':18,'Cu':11,'Zn':20,'Ga':13}
orb=lambda e:f'aug-TZVP-MOLOPT-GTH-q{q[e]}-tier-2'
z={'H':1,'C':6,'O':8,'Cl':17,'Ti':22,'Fe':26,'Ni':28,'Cu':29,'Zn':30,'Ga':31}
# reference 2: single Gaussians with exponents from the smallest to the largest sum of two orbital exponents, factor 1.8
with open('BASIS_RI_SINGLE_GAUSSIANS','w') as f:
    for e in q:
        lm,zmin,zmax,_=A.keyfig(A.read(D+'BASIS_AUG_MOLOPT_GTH',e,orb(e)),1)
        sets=[]
        for l in range(0,min(2*lm,6)+1):
            P=[(zmin[a]+zmin[b],zmax[a]+zmax[b]) for a in range(lm+1) for b in range(a,lm+1) if b-a<=l<=a+b]
            lo=min(p[0] for p in P);hi=max(p[1] for p in P); n=math.ceil(math.log(hi/lo)/math.log(1.8))
            sets+=[(l,lo*(hi/lo)**(k/n)) for k in range(n+1)]
        f.write(f'{e} RI-SINGLE-GAUSSIANS\n{len(sets)}\n'+''.join(f'1 {l} {l} 1 1\n {x:.8f} 1.0\n' for l,x in sets))
        print(e,'single Gaussians',sum(2*l+1 for l,_ in sets))
def inp(name,atoms,mult,kind,cntrl=None):
    geo=kind=='geo'; el=list(dict.fromkeys(a[0] for a in atoms)); L=[]
    w=L.append
    size=2*max(max(abs(x) for x in a[1:]) for a in atoms)+10
    w(f'&GLOBAL\n  PROJECT {name}\n  RUN_TYPE {"GEO_OPT" if geo else "ENERGY"}\n  PRINT_LEVEL MEDIUM\n&END GLOBAL')
    if geo: w('&MOTION\n  &GEO_OPT\n    MAX_ITER 60\n  &END GEO_OPT\n&END MOTION')
    w('&FORCE_EVAL\n  METHOD Quickstep\n  &DFT')
    for b in(['BASIS_MOLOPT'] if geo else ['BASIS_AUG_MOLOPT_GTH','../BASIS_def2_QZVPP_RI','../BASIS_RI_SINGLE_GAUSSIANS']): w('    BASIS_SET_FILE_NAME '+b)
    w('    POTENTIAL_FILE_NAME POTENTIAL_UZH')
    if mult>1: w(f'    UKS T\n    MULTIPLICITY {mult}')
    if not geo: w('    SORT_BASIS EXP\n    WFN_RESTART_FILE_NAME ../scf.wfn') if False else None
    if cntrl: w(f'    AUTO_BASIS RI_AUX {cntrl}')
    w(f'    &MGRID\n      CUTOFF {500 if geo else 1200}\n      REL_CUTOFF 60\n    &END MGRID\n    &POISSON\n      PERIODIC NONE\n      PSOLVER MT\n    &END POISSON')
    w('    &SCF\n      SCF_GUESS '+('ATOMIC' if geo or kind=='scf' else 'RESTART')+'\n      EPS_SCF 1.0E-6\n      MAX_SCF 25\n      &OT\n        MINIMIZER DIIS\n        PRECONDITIONER FULL_SINGLE_INVERSE\n      &END OT\n      &OUTER_SCF\n        EPS_SCF 1.0E-6\n        MAX_SCF 30\n      &END OUTER_SCF\n    &END SCF')
    w('    &XC\n      &XC_FUNCTIONAL PBE\n      &END XC_FUNCTIONAL')
    if kind not in('geo','scf'):
        w('      &WF_CORRELATION\n        &RI_RPA\n          QUADRATURE_POINTS 100\n          &GW\n            CORR_MOS_OCC 200\n            CORR_MOS_VIRT 5\n            RI_SIGMA_X\n            SELF_CONSISTENCY G0W0\n          &END GW\n        &END RI_RPA\n      &END WF_CORRELATION')
    w(f'    &END XC\n  &END DFT\n  &SUBSYS\n    &CELL\n      ABC {size:.1f} {size:.1f} {size:.1f}\n      PERIODIC NONE\n    &END CELL\n    &TOPOLOGY\n      COORD_FILE_FORMAT XYZ\n      COORD_FILE_NAME '+('start.xyz' if geo else '../geometry.xyz')+'\n      &CENTER_COORDINATES\n      &END CENTER_COORDINATES\n    &END TOPOLOGY')
    for e in el:
        b=('DZVP-MOLOPT-SR-GTH' if e!='Zn' else 'DZVP-MOLOPT-SR-GTH-q12') if geo else orb(e)
        w(f'    &KIND {e}\n      BASIS_SET {b}')
        if kind=='def2': w('      BASIS_SET RI_AUX def2-qzvpp-rifit')
        if kind=='single': w('      BASIS_SET RI_AUX RI-SINGLE-GAUSSIANS')
        w(f'      POTENTIAL GTH-PBE-q{12 if geo and e=="Zn" else q[e]}\n    &END KIND')
    w('  &END SUBSYS\n&END FORCE_EVAL')
    return '\n'.join(L)+'\n'
for n,(a,m) in mol.items():
    for k,cn in [('geo',None),('scf',None),('def2',None),('single',None)]+[(k,c) for k in('before','after') for c in('SMALL','LARGE')]+[('before','HUGE'),('after','HUGE')]:
        d=f'{n}/{k}'+(f'_{cn}' if cn else ''); os.makedirs(d,exist_ok=True)
        open(d+'/run.inp','w').write(inp(n,a,m,k,cn))
    open(f'{n}/geo/start.xyz','w').write(f'{len(a)}\n\n'+''.join('%s %.5f %.5f %.5f\n'%x for x in a))
