"""Standalone 256 bit contraction and completion verifier. See accompanying proof."""
import os
for key in ('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
from itertools import combinations, product
import argparse,json,math,copy
from fractions import Fraction
from flint import arb,acb,acb_mat,arb_mat,ctx,fmpz_poly
import numpy as np
from scipy.linalg import inv
HERE=Path(__file__).resolve().parent
CASES={5:(23,2,'c3'),7:(47,3,'varw'),6:(36,2,'wh'),8:(64,3,'wh')}
def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _reject_json_constant(val: str) -> None:
    raise ValueError(f'Non-standard JSON numeric constant rejected: {val!r}')


need = _require
def eye(n):
    M=acb_mat(n,n)
    for i in range(n):M[i,i]=1
    return M
def star(M):return M.conjugate().transpose()
def tr(A,B):return (A*B).trace().real
def phase(x,y):return acb(0,arb.pi()*x/y).exp()
def probes(n):
    for i in range(n):
        for j in range(i+1):
            for c in ([1,acb(0,1)] if i!=j else [1]):
                E=acb_mat(n,n)
                E[i,j]=c
                E[j,i]=E[i,j].conjugate()
                yield E
def columns(E,cols):
    return acb_mat([[E[i,j] for j in cols] for i in range(E.nrows())])
def spectrum(C,dims):
    E=[]
    for j,n in enumerate(dims):
        T=C*phase(-2*j,3)
        H=(eye(C.nrows())+T+T*T)/3
        need(abs(H.trace()-n)<arb('1e-60'),'spectral dimension')
        E.append(H)
    return E
def c3():
    C=acb_mat(5,5)
    for j in range(3):C[(j+1)%3,j]=1
    C[3,3]=C[4,4]=-arb(1)/2
    C[3,4]=arb(3).sqrt()/2
    C[4,3]=-C[3,4]
    E=spectrum(C,[1,2,2])
    return C,[columns(T,[0,3]) for T in E[1:]]
def clifford(d):
    # C0 e_j = A^j v, Bv=v, A=w^r X^a Z^b, B=w^s X^c Z^e.
    a,b,r,c,e,s,t,dims={6:(1,5,-1,3,4,-6,-3,[3,1,2]),8:(1,3,-7,7,6,4,-14,[3,2,3])}[d]
    need((a*e-b*c)%d==1 and (r+a*b*(d-1))%2==0 and (s+c*e*(d-1))%2==0,'Weyl relations')
    m=d//math.gcd(c,d)
    # Store exponents in zeta_(4d), so C0^3 = zeta_(4d)^t I is checked exactly.
    h=4*d
    v={};i=q=0
    for _ in range(m):
        v[i]=q%h
        q+=2*(s+2*e*i)
        i=(i+c)%d
    need(i==0 and q%h==0 and len(v)==m,'clock cyclic vector')
    H=acb_mat(d,d)
    M=[]
    for j in range(d):
        M.append(v)
        for i,q in v.items():H[i,j]=phase(q,2*d)/arb(m).sqrt()
        v={(i+a)%d:(q+2*(r+2*b*i))%h for i,q in v.items()}
    cycl=fmpz_poly.cyclotomic(h)
    for j in range(d):
        co=[[0]*h for _ in range(d)]
        for k,u in M[j].items():
            for l,w in M[k].items():
                for i,y in M[l].items():co[i][(u+w+y)%h]+=1
        for sign in (-1,1):co[j][(t+sign*(h//8))%h]-=m*math.isqrt(m//2)
        need(all((fmpz_poly(col)%cycl)==0 for col in co),'exact Clifford cube')
    C=H*phase(-t,6*d)
    E=spectrum(C,dims)
    todo=set(product(range(d),repeat=2))-{(0,0)}
    orbits=[]
    while todo:
        i,j=min(todo)
        orbit=set()
        for _ in range(3):
            orbit.update([(i,j),(-i%d,-j%d)])
            i,j=(a*i+c*j)%d,(b*i+e*j)%d
        need((i,j)==min(todo) and orbit<=todo,'orbit closure')
        orbits.append(sorted(orbit))
        todo-=orbit
    return E,dims,orbits
def displacement(d,p):
    a,b=p
    H=acb_mat(d,d)
    for j in range(d):H[(j+a)%d,j]=phase(2*b*j,d)
    return H
def cycles():
    def rot(i):return i if i>=21 else 3*(i//3)+(i+1)%3
    todo=set(combinations(range(23),2))
    out=[]
    while todo:
        i,j=min(todo)
        u=set()
        for _ in range(3):
            u.add(tuple(sorted((i,j))))
            i,j=rot(i),rot(j)
        todo-=u
        out.append(sorted(u))
    return out
def normals(d,h,w):
    W=[acb_mat(d,d) for _ in range(2)]
    deriv=[[acb_mat(d,d) for _ in range(2)] for _ in w]
    s=arb(2)/d
    for j in range(3):
        z=phase(2*j,3)*(acb(1-h*h,2*h)/(1+h*h))*s.sqrt()
        W[0][j,j]=z.real
        W[1][j,j]=z.imag
    if d==5:blocks=[(1/arb(5).sqrt(),arb(0),[])]
    else:
        x,y=w
        u2=s-x*x
        need(u2>0,'second block x')
        u=u2.sqrt()
        v=-x*y/u
        blocks=[(x,y,[(1,0),(0,1)]),(u,v,[(-x/u,-y*s/(u*u*u)),(0,-x/u)])]
    lower=[]
    for i,(x,y,dxy) in zip(range(3,d,2),blocks):
        z2=s-x*x-y*y
        need(z2>0,'normal square root')
        lower.append(z2.lower())
        z=z2.sqrt()
        def put(T,a,b,c):
            T[0][i,i],T[0][i+1,i+1]=a,-a
            T[1][i,i],T[1][i+1,i+1]=b,-b
            T[1][i,i+1]=T[1][i+1,i]=c
        put(W,x,y,z)
        for D,(dx,dy) in zip(deriv,dxy):put(D,dx,dy,-(x*dx+y*dy)/z)
    return W,deriv,lower

# Each point is a sum of mutually orthogonal charts. U ranges over the orbit.
# For P=A(A*A)^(-1)A*, d tr(TP)=2 Re tr(G* dA), G=(I-P)T A(A*A)^(-1).
def chart(A,B,start,rows):
    V=A*(star(A)*A).inv()
    P=V*star(A)
    return P,[(start,star(B)*(eye(A.nrows())-P),V,rows)]
def plane(d,k,piv,x,start):
    rows=[i for i in range(d) if i not in piv]
    A=acb_mat(d,k)
    for j,i in enumerate(piv):A[i,j]=1
    t=start
    for i in rows:
        for j in range(k):
            A[i,j]=acb(x[t],x[t+1]);t+=2
    return chart(A,eye(d),start,rows),t
def lines(bases,x,t):
    P=acb_mat(bases[0].nrows(),bases[0].nrows())
    parts=[]
    for B in bases:
        m=B.ncols()
        v=acb_mat(m,1,[acb(1)]+[acb(x[t+2*i],x[t+2*i+1]) for i in range(m-1)])
        H,g=chart(B*v,B,t,range(1,m))
        P+=H;parts+=g;t+=2*(m-1)
    return (P,parts),t
def rotate(pt,U):
    P,G=pt
    return U*P*star(U),[(j,L*star(U),U*V,r) for j,L,V,r in G]
def evaluate(data,x,jac=True):
    d=data['D'];n,k,mode=CASES[d]
    tau=arb(k*(n*k-d))/(d*(n-1))
    F=[]; entries={}
    def eq(val,*grad):
        row=len(F);F.append(val)
        if not jac:return
        for (_,parts),H in grad:
            for start,L,V,rows in parts:
                G=(L*H*V)*2
                col=start
                for i in rows:
                    for j in range(G.ncols()):
                        for u in (G[i,j].real,G[i,j].imag):
                            key=(row,col)
                            entries[key]=entries.get(key,0)+u
                            col+=1
    t=0;points=[];info={}
    if mode=='wh':
        E,dims,orbits=clifford(d)
        bases=[]
        for j,cols in enumerate(data['basis']):
            if not cols:continue
            B=columns(E[j],cols)
            (star(B)*B).inv()
            bases.append(B)
        pt,t=lines(bases,x,0)
        P=pt[0]
        for orb in orbits[:-1]:
            U=displacement(d,orb[0])
            H=U*P*star(U)
            eq(tr(P,H)-tau,(pt,H+star(U)*P*U))
        info['orbits']=[[*o[0],len(o)] for o in orbits]
        points=[pt]
    else:
        if d==5:C,bases=c3()
        for piv in data['pivots']:
            pt,t=plane(d,k,piv,x,t)
            points.append(pt)
            if d==5:points.extend([rotate(pt,C),rotate(pt,C*C)])
        if d==5:
            for swaps in data['swap']:
                pt,t=lines([columns(B,[v,1-v]) for B,v in zip(bases,swaps)],x,t)
                points.append(pt)
            tight=[B*H*star(B) for B in bases for H in probes(2)]
            normals_at=range(0,21,3)
            orbits=cycles()
        else:
            tight=list(probes(d))[:-1]
            normals_at=range(n-1)
            orbits=[[pair] for pair in combinations(range(n),2)]
        S=sum((p[0] for p in points),acb_mat(d,d))-eye(d)*(arb(n*k)/d)
        for T in tight:eq(tr(T,S),*((p,T) for p in points))
        W,dW,lower=normals(d,arb(data.get('tan_half',0))/2**160,x[t:])
        info['z_squared_lower']=[str(u) for u in lower]
        for i in normals_at:
            for a,H in enumerate(W):
                eq(tr(H,points[i][0]),(points[i],H))
                if jac:
                    for j,M in enumerate(dW):entries[len(F)-1,t+j]=tr(M[a],points[i][0])
        t+=len(dW)
        omit=set(data['omit'])
        for idx,orb in enumerate(orbits):
            if idx in omit:continue
            i,j=orb[0]
            A,B=points[i],points[j]
            eq(tr(A[0],B[0])-tau,(A,B[0]),(B,A[0]))
    need(t==len(x) and len(F)=={5:90,7:1126,6:6,8:10}[d],'system dimensions')
    return F,entries,[p[0] for p in points],info

def norm(M):
    out=arb(0)
    for i in range(M.nrows()):
        s=sum(M[i,j].abs_upper() for j in range(M.ncols())).upper()
        need(s.is_finite(),'nonfinite bound')
        if s>out:out=s
    return out
def defect(M):
    m=M.nrows()
    for i in range(m):M[i,i]-=1
    return norm(M)
def check_inverse(M):
    V=M.inv()
    err=defect(V*M)
    need(err<arb(1)/2,'inverse enclosure')
    return V,dict(order=M.nrows(),inverse_norm=str(norm(V)),defect=str(err))
def complete(data,P):
    d=data['D'];n,k,_=CASES[d]
    Q=[H-eye(d)*(arb(k)/d) for H in P]
    R=acb_mat([H.entries() for H in Q])
    K=(R*star(R)).real
    for i,j in product(range(n),repeat=2):K[i,j]+=arb(k*(d-k))/(d*(n-1))
    Ki,ks=check_inverse(K)
    U=acb_mat(Ki)*R
    U=[acb_mat(d,d,row) for row in U.tolist()]
    orbits=cycles() if d==5 else [[p] for p in combinations(range(n),2)]
    rows=data.get('rows',list(range(95)))
    E=list(probes(d))[:-1]
    L=arb_mat(len(rows),len(rows))
    for j,o in enumerate(data['omit']):
        val=[0]*n
        M=acb_mat(d,d)
        for a,b in orbits[o]:
            val[a]+=1;val[b]+=1
            M+=Q[a]*U[b]+Q[b]*U[a]
        val.extend(tr(M,H) for H in E)
        for i,r in enumerate(rows):L[i,j]=val[r]
    _,ls=check_inverse(L)
    return dict(K=ks,L=ls,omitted_pairs=sum(len(orbits[o]) for o in data['omit']))
def check_all(data,points):
    # Necessary checks only. Exact recovery follows from completion or group averaging.
    d=data['D'];n,k,mode=CASES[d]
    if mode=='wh':
        P=points[0]
        points=[U*P*star(U) for U in (displacement(d,p) for p in product(range(d),repeat=2))]
    need(len(points)==n,'point count')
    def check(z):
        need(z.contains(0) and abs(z)<arb('1e-22'),'inconsistent full box')
    for P in points:
        check(P.trace()-k)
        for z in (P-star(P)).entries()+(P*P-P).entries():check(z)
    for z in (sum(points,acb_mat(d,d))-eye(d)*(arb(n*k)/d)).entries():check(z)
    tau=arb(k*(n*k-d))/(d*(n-1))
    for i,j in combinations(range(n),2):
        z=(points[i]*points[j]).trace()
        check(z-tau)
        need(z.real<k,'distinctness')
    return n*(n-1)//2
def validate(data):
    def integer(z):return not isinstance(z,bool) and isinstance(z,int) and abs(z)<2**180
    def indices(v,m,b):
        need(type(v)==list and len(v)==m and all(integer(i) and 0<=i<b for i in v) and len(set(v))==m,'index list')
    need(type(data)==dict and all(integer(data.get(q)) for q in ('D','N','k')),'triple type')
    d=data['D']
    need(d in CASES and (data['N'],data['k'],data.get('mode'))==CASES[d],'unsupported triple')
    fields={'D','N','k','mode','coords','fixed'}
    fields.update({5:['pivots','swap','rows','omit'],7:['pivots','omit','tan_half'],6:['basis'],8:['basis']}[d])
    need(set(data)==fields,'schema')
    m={5:92,7:1130,6:6,8:10}[d]
    need(type(data['coords'])==list and len(data['coords'])==m and all(map(integer,data['coords'])),'dyadic coordinates')
    indices(data['fixed'],{5:2,7:4,6:0,8:0}[d],1128 if d==7 else m)
    if d in (5,7):
        need(type(data['pivots'])==list and len(data['pivots'])==(7 if d==5 else 47),'pivot count')
        for p in data['pivots']:indices(p,data['k'],d)
        if d==5:
            indices(data['rows'],17,47)
            indices(data['omit'],17,85)
            S=data['swap']
            need(type(S)==list and len(S)==2 and all(type(r)==list and len(r)==2 and all(integer(i) and i in (0,1) for i in r) for r in S),'fixed lines')
        else:
            need(integer(data['tan_half']),'angle')
            indices(data['omit'],95,1081)
    else:
        need(type(data['basis'])==list and len(data['basis'])==3,'basis count')
        for B,h in zip(data['basis'],[3,0,2] if d==6 else [3,2,3]):indices(B,h,d)
def verify(data):
    need(ctx.prec==256,'precision')
    validate(data)
    d,n,k=data['D'],data['N'],data['k']
    x=[arb(a)/2**160 for a in data['coords']]
    cols=[j for j in range(len(x)) if j not in data['fixed']]
    index={j:i for i,j in enumerate(cols)}
    rho=arb(2)**-100
    box=[z+arb(0,rho) if i in index else z for i,z in enumerate(x)]
    F=evaluate(data,x,False)[0]
    _,entries,points,info=evaluate(data,box)
    m=len(F)
    need(m==len(cols),'nonsquare slice')
    J=arb_mat(m,m)
    for (i,j),a in entries.items():
        if j in index:J[i,index[j]]=a
    # Binary64 only proposes an exact dyadic matrix Y. All acceptance tests use balls.
    A=np.zeros((m,m))
    for (i,j),a in entries.items():
        if j in index:A[i,index[j]]=float(a.mid())
    Y=arb_mat(inv(A).tolist())
    eta=norm(Y*arb_mat(m,1,F))
    need(eta<rho,'center correction')
    kappa=defect(Y*J)
    need(kappa<arb(1)/2 and eta+kappa*rho<rho,'contraction')
    if d in (5,7):info.update(complete(data,points))
    pairs=check_all(data,points)
    return dict(D=d,N=n,k=k,tau=str(Fraction(k*(n*k-d),d*(n-1))),mode=data['mode'],precision=ctx.prec,
                dimension=m,radius='2^-100',eta=str(eta),kappa=str(kappa),pair_enclosures=pairs,**info,verdict='PASS')
def unique(items):
    need(len(dict(items))==len(items),'duplicate key')
    return dict(items)
def _loads_strict(text):
    return json.loads(text,object_pairs_hook=unique,parse_constant=_reject_json_constant)
def read(path):
    return _loads_strict(path.read_text())
def controls(paths):
    samples={p['D']:p for p in map(read,paths)}
    need(set(samples)==set(CASES),'incomplete tests')
    for d,s in samples.items():
        print('positive',d,verify(s)['verdict'],flush=True)
    def test(d,name,fun):
        s=copy.deepcopy(samples[d]);fun(s)
        try:verify(s)
        except (ValueError,ZeroDivisionError,np.linalg.LinAlgError) as e:
            print('negative',d,name,'REJECT',str(e),flush=True)
        else:raise RuntimeError('corruption accepted '+name)
    def test_raw(name,fun):
        try:fun()
        except ValueError as e:
            print('negative','json',name,'REJECT',str(e),flush=True)
        else:raise RuntimeError('corruption accepted '+name)
    test(5,'duplicate orbit',lambda s:s['omit'].__setitem__(0,s['omit'][1]))
    test(5,'duplicate minor row',lambda s:s['rows'].__setitem__(0,s['rows'][1]))
    test(5,'singular completion rows',lambda s:s.update(rows=list(range(17))))
    test(5,'wrong fixed line',lambda s:s['swap'][0].__setitem__(0,1-s['swap'][0][0]))
    test(7,'invalid normal domain',lambda s:s['coords'].__setitem__(-2,2**160))
    test(7,'frozen active normal',lambda s:s['fixed'].__setitem__(0,1128))
    test(7,'altered normal',lambda s:s['coords'].__setitem__(-1,s['coords'][-1]+2**140))
    test(6,'false overlap override',lambda s:s.update(tau='4/7'))
    test(6,'moved center',lambda s:s['coords'].__setitem__(0,s['coords'][0]+2**110))
    test(8,'missing eigenline',lambda s:s['basis'].__setitem__(1,[]))
    test(8,'swapped components',lambda s:s['coords'].reverse())
    test(8,'invalid scalar type',lambda s:s['coords'].__setitem__(0,True))
    test(8,'boolean D',lambda s:s.__setitem__('D',True))
    test(8,'nan coordinate',lambda s:s['coords'].__setitem__(0,float('nan')))
    test(8,'infinity coordinate',lambda s:s['coords'].__setitem__(0,float('inf')))
    test_raw('JSON NaN',lambda:_loads_strict('{"D": NaN}'))
    test_raw('JSON Infinity',lambda:_loads_strict('{"D": Infinity}'))
    test_raw('JSON -Infinity',lambda:_loads_strict('{"D": -Infinity}'))
    print('ALL CONTROLS PASS')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--threads',type=int,choices=[1],default=1)
    ap.add_argument('--selftest',action='store_true')
    ap.add_argument('certs',type=Path,nargs='*')
    args=ap.parse_args()
    ctx.prec=256;ctx.threads=args.threads
    paths=args.certs or sorted((HERE.parent/'certificates'/'cap_reduced').glob('*.json'))
    if args.selftest:controls(paths)
    else:
        need(len(paths)>0,'no certificates')
        for p in paths:print(json.dumps(verify(read(p))),flush=True)
