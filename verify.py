#!/usr/bin/env python3
"""Finite checks for the Potts and random-cluster mixing bounds. Python >=3.8 and NumPy.
No web access, file output, sampling, or assumptions about large-L convergence.
ES partition coefficients are checked with integers before evaluation at v=sqrt(q).
Spectral checks are floating point.
"""
import math
from itertools import product, combinations
from collections import defaultdict
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")
tol = 3.e-10

def close(x, y, eps=tol):
    assert np.allclose(x, y, rtol=eps, atol=eps), np.max(np.abs(x-y))

def psd(m):
    close(m, m.T)
    v = np.linalg.eigvalsh((m+m.T)*.5)[0]
    assert v >= -tol, v

def grid(w,h,torus=False):
    E=[]
    for i in range(w*h):
        y,x=divmod(i,w)
        if torus or x+1<w: E.append((i,y*w+(x+1)%w))
        if torus or y+1<h: E.append((i,((y+1)%h)*w+x))
    return E

def labels(n,E,A,wire=()):
    c=list(range(n))
    for x,y in [(wire[0],t) for t in wire[1:]] + [e for i,e in enumerate(E) if A>>i&1]:
        a,b=c[x],c[y]
        if a!=b: c=[b if z==a else z for z in c]
    return c

def digits(n,q):
    return (np.arange(q**n)[:,None]//(q**np.arange(n))%q).astype(np.int16)

def groups(x):
    return np.unique(x,axis=0,return_inverse=True)[1].reshape(-1) if x.shape[1] else np.zeros(len(x),int)

def form(pi,states,block):
    # Quadratic form on unweighted coordinate vectors.
    s=groups(states[:,[j for j in range(states.shape[1]) if j not in block]])
    return np.diag(pi)-np.outer(pi,pi)*(s[:,None]==s)/np.bincount(s,pi)[s,None]

def critical(q):
    return math.sqrt(q)/(1+math.sqrt(q))

def chain(q,E,n):
    p=critical(q)
    S=digits(n,q); B=digits(len(E),2)
    Y=np.column_stack([S[:,u]==S[:,v] for u,v in E]).astype(int)
    z=Y.sum(1); m=B.sum(1)
    compatible=(Y@B.T == m)
    k=np.array([len(set(labels(n,E,i))) for i in range(len(B))])
    # Combinatorial ES identities checked coefficient by coefficient, not
    # merely at one numerical value of sqrt(q).
    assert np.array_equal(compatible.sum(0),q**k)
    for j in range(len(E)+1):
        assert np.array_equal(compatible[:,m==j].sum(1),
            [math.comb(int(i),j) if i>=j else 0 for i in z])
    W=compatible*np.sqrt(q)**m
    pi=W.sum(1)/W.sum(); rho=W.sum(0)/W.sum()
    K=W/W.sum(1)[:,None]; R=W.T/W.sum(0)[:,None]
    close(pi@K,rho);close(rho@R,pi)
    close(K@B,p*Y)
    P=K@R; Q=R@K
    close(P.sum(1),1);close(Q.sum(1),1)
    close(pi[:,None]*P, (pi[:,None]*P).T)
    close(rho[:,None]*Q, (rho[:,None]*Q).T)
    a=np.linalg.eigvalsh(np.sqrt(pi[:,None]/pi)*P)
    b=np.linalg.eigvalsh(np.sqrt(rho[:,None]/rho)*Q)
    close(a[-1],1)
    assert min(a[0],b[0])>-tol
    close(a[-min(len(a),len(b)):],b[-min(len(a),len(b)):])
    D=np.diag(pi)-pi[:,None]*P
    Dfk=np.diag(rho)-rho[:,None]*Q
    for x in range(n):
        psd(D-(1-p)**4*form(pi,S,[x]))
    local=sum(form(rho,B,[j]) for j in range(len(E)))
    psd(local-Dfk)
    psd(Dfk-local/(q*len(E)))
    # The star estimate summed over independent colour classes, for all
    # bond functions. The small graphs in chain() are bipartite.
    degree=max(sum(i in e for e in E) for i in range(n))
    eps=(1-p)**degree
    smooth=sum(K.T@form(pi,S,[x])@K for x in range(n))
    psd(2*(1/eps-1)*Dfk-smooth)
    c=B.T@(rho[:,None]*B)-np.outer(rho@B,rho@B)
    d=p*(1-p)*(pi@Y)
    close(B.T@Dfk@B,np.diag(d))
    close(c,np.diag(d)+p*p*(Y.T@(pi[:,None]*Y)-np.outer(pi@Y,pi@Y)))
    assert d.min()>=p*(1-p)/q-tol and d.max()<=p*(1-p)+tol
    mat=c/np.sqrt(d[:,None]*d)
    opt=np.linalg.eigvalsh(mat)[-1]
    uniform=c.sum()/d.sum()
    inv=1/(1-a[-2])
    assert uniform<=opt+tol and opt<=inv+tol
    if len(E)==4 and n==4: close(uniform,opt)
    if len(E)==3 and n==4: close(inv,opt) # forest
    if n==5: assert opt>uniform+1.e-6 and inv>opt+1.e-6
    # Direct worst-case total variation on the small graphs.
    A=np.eye(len(P)); t=0
    while np.abs(A-pi).sum(1).max()/2>.25:
        A=A@P;t+=1
        assert t<300
    assert (inv-1)*math.log(2)<=t+tol and t<=math.ceil(inv*math.log(2/math.sqrt(min(pi))))
    print("q=%d n=%d m=%d  energy=%.7f linear=%.7f relaxation=%.7f tTV=%d" %
          (q,n,len(E),uniform,opt,inv,t))

def collars(q):
    # 0-1-2,1-3-4 with A={0}, seed 4. Patch {2,3,4}.
    # On success 4 reaches neither 1 nor A. Several free domains occur.
    E=[(0,1),(1,2),(1,3),(3,4)]
    S=digits(5,q);p=critical(q)
    pi=(1+math.sqrt(q))**sum((S[:,i]==S[:,j]).astype(int) for i,j in E)
    pi/=pi.sum()
    # Matrix tests use a shorter path. Here check the full laws and all atoms.
    joint=defaultdict(lambda:defaultdict(float))
    outside=defaultdict(list)
    for i,s in enumerate(S):
        outside[tuple(s[1:])].append(i)
        for b in product(range(2),repeat=3):
            w=pi[i]
            for (x,y),a in zip(E[1:],b):
                v=p*(s[x]==s[y]);w*=v if a else 1-v
            if w==0:continue
            c=labels(5,E[1:],sum(a<<j for j,a in enumerate(b)))
            W=tuple(j for j in range(5) if c[j]==c[4])
            if 1 in W:continue
            U=tuple(j for j in range(5) if j not in W)
            joint[W,tuple(s[list(W)])][tuple(s[list(U)])]+=w
    assert set(W for W,_ in joint)=={(4,),(3,4)}
    for (W,sw),law in joint.items():
        U=[i for i in range(5) if i not in W]
        assert len(law)==q**len(U)
        ratios=[]
        for su,prob in law.items():
            val=dict(zip(U,su))
            ratios.append(prob/(1+math.sqrt(q))**sum(val[x]==val[y] for x,y in E if x in U and y in U))
        close(np.array(ratios),ratios[0])
    # Check the pair density given both exteriors and every nonincident
    # exterior bond (use T={3,4}, leaving exterior bond 1-2).
    r=defaultdict(list)
    for s,idx in outside.items():
        norm=pi[idx].sum()
        for i,j in product(idx,repeat=2):
            for b in [0,1]:
                pr=p*(s[0]==s[1]);pr=pr if b else 1-pr
                if pr==0: continue
                w=pi[i]*pi[j]*pr/norm
                local=(1+math.sqrt(q))**(int(s[0]==s[2])+int(s[2]==s[3]))
                r[tuple(S[i,:3]),S[j,0],b].append(w/local)
    for arr in r.values():
        assert len(arr)==q*q
        close(np.array(arr),arr[0])
    print("q=%d pair atoms %d, free exploration laws %d"%(q,len(r)*q*q,len(joint)))

def full_variance(q):
    # 0--1--2--3, A={0}, seed 3, T={2,3}. H demands closed edge 2--3.
    # Check inequalities (1),(3), transfer back to deterministic blocks
    # as PSD order on every real spin function, not a few samples.
    S=digits(4,q);p=critical(q)
    pi=(1+math.sqrt(q))**(S[:,:-1]==S[:,1:]).sum(1)
    pi/=pi.sum()
    D=form(pi,S,[0]);T=form(pi,S,[2,3])
    H=(1-p*(S[:,2]==S[:,3]))[:,None]*D
    b=1-p
    psd(2/b*(H+T)-D)
    exposed=np.zeros_like(D);combined=np.zeros_like(D)
    for w,prob in [([3],1-p*(S[:,2]==S[:,3])),
             ([2,3],p*(S[:,2]==S[:,3])*(1-p*(S[:,1]==S[:,2])))]:
        m=pi*prob
        ids=np.flatnonzero(m)
        U=[i for i in range(4) if i not in w]
        ix=np.ix_(ids,ids)
        exposed[ix]+=form(m[ids],S[ids],U)
        for B in ([0,1],[1,2]):
            combined[ix]+=form(m[ids],S[ids],set(U)&set(B))
    psd(exposed-H);psd(1/(1-p)*combined-exposed)
    psd(form(pi,S,[0,1])+form(pi,S,[1,2])-combined)

def activation():
    # Construct the activation kernel itself on an inhomogeneous square.
    from fractions import Fraction as R
    E=grid(2,2); m=len(E); masks=range(1<<m)
    B=digits(m,2)
    p=[R(1,23),R(1,3),R(35,36),R(3,5)]
    for q in [R(1),R(5,2),R(4)]:
        weights=[]; P=[]
        for i in masks:
            c=labels(4,E,i)
            clusters=sorted(set(c)); k=len(clusters)
            weights.append(q**k*math.prod(p[j] if i>>j&1 else 1-p[j] for j in range(m)))
            row=[R(0)]*(1<<m)
            for flags in product([0,1],repeat=k):
                active=dict(zip(clusters,flags))
                a=sum(flags)
                mass=(1/q)**a*(1-1/q)**(k-a)
                state={i:mass}
                for j,(v,w) in enumerate(E):
                    if not (active[c[v]] and active[c[w]]):continue
                    new=defaultdict(R)
                    for x,r in state.items():
                        new[x&~(1<<j)]+=r*(1-p[j])
                        new[x|(1<<j)]+=r*p[j]
                    state=new
                for x,r in state.items():row[x]+=r
            assert sum(row)==1
            P.append(row)
        for i,j in product(masks,repeat=2):
            assert weights[i]*P[i][j]==weights[j]*P[j][i]
        pi=np.array([float(v/sum(weights)) for v in weights])
        K=pi[:,None]*np.array(P,float)
        D=np.diag(pi)-K
        local=sum(form(pi,B,[j]) for j in range(m))
        psd(K);psd(D-local/(float(q)**2*m));psd(local-D)
    print("CM redraw: exact balance and numerical form comparisons at q=1, 5/2, 4")

def bond_restriction():
    # Two 2x2 squares, separated by one column. All four edges of
    # each square vary. In the intervening column we fix all five
    # remaining bonds, so that a path through T can wire vertices of A.
    from fractions import Fraction as R
    q=R(5,2)
    E=grid(5,2)
    A=[e for e in E if max(v%5 for v in e)<2]
    T=[e for e in E if min(v%5 for v in e)>2]
    Z=[e for e in E if e not in A+T]
    assert (len(A),len(T),len(Z))==(4,4,5)
    # Unnormalised Bernoulli masses, p_e in {1/4, 1/3, 1/2, 3/5}.
    def weight(edges,i,wire=()):
        odds=[R(1,3),R(1,2),R(1),R(3,2)]
        return q**len(set(labels(10,edges,i,wire)))*math.prod(
            odds[E.index(e)%4] for j,e in enumerate(edges) if i>>j&1)
    psi=[weight(T,t,(3,8)) for t in range(16)]
    H=[(t&3)!=3 for t in range(16)]
    b=sum(v for v,h in zip(psi,H) if h)/sum(psi)
    assert 0<b<1
    strict=False
    for z in range(32):
        w=[[weight(A+T+Z,x+16*t+256*z) for x in range(16)] for t in range(16)]
        # Conditional least-squares error for an observable ignoring T.
        g=[(3*x+z)%7-2*(x%2) for x in range(16)]
        W=[]
        for row in w:
            avg=sum(v*y for v,y in zip(row,g))/sum(row)
            W.append(sum(v*(y-avg)**2 for v,y in zip(row,g)))
        for t,j in product(range(16),range(4)):
            u=t|(1<<j)
            assert all(v*psi[u]>=a*psi[t] for v,a in zip(w[t],w[u]))
            assert W[t]*psi[u]>=W[u]*psi[t]
            strict |= W[t]*psi[u]>W[u]*psi[t]
        for mask in range(16):
            # Prefix can have edges in common with H.
            ids=[t for t in range(16) if not (t&mask)]
            assert sum(W[t] for t in ids if H[t])>=b*sum(W[t] for t in ids)
    assert strict
    print("q=5/2 exact FK restriction: 32 exteriors, 16 prefixes each, wired bound",b)

def pin_test(q):
    # Incompatible pins at opposite ends of a path. Enumerate every
    # decreasing event on the three edges and all pin choices up to symmetry.
    E=[(0,1),(1,2),(2,3)];p=critical(q)
    ideals=[np.array([bool(m>>i&1) for i in range(8)]) for m in range(256)
            if all(not(m>>i&1) or (m>>(i&j)&1) for i in range(8) for j in range(8))]
    assert len(ideals)==20
    A=np.array(ideals,dtype=float)
    for same in [True,False]:
        wire=(0,3) if same else ()
        counts=[]
        for i in range(8):
            c=labels(4,E,i,wire)
            counts.append(q**len(set(c)))
        density=np.array(counts)*np.sqrt(q)**digits(3,2).sum(1)
        un=density/density.sum()
        restricted=density.copy()
        if not same:restricted[-1]=0
        restricted/=restricted.sum()
        assert np.min((A*restricted)@A.T-np.outer(A@un,A@restricted))>=-tol
        if not same:assert np.min((A*restricted)@A.T-np.outer(A@restricted,A@restricted))<-1.e-5
        # Every possible partial history on a smaller graph below a larger one.
        for j in range(3):
            def probs(law):
                result={}
                for history in product((-1,0,1),repeat=3):
                    if history[j]!=-1:continue
                    ids=[i for i in range(8) if all(v<0 or (i>>u&1)==v for u,v in enumerate(history))]
                    if law[ids].sum()>0:
                        result[history]=sum(law[i] for i in ids if i>>j&1)/law[ids].sum()
                return result
            dom=np.array([q**len(set(labels(4,E,i,(0,3)))) for i in range(8)])*np.sqrt(q)**digits(3,2).sum(1)
            small=probs(restricted);large=probs(dom)
            for x,v in small.items():
                for y,w in large.items():
                    if all((a==-1 and b==-1) or 0<=a<=b for a,b in zip(x,y)):
                        assert v<=w+tol
    # Minimal sign counterexample on two edges with unlike pins.
    e=p/(p+q*(1-p)); u=e/(1+e)
    close(u,1/(2+math.sqrt(q)))
    print("q=%d decreasing-event tests %d, unlike-pin covariance %.8f"%(q,2*len(A)**2,-u*u))

def split_test(q):
    # Free induced subgraphs of a 3 by 2 rectangle, columns I,M,J.
    # The overlap estimate is for the actual spin marginal on I.
    E=grid(3,2);p=critical(q)
    dom=np.zeros(2)
    for a in range(1<<len(E)):
        c=labels(6,E,a,(2,5))
        dom[int(c[0]!=c[2] and c[3]!=c[2])]+=q**len(set(c))*math.sqrt(q)**bin(a).count('1')
    prob=dom[1]/dom.sum()
    worst=1.;gap=1.
    for mask in range(64):
        U=[v for v in range(6) if mask>>v&1]
        S=digits(len(U),q)
        Y=np.zeros(len(S),int)
        for x,y in E:
            if x in U and y in U:Y+=(S[:,U.index(x)]==S[:,U.index(y)])
        r=groups(S[:,[i for i,x in enumerate(U) if x%3==2]])
        l=groups(S[:,[i for i,x in enumerate(U) if x%3==0]])
        Z=np.zeros((max(r)+1,max(l)+1))
        np.add.at(Z,(r,l),(1+math.sqrt(q))**Y)
        C=Z/Z.sum(1)[:,None]
        overlap=np.minimum(C[:,None,:],C[None,:,:]).sum(2).min()
        worst=min(worst,overlap)
        D=Z/np.sqrt(Z.sum(1)[:,None]*Z.sum(0))
        s=np.linalg.svd(D,compute_uv=False)
        close(s[0],1)
        gap=min(gap,(1-(s[1] if len(s)>1 else 0))/2)
    assert prob<=worst+tol and gap>=prob/2-tol
    print("q=%d 64 shapes: FK avoidance %.8f, min overlap %.8f, gap >= %.8f"%(q,prob,worst,gap))

def delta(q):
    a=1/(1+math.sqrt(q))
    return a**3*(1+(q-1)*a)/(4*(1+(q-1)*a**4))

def zeta(a,up=False):
    # In-place subset or superset summation on a copy.
    v=a.copy()
    k=1
    while k<len(v):
        r=v.reshape((-1,2*k))
        if up:r[:,:k]+=r[:,k:]
        else:r[:,k:]+=r[:,:k]
        k*=2
    return v

def moments(S,E,B,kc,q,probs,G,dense=None):
    # Group spin states by their set of equal-colour bonds. This computes
    # exactly the linear action (up to rounding), without a dense torus chain.
    m=len(E);nopen=B.sum(1)
    bits=sum((S[:,x]==S[:,y]).astype(np.int64)<<j for j,(x,y) in enumerate(E))
    hist=np.bincount(bits,minlength=1<<m)
    ways=zeta(hist,True)
    assert np.array_equal(ways,q**kc)
    v=math.sqrt(q)
    def apply(f):
        cond=zeta(f*v**nopen)/(1+v)**nopen
        return zeta(hist*cond,True)/ways
    close(apply(np.ones(len(B))),np.ones(len(B)))
    g=G-probs@G
    g0=g.copy()
    ratios=[]
    for j in range(9):
        nxt=apply(g)
        if dense is not None: close(nxt,dense@g)
        num=np.sum(probs*g*g); den=np.sum(probs*g*(g-nxt))
        assert den>0 and num>=den-tol
        ratios.append(float(num/den))
        assert abs(probs@nxt)<2.e-9
        g=nxt
    assert min(np.diff(ratios))>=-tol
    seq=g0.copy()
    mom=[]
    for _ in range(6):
        mom.append(np.sum(probs*g0*seq))
        seq=apply(seq)
    for j in range(3):
        close(ratios[j],mom[2*j]/(mom[2*j]-mom[2*j+1]))
    if dense is not None:
        lam=np.linalg.eigvalsh(np.sqrt(probs[:,None]/probs)*dense)[-2]
        assert ratios[-1]<=1/(1-lam)+tol
    print("  B_0,1,2,4,8:", " ".join("%.7f"%ratios[j] for j in (0,1,2,4,8)))
    return ratios[0]

def projection(q,w,h,torus=False):
    # Enumerate all FK states and group by component partition. Also cross
    # check ES partition function and all bond-count moments through order 2
    # against an independent exhaustive spin enumeration, over Z[sqrt(q)].
    E=grid(w,h,torus);n=w*h;m=len(E);p=critical(q)
    B=digits(m,2); Z=np.zeros((m+1,),dtype=np.int64)
    ids=np.empty(len(B),int); table={}
    for i,row in enumerate(B):
        c=labels(n,E,i)
        key=tuple(c.index(t) for t in c)
        ids[i]=table.setdefault(key,len(table))
    k=np.empty(len(table),int)
    for key,i in table.items(): k[i]=len(set(key))
    kc=k[ids];cnt=B.sum(1)
    if torus:
        # Index faces by their lower left vertices. Each dual edge
        # corresponds to the absence of its perpendicular primal edge.
        dual=np.zeros(len(B),dtype=np.int64)
        for i in range(n):
            y,x=divmod(i,w)
            j=2*(((y-1)%h)*w+x)+1
            l=2*(y*w+(x-1)%w)
            dual+=(1-B[:,2*i].astype(np.int64))<<j
            dual+=(1-B[:,2*i+1].astype(np.int64))<<l
        assert set(cnt-n+kc-kc[dual]+1)=={0,1,2}
    np.add.at(Z,cnt,q**kc)
    S=digits(n,q)
    hist=np.bincount(sum((S[:,x]==S[:,y]).astype(int) for x,y in E),minlength=m+1)
    for j in range(m+1):
        assert Z[j]==sum(int(hist[t])*math.comb(t,j) for t in range(j,m+1))
    # detour event evaluated by explicit plaquettes
    index={frozenset(e):i for i,e in enumerate(E)}
    det=[]
    for j,(u,v) in enumerate(E):
        x,y=u%w,u//w
        if u//w==v//w:
            d=w if y+1<h else -w;col=y%2
        else:
            d=1 if x+1<w else -1;col=2+x%2
        alt=[index[frozenset(e)] for e in [(u,u+d),(u+d,v+d),(v,v+d)]]
        det.append((col,alt))
    probs=q**kc*np.sqrt(q)**cnt;probs/=probs.sum()
    for j,(col,alt) in enumerate(det):
        assert all(det[i][0]!=col for i in alt)
        assert probs[(B[:,alt].sum(1)==3)].sum()>=4*delta(q)-tol
    D=(1-p)*(probs@B)
    mass=np.bincount(ids,probs)
    means=np.stack([np.bincount(ids,probs*row)/mass for row in B.T],axis=1)
    err=B-means[ids]
    lost=err.T@(probs[:,None]*err)
    psd(lost-np.diag(delta(q)*D))
    eps=(1-p)**6/7
    psd(np.diag((1-eps)*D)-lost)
    # Greedy matching cover. Check the pair toggle identity for every
    # isolated candidate pair in every enumerated bond state.
    colors=[]
    for j,(x,y) in enumerate(E):
        others=[i for i,e in enumerate(E) if i!=j and set(e)&{x,y}]
        assert len(others)<=6
        colors.append(min(set(range(7))-{colors[i] for i in others if i<j}))
        loose=np.flatnonzero((B[:,j]==0)&(B[:,others].sum(1)==0))
        change=means[ids[loose+(1<<j)]]-means[ids[loose]]
        close(change,np.eye(m)[j])
    C=B.T@(probs[:,None]*B)-np.outer(probs@B,probs@B)
    rad=np.linalg.eigvalsh(C/np.sqrt(np.outer(D,D)))[-1]
    if torus or (w==h==2): close(rad,C.sum()/D.sum())
    vals,vectors=np.linalg.eigh(C/np.sqrt(np.outer(D,D)))
    u=vectors[:,-1]/np.sqrt(D)
    r=u@lost@u
    gain=(rad-r)/(1-r)
    assert delta(q)-tol<=r<1 and gain>=1+(rad-1)/(1-delta(q))-tol
    if m<=7:
        # Check the full Dirichlet identity independently of conditional means
        # using separate compatibility rows for every spin state.
        Y=np.column_stack([S[:,x]==S[:,y] for x,y in E]).astype(int)
        ok=(Y@B.T==cnt)
        WT=ok*(np.sqrt(q)**cnt)
        Q=(WT.T/WT.sum(0)[:,None])@(WT/WT.sum(1)[:,None])
        close(Q@err,np.zeros_like(err))
        M=means[ids];close(M.T@(probs[:,None]*(M-Q@M)),np.diag(D)-lost)
        if m==4:
            # At criticality an exact four-cycle witness
            close(4*delta(q),probs[B[:,1:].sum(1)==3].sum())
            if q==4:
                close(delta(q),1/56);close(rad,81/35)
    r0=moments(S,E,B,kc,q,probs,means[ids].sum(1),Q if m<=7 else None)
    close(r0,(C.sum()-lost.sum())/(D.sum()-lost.sum()))
    print("q=%d %dx%d %s: %d bonds states, %d partitions; Rlin=%.8f projected=%.8f delta=%.8f"%
        (q,w,h,'torus' if torus else 'free',len(B),len(table),rad,gain,delta(q)))

def locality(q):
    # All 2^(2^4) Boolean functions on a plaquette, plus signed
    # polynomials with prescribed interaction sets. Work in small batches.
    E=grid(2,2);S=digits(4,q);B=digits(4,2);p=critical(q)
    Y=np.column_stack([S[:,x]==S[:,y] for x,y in E]).astype(int)
    m=B.sum(1)
    weights=(Y@B.T==m)*np.sqrt(q)**m
    mu=weights.sum(0)/weights.sum()
    M=weights/weights.sum(1)[:,None]
    energy=np.diag(mu)-(weights.T@M)/weights.sum()
    cov=np.diag(mu)-np.outer(mu,mu)
    d=(1-p)*(mu@B)
    R=(B.T@cov@B).sum()/d.sum()
    assert d.min()>0
    # Weight of each assignment outside e and a compatible e.
    der=[]
    for i in range(4):
        off=np.flatnonzero(B[:,i]==0)
        weights_i=np.zeros(8)
        for a,x in enumerate(off):
            # If spin agreement fails for this edge it contributes zero.
            weights_i[a]=mu[x+(1<<i)]/p
        der.append((off,weights_i))
    def check(F):
        size=np.ones(len(F),int)
        onebit=np.zeros(len(F));lips=np.zeros((len(F),4))
        for i,(idx,prob) in enumerate(der):
            diff=F[:,idx+(1<<i)]-F[:,idx]
            lips[:,i]=np.abs(diff).max(1)
            support=sum((diff!=diff[:,np.arange(8)^(1<<j)]).any(1).astype(int) for j in range(3))
            size=np.maximum(size,1+support)
            onebit+=(diff**2)@prob*p*(1-p)
        v=((F@cov)*F).sum(1); en=((F@energy)*F).sum(1)
        proxy=lips@B.T
        vproxy=((proxy@cov)*proxy).sum(1)
        assert np.all(v<=vproxy+tol)
        assert np.all(vproxy<=R*((lips*lips)@d)+tol)
        assert np.all(onebit<=size*en+tol)
        lower=p*(1-p)*np.sum(lips**2,axis=1)*float(q)**(-size)*min(p,1-p)**(size-1)
        assert np.all(onebit>=lower-tol)
        assert np.all(v<=size*q**size*min(p,1-p)**(1-size)*R*en+1.e-8)
        return set(size)
    sizes_seen=set()
    for i in range(0,65536,1024):
        F=((np.arange(i,i+1024)[:,None]>>np.arange(16))&1).astype(float)
        sizes_seen.update(check(F))
    assert sizes_seen=={1,2,3,4}
    check(np.array([B@np.array([2.,-3.,1.,5.])+7*np.prod(B[:,:j],axis=1) for j in range(1,5)]))
    if q==4:close(q/min(p,1-p),12.)
    print("q=%d 65536 Boolean functions + signed polynomials, derivative sizes 1..4 checked"%q)

def concentric(q):
    # Four inner vertices, four radial edges, four outer vertices in a ring.
    # A small check of the domain-Markov/tail step (no RSW constant inferred).
    E=[(i,(i+1)%4) for i in range(4)]+[(i,i+4) for i in range(4)]+[(i+4,4+(i+1)%4) for i in range(4)]
    B=digits(12,2); S=B[:,:4].sum(1)
    def law(wire):
        c=np.array([len(set(labels(8,E,a,wire))) for a in range(4096)])
        density=q**c*np.sqrt(q)**B.sum(1)
        return density/density.sum()
    wired=law((4,5,6,7));free=law(())
    lower=free*(B[:,4:8].sum(1)==0); lower/=lower.sum()
    open_circuit=B[:,8:].sum(1)==4
    closed_cut=B[:,4:8].sum(1)==0
    assert np.any(open_circuit&closed_cut)
    for wire in ((),(4,5),(4,6),(4,5,6,7)):
        prob=law(wire)
        P=prob[open_circuit].sum();D=prob[closed_cut].sum()
        plus=prob*open_circuit/P; minus=prob*closed_cut/D
        close(np.bincount(S,plus),np.bincount(S,wired))
        close(np.bincount(S,minus),np.bincount(S,lower))
        assert (minus@S)<=free@S+tol and (plus@S)>=free@S-tol
        for cut in range(1,5):
            assert wired[S>=cut].sum()+tol>=prob[S>=cut].sum()>=free[S>=cut].sum()-tol
        sd=math.sqrt(prob@((S-prob@S)**2))
        assert (plus-minus)@S<=sd*(P**(-.5)+D**(-.5))+tol
        assert (wired-free)@S>0
    # Toy recursion with z=sqrt(b) and t=sqrt(patch cost).
    from fractions import Fraction as F
    for k in range(1,9):
        for z in [F(1,2),F(2,3),F(1,1)]:
            e=[F(2+i,7) for i in range(k)]
            x=F(3,7)
            for t in e:x=(x+t)/z
            assert x*x<=(k+1)*(F(3,7)**2+sum(t*t for t in e))/z**(2*k)
    print("q=%d nested-ring laws and rational variance budget checked"%q)

def sizes():
    # Test all rounding residues in a long interval and a few large scales.
    # Check extremal shorter lengths (all expressions affine between switches).
    for n in list(range(10000,100001))+[10**6-1,10**9+3,10**12+299]:
        h=n//1000
        assert 1000*h<=n<=1100*h
        assert 3*(4*n+80*h)//h<40000
        assert 8*h+2<n//100 and 2*(6*h)>=8*h+2
        assert n//12-3>8*h+2
        assert 100*(n+40*h)<=104*n
        assert 100*(3*n//4+1+40*h)<=80*n
        for s in [n,(n+1)//2,7*n//10,7*n//10+1]:
            x=n+40*h;y=s+40*h
            for a in [2*x//3,(2*x+2)//3]:
                assert 100*a<=70*n and max(a,y)<=2*min(a,y)
                n2,t2=max(a,y),min(a,y)
                assert 4*max((2*(n2+40*(n2//1000))+2)//3,t2+40*(n2//1000))<=3*n
    for h in [10,11,16,91,127,1000]:
        for d in range(h,1003*h,1 if h<20 else 11):
            k=d//h
            assert h<=d//k and (d+k-1)//k<=2*h
    print("scale rounding, periodic widths, buffers and two-level contraction checked")

def reachable(E,initial,removed):
    W=set(initial)
    while True:
        size=len(W)
        for x,y in E:
            if frozenset((x,y)) not in removed and (x in W or y in W):
                W.update((x,y))
        if len(W)==size:return W

def geometry():
    # A vertical dual cut avoids a horizontal primal path in the original strip,
    # but there really is a bypass in the added rows.
    E=grid(5,7); cut={frozenset((i*5+2,i*5+3)) for i in range(1,6)}
    base=[(x,y) for x,y in E if 10<=x<25 and 10<=y<25]
    assert 10 not in reachable(base,[14],cut)
    assert 10 in reachable(E,[14],cut)
    for n in (8,9,15,16):
        E=grid(n,n,True)
        for shift in range(n):
            def v(x,y):return (x+shift)%n+n*(y%n)
            a=n//4;b=3*n//4
            c=[{frozenset((v(t,j),v(t+1,j))) for j in range(n)} for t in (a,b)]
            src=v(0,1);dest=v(n//2,0)
            assert dest not in reachable(E,[src],c[0]|c[1])
            for one in c: assert dest in reachable(E,[src],one)
            box={v(i,j) for i in range(-2,3) for j in range(-2,3)}
            fence={frozenset((x,y)) for x,y in E if (x in box)!=(y in box)}
            assert reachable(E,[v(0,0)],fence)==box
        E=grid(n,n)
        for i,j in product((0,1,n//2,n-2,n-1),repeat=2):
            Q={x for x in range(n*n) if max(abs(x%n-i),abs(x//n-j))<=2}
            cut={frozenset((x,y)) for x,y in E if (x in Q)!=(y in Q)}
            assert reachable(E,[i+n*j],cut)==Q
    print("cut geometry: clipped corners, wrapped boxes, two cylinder cuts and one-cut failure checked")

def main():
    # Ising sanity check for the upper-bound argument.
    pin_test(2);collars(2);full_variance(2);split_test(2);chain(2,grid(2,2),4)
    for q in [3,4]:
        pin_test(q); collars(q);full_variance(q);split_test(q);concentric(q);locality(q)
        for n,E in [(4,grid(4,1)),(4,grid(2,2)),(5,grid(2,2)+[(3,4)])]:
            chain(q,E,n)
        for w,h,period in [(2,2,False),(3,2,False),(3,3,False),(3,3,True)]:
            projection(q,w,h,period)
        iota=3*(24/5)/8-1 if q==3 else .5
        close(2-2*iota, .4 if q==3 else 1)
        for L in (256,1024,4096,16384,65536):
            r=L//16
            assert 2*r+r//4+1<4*r and 2*(4*r+r//4+1)<L
            close((2*L)**2*(2*L)**(-2*iota)/(L**2*L**(-2*iota)),2**(2-2*iota))
    activation();bond_restriction();sizes();geometry()
    print("PASS. Finite tests only. RSW, critical powers and all-size deductions are not numerical conclusions.")

if __name__=='__main__':
    main()
