# U-duality orbits of BPS dyons whose attractor K3 surface is X_4 or one of its
# three Kummer quotients: count SL2-orbits of pairs (g, N), N of index r in Z^2,
# for fixed g, i.e. orbits of the proper automorph group of g on index-r sublattices.
from itertools import product
from fractions import Fraction
def hnf_sublattices(r):
    # index-r sublattices of Z^2 in Hermite normal form: columns (a,0),(b,d), a*d=r, 0<=b<a
    out=[]
    for a in range(1,r+1):
        if r%a: continue
        d=r//a
        for b in range(a): out.append((a,b,d))
    return out
def canon(v1,v2):
    # HNF of lattice spanned by integer vectors v1,v2 (as columns)
    import math
    # row-style HNF on the 2x2 matrix with columns v1,v2 -> lower triangular basis
    M=[[v1[0],v2[0]],[v1[1],v2[1]]]
    # make first row (x-coordinates) gcd in column 0 via column ops
    a,b=M[0]; 
    # extended euclid on columns
    c0=[M[0][0],M[1][0]]; c1=[M[0][1],M[1][1]]
    while c1[0]!=0:
        q=c0[0]//c1[0]; c0=[c0[0]-q*c1[0],c0[1]-q*c1[1]]; c0,c1=c1,c0
    if c0[0]<0: c0=[-c0[0],-c0[1]]
    if c1[1]<0: c1=[-c1[0],-c1[1]]
    # now basis c0=(A,B), c1=(0,D): lattice = {(A s, B s + D t)}
    A,B,D=c0[0],c0[1],c1[1]
    return (A,B%D,D)
def lattice(a,b,d):  # basis (a,b),(0,d) -> same convention as canon
    return canon((a,b),(0,d))
def automorphs(g):
    n,l,m=g; res=[]
    for p,q,s,t in product(range(-3,4),repeat=4):
        if p*t-q*s!=1: continue
        # g(p u + q v, s u + t v) == g(u,v)
        def ev(u,v): return n*u*u+l*u*v+m*v*v
        ok=all(ev(p*u+q*v,s*u+t*v)==ev(u,v) for u,v in [(1,0),(0,1),(1,1)])
        if ok: res.append((p,q,s,t))
    return res
def orbits(g,r):
    subs=set()
    for a in range(1,r+1):
        if r%a: continue
        D=r//a
        for B in range(D): subs.add(canon((a,B),(0,D)))
    auts=automorphs(g); seen=set(); k=0
    for L in subs:
        if L in seen: continue
        k+=1; A,B,D=L
        for p,q,s,t in auts:
            img=canon((p*A+q*B,s*A+t*B),(q*D,t*D)); seen.add(img)
    return len(subs),k,len(auts)
cases={'X_4 = Km(E_i x E_2i), T=diag(8,8)':(4,0,4),
       'Km(E_i x E_i), T=diag(4,4)':(2,0,2),
       'Km(E_2i x E_2i), T=diag(4,16)':(2,0,8),
       'Km(E_i x E_4i), T=diag(16,16)':(8,0,8)}
for name,g in cases.items():
    n,l,m=g; Delta=4*n*m-l*l
    print(name,' g=',g,' proper automorphs:',len(automorphs(g)))
    print('   r: number of orbits (Delta = r^2 *',Delta,')')
    print('   ',[ (r,orbits(g,r)[1]) for r in range(1,9)])
