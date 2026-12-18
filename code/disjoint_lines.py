# Sets of pairwise disjoint lines on the Fermat quartic, and which of them have
# a sum divisible by 2 in NS(X) (even eights, and sixteen disjoint lines giving
# a Kummer structure by Nikulin's criterion).
import os, itertools, sympy as sp
from sympy import Matrix
import networkx as nx
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'common.py')).read())
G48=Matrix(Gx)
B=[]
for i in range(48):
    T=B+[i]
    if G48.extract(T,T).rank()==len(T): B=T
    if len(B)==20: break
GB=G48.extract(B,B); assert abs(GB.det())==64
inv=GB.inv()
C=[inv*G48.extract(B,[i]) for i in range(48)]
for c in C: assert all(x.is_integer for x in c)
def even(S):
    v=sum((C[i] for i in S), sp.zeros(20,1))
    return all(int(x)%2==0 for x in v)
# disjointness graph
H=nx.Graph(); H.add_nodes_from(range(48))
for i in range(48):
    for j in range(i+1,48):
        if Gx[i][j]==0: H.add_edge(i,j)
cl=list(nx.find_cliques(H))
mx=max(len(c) for c in cl)
print('max number of pairwise disjoint lines:',mx)
mxs=[sorted(c) for c in cl if len(c)==mx]
print('number of maximal sets of that size:',len(mxs))
print('their sums divisible by 2 in NS:',sum(even(s) for s in mxs))
print('example:',mxs[0])
# all 8-subsets of pairwise disjoint lines (cliques of size 8 in H)
eights=set()
for c in cl:
    if len(c)>=8:
        for s in itertools.combinations(sorted(c),8): eights.add(s)
print('sets of 8 disjoint lines:',len(eights))
ev=[s for s in eights if even(s)]
print('of which even eights:',len(ev))
# per pairing type of lines (index//16)
from collections import Counter
print('pairing types of 16-sets:',Counter(tuple(sorted(Counter(i//16 for i in s).items())) for s in mxs))
print('pairing types of even eights:',Counter(tuple(sorted(Counter(i//16 for i in s).items())) for s in ev))
