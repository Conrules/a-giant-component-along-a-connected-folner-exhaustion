"""Finite checks for A Giant Component along a Connected Folner Exhaustion.

The tests cover site connectivity, the trimmed trees in the contact estimate
and the two orders of exposure on a four-cycle. Use Python 3.10 or later.
"""
from itertools import combinations
from collections import Counter
from functools import lru_cache
import json
from operator import or_
from functools import reduce

assert __debug__, "Run without -O."
counts = Counter()

def bits(mask):
    while mask:
        a = mask & -mask
        yield a
        mask ^= a

def subsets(mask):
    s = mask
    while s:
        yield s
        s = (s-1) & mask
    yield 0

def union(items):
    return reduce(or_, items, 0)

def reach(edge_masks, opens, inside, source):
    """Cluster union using only edges fully contained in the induced set."""
    x = inside & source
    while True:
        y = x
        for i, e in enumerate(edge_masks):
            if opens & (1<<i) and not (e & ~inside) and (e & x):
                y |= e
        if x == y:
            return y
        x = y

def incidence(n, edges):
    hs = [1<<v for v in range(n)]
    links = []
    for j,(x,y) in enumerate(edges):
        z = 1<<(n+j)
        for v in (x,y):
            hs[v] |= z
            links.append(((1<<v)|z, v))
    return tuple(hs), tuple(links)

def check_sites():
    # Compare every private-vertex component with ordinary site connectivity.
    for n in range(1,6):
        W=(1<<n)-1
        pairs=list(combinations(range(n),2))
        for em in range(1<<len(pairs)):
            edges=[e for i,e in enumerate(pairs) if em>>i & 1]
            graph=[(1<<x)|(1<<y) for x,y in edges]
            if reach(graph, -1, W, 1)!=W:
                continue
            counts["connected_labelled_hosts"]+=1
            hs,_=incidence(n,edges)
            V=union(hs)
            for p in range(1<<n):
                for x in bits(W):
                    normal=reach(graph,-1,p,x) if p & x else x
                    private=reach(hs,p,V,x) & W
                    assert normal==private
                    counts["site_root_states"]+=1

def check_tests():
    # All partitions on a triangle. Test every connected rooted tree of
    # incidence links, including trees cut short by hyperedges touching D.
    n=3
    hs,links=incidence(n,list(combinations(range(n),2)))
    W=(1<<n)-1
    V=union(hs)
    roots=[]
    for sel in range(1,1<<len(links)):
        ls=[L for i,L in enumerate(links) if sel>>i&1]
        B=union(v for v,_ in ls)
        if B.bit_count()!=len(ls)+1:
            continue
        if reach([v for v,_ in ls],-1,B,B&-B)!=B:
            continue
        for x in bits(B):
            roots.append((ls,B,x))
    for D in subsets(V):
        if not D&W: continue
        for K in subsets(V^D):
            if not K&W: continue
            U=V^D^K
            for ls,B,x in roots:
                if x&D: continue
                Bs=reach([v for v,i in ls if not hs[i]&D],-1,B,x)
                assert not Bs&D
                for p in range(1<<n):
                    X=reach(hs,p,U,Bs)
                    L=any(e&D and e&X for e in hs)
                    toK=any(p>>i&1 and not e&D and e&X and e&K
                            for i,e in enumerate(hs))
                    # The maximum attained mass tests every possible m.
                    M=max((reach(hs,p,V,v)&W).bit_count() for v in bits(B&W))
                    Q=bool(Bs&K or toK or (X&W).bit_count()>=M)
                    assert L or Q
                    old=sum((e&K).bit_count() for e in hs if e&D)
                    added=sum((e&X).bit_count() for e in hs if e&D)
                    new=sum((e&(K|X)).bit_count() for e in hs if e&D)
                    assert new==old+added
                    if L:
                        assert new>=old+1
                    counts["trimmed_test_configurations"]+=1
                    if old==new-1 and L and any(e&D and e&X and e&K for e in hs):
                        counts["repeated_contact_examples"]+=1

def check_reveal(edges,W,V):
    # All possible red unions of components, all source sets and final fields.
    @lru_cache(None)
    def C(p,U,x): return reach(edges,p,U,x)
    for p in range(1<<len(edges)):
        comps=[]
        U=V
        while U:
            c=C(p,V,U&-U)
            comps.append(c)
            U^=c
        for redmask in range(1<<len(comps)):
            red=union(c for i,c in enumerate(comps) if redmask>>i&1)
            untouched=sum(1<<i for i,e in enumerate(edges) if not e&red)
            for A in subsets(W&~red):
                if not A: continue
                for final in range(1<<len(edges)):
                    D=C(p|final,V,A)
                    Dp=C(p|(final&untouched),V^red,A)
                    crossing=sum(1<<i for i,e in enumerate(edges) if e&red and e&Dp)
                    assert not p&crossing
                    assert bool(D&red)==bool(crossing&final)
                    if not D&red: assert D==Dp
                    counts["red_set_source_final_states"]+=1

def main():
    check_sites()
    check_tests()
    edges=[(0,1),(1,2),(2,3),(3,0)]
    hs,_=incidence(4,edges)
    check_reveal(hs,15,union(hs))
    check_reveal(tuple((1<<x)|(1<<y) for x,y in edges),15,15)
    assert counts["repeated_contact_examples"]>0
    print(json.dumps(dict(counts),indent=2,sort_keys=True))

if __name__=="__main__":
    main()

