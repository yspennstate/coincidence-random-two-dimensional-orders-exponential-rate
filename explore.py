#!/usr/bin/env python3
"""Exact computations for this paper. Standard library only; no simulation."""
from itertools import permutations
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import factorial
import json


def ranks(order):
    r = [0]*len(order)
    for k,v in enumerate(order): r[v] = k
    return r


def relation(a,b):
    n=len(a); ra=ranks(a); rb=ranks(b)
    return tuple((i,j) for i in range(n) for j in range(n)
                 if i!=j and ra[i]<ra[j] and rb[i]<rb[j])


def brute(n):
    perms=list(permutations(range(n)))
    counts=Counter(relation(a,b) for a in perms for b in perms)
    numerator=sum(v*v for v in counts.values())
    return numerator, len(counts), Counter(counts.values())


def realizer_direct(p):
    """Fix first coordinate identity, enumerate candidate first realizer orders.
    The second order is forced. A tournament is transitive iff scores distinct.
    """
    n=len(p); ans=0
    for a in permutations(range(n)):
        ra=ranks(a)
        if any(p[i]<p[j] and ra[i]>ra[j] for i in range(n) for j in range(i+1,n)):
            continue
        scores=[0]*n
        for i in range(n):
            for j in range(i+1,n):
                before = True if p[i]<p[j] else ra[i]>ra[j]
                scores[j if before else i]+=1
        if len(set(scores))==n: ans+=1
    return ans


@lru_cache(None)
def orientations(adj):
    """Transitive orientation count by exhaustive strong modules (small n).
    Uses graph modular decomposition; separate checks use realizer_direct.
    """
    n=len(adj)
    if n<=1: return 1
    full=(1<<n)-1
    def components(complement=False):
        unseen=full; out=[]
        while unseen:
            seed=unseen & -unseen; comp=0; stack=seed
            while stack:
                bit=stack & -stack; stack-=bit
                if comp & bit: continue
                comp|=bit; v=bit.bit_length()-1
                neighbors=(full ^ adj[v] ^ bit) if complement else adj[v]
                stack |= neighbors & unseen & ~comp
            unseen &= ~comp; out.append(comp)
        return out
    def sub(mask):
        vs=[v for v in range(n) if mask>>v&1]
        return tuple(sum(1<<j for j,w in enumerate(vs) if adj[v]>>w&1) for v in vs)
    cs=components()
    if len(cs)>1:
        ans=1
        for c in cs: ans*=orientations(sub(c))
        return ans
    cs=components(True)
    if len(cs)>1:
        ans=factorial(len(cs))
        for c in cs: ans*=orientations(sub(c))
        return ans
    modules=[]
    for mask in range(1,full):
        if mask & (mask-1)==0: continue
        if all((adj[v]&mask) in (0,mask) for v in range(n) if not mask>>v&1):
            modules.append(mask)
    strong=[m for m in modules if all(not(m&t) or (m&t)==m or (m&t)==t for t in modules)]
    maximal=[m for m in strong if not any(m!=t and m&t==m for t in strong)]
    covered=0; ans=2
    for m in maximal:
        covered|=m; ans*=orientations(sub(m))
    return ans


def inversion_graph(p):
    n=len(p); adj=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if p[i]>p[j]: adj[i]|=1<<j; adj[j]|=1<<i
    return tuple(adj)


def run(maxn=7):
    rows=[]
    for n in range(maxn+1):
        hist=Counter(orientations(inversion_graph(p)) for p in permutations(range(n)))
        a=sum(k*v for k,v in hist.items()); b=Fraction(a,factorial(n))
        if n<=5:
            num,types,unused=brute(n)
            assert num==factorial(n)*a
        else: types=None
        if n<=5:
            for p in permutations(range(n)):
                assert orientations(inversion_graph(p))==realizer_direct(p),p
        row=dict(n=n,a=a,b=str(b),b_float=float(b),p=str(b/factorial(n)**2),types=types,
                 realizer_histogram=dict(sorted(hist.items())))
        rows.append(row)
        print(n,a,str(b),flush=True)
        assert b>=1
        assert b<=(n+1)*3**n
        with open('exact_results.json','w') as f: json.dump(rows,f,indent=2)
    return rows

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--maxn',type=int,default=7)
    args=parser.parse_args();run(args.maxn)
