#!/usr/bin/env python3
"""Independent checks. Does not use the modular orientation-count routine."""
from itertools import permutations, combinations, product
from math import factorial, sqrt
from fractions import Fraction
from collections import Counter
import json


def graph(p):
    n=len(p)
    return tuple(frozenset(j for j in range(n) if (i-j)*(p[i]-p[j])<0)
                 for i in range(n))


def strong_sets(adj):
    n=len(adj);V=frozenset(range(n));mods=[]
    for mask in range(1,1<<n):
        s=frozenset(i for i in range(n) if mask>>i&1)
        if all(not(adj[v]&s) or s<=adj[v] for v in V-s):mods.append(s)
    return [s for s in mods if all(not(s&t) or s<=t or t<=s for t in mods)]


def direct_realizers(p):
    n=len(p)
    # Represent the forced second order by all its ordered pairs. Test via
    # triple transitivity directly, independently of the score criterion.
    for order in permutations(range(n)):
        pos={v:i for i,v in enumerate(order)}
        rel=set();q=set();good=True
        for i,j in combinations(range(n),2):
            if p[i]<p[j]:
                if pos[i]>pos[j]:good=False;break
                rel.add((i,j))
            elif pos[i]<pos[j]:
                rel.add((j,i));q.add((i,j))
            else:
                rel.add((i,j));q.add((j,i))
        if good and all((i,k) in rel for i,j in rel for jj,k in rel if j==jj):
            yield q


def canonical_record(p,q,strong):
    """Encode and reconstruct pi,Q using quotient data, checking all edges."""
    n=len(p);adj=graph(p)
    def rec(s):
        if len(s)==1:return ('leaf',)
        candidates=[t for t in strong if t<s]
        children=[t for t in candidates if not any(t<u for u in candidates)]
        children.sort(key=min)
        assert frozenset().union(*children)==s
        assert sum(map(len,children))==len(s)
        for t in children:
            assert max(t)-min(t)+1==len(t)
            vals=[p[v] for v in t]
            assert max(vals)-min(vals)+1==len(t)
        order=sorted(range(len(children)),key=lambda j:min(p[v] for v in children[j]))
        rank=[order.index(j) for j in range(len(children))]
        dirs=set()
        for i,j in combinations(range(len(children)),2):
            left,right=children[i],children[j]
            across={(u,v) for u in left for v in right if v in adj[u]}
            if across:
                assert len(across)==len(left)*len(right)
                forward=sum((u,v) in q for u,v in across)
                assert forward in (0,len(across))
                dirs.add((i,j) if forward else (j,i))
        return rank,dirs,[rec(t) for t in children]
    def rebuild(record):
        if record==('leaf',):return [0],set()
        rank,dirs,kids=record
        built=[rebuild(k) for k in kids]
        sizes=[len(v) for v,e in built]
        offsets=[sum(sizes[:j]) for j in range(len(kids))]
        valoff=[sum(sizes[t] for t in range(len(kids)) if rank[t]<rank[j]) for j in range(len(kids))]
        newp=[];newq=set()
        for j,(v,e) in enumerate(built):
            newp.extend(x+valoff[j] for x in v)
            newq.update((a+offsets[j],b+offsets[j]) for a,b in e)
        for j,k in dirs:
            newq.update((a,b) for a in range(offsets[j],offsets[j]+sizes[j])
                        for b in range(offsets[k],offsets[k]+sizes[k]))
        return newp,newq
    result=rebuild(rec(frozenset(range(n))))
    assert result==(list(p),q),(p,q,result)


def color_count(n):
    pairs=list(combinations(range(n),2));indices={p:i for i,p in enumerate(pairs)}
    return sum(all(c[indices[i,k]] in (c[indices[i,j]],c[indices[j,k]])
                   for i,j,k in combinations(range(n),3))
               for c in product(range(3),repeat=len(pairs)))


def equitable_count(n):
    L=tuple(range(n));R=L[::-1];orders=(L,L,R,R)
    initial=[[set(order[:j]) for j in range(n+1)] for order in orders]
    return sum(all(sum(v in initial[j][cuts[j]] for j in range(4))==2 for v in range(n))
               for cuts in product(range(n+1),repeat=4))


def main():
    data=json.load(open('exact_results.json'));report={}
    for n in range(7):
        histogram=Counter();tested=0
        for p in permutations(range(n)):
            qs=list(direct_realizers(p));histogram[len(qs)]+=1
            if n:
                strong=strong_sets(graph(p))
                for s in strong:
                    assert max(s)-min(s)+1==len(s)
                    vals=[p[v] for v in s]
                    assert max(vals)-min(vals)+1==len(s)
                if n<=5:
                    for q in qs:canonical_record(p,q,strong);tested+=1
        a=sum(k*v for k,v in histogram.items())
        assert a==data[n]['a']
        assert dict(histogram)=={int(k):v for k,v in data[n]['realizer_histogram'].items()}
        b=Fraction(a,factorial(n))
        assert b>=1 and (n<2 or b>=3-Fraction(3,factorial(n)))
        assert b<=(n+1)*3**n
        if n<=5: assert color_count(n)==a
        report[n]=dict(a=a,number_of_permutations=factorial(n),reconstructions=tested)
        print('independent realizer audit',n,a,flush=True)
    counts={n:equitable_count(n) for n in range(11)}
    assert all(v==(n+1)*(2*n+1) for n,v in counts.items())
    assert counts[1]>2**2
    assert data[2]['p']=='3/8'
    # Check the numerical prior lower constant with an explicit interval.
    assert 3.2974<2*sqrt(__import__('math').e)<3.2975
    output=dict(all_passed=True,direct_counts=report,equitable_counts=counts,
                strongest_case_tests=['all strong modules are intervals (n<=6)',
                'quotient orientations uniform and encode/decode is exact (n<=5)',
                'direct transitivity counts agree with modular counts (n<=6)',
                'full three-color enumeration agrees (n<=5)',
                'uniform n^2 insertion strengthening fails',
                'multiplicative constant one strengthening fails'])
    json.dump(output,open('independent_audit.json','w'),indent=2)
    print('PASS: independent audit')

if __name__=='__main__':main()
