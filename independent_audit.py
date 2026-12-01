#!/usr/bin/env python3
"""Independent this paper audit. Python standard library; exact integer arithmetic.

No imports from this paper, no modular theorem used for the principal exact count.
The count enumerates three-color triangular arrays by backtracking and checks
the normalization separately by hashing all labelled realizers through n=5.
Run: python3 independent_audit.py --max-n 9 --tree-n 50
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, log, exp
from pathlib import Path
import hashlib
import json
import time


def popcount(x):
    return bin(x).count('1')


def triangular_counts(N):
    """Enumerate arrays c(i,k) in {c(i,j),c(j,k)} without graph decomposition.

    Append vertex k and assign c(i,k) in descending i. All constraints newly
    created at i are then available. Colors are bits 1,2,4. Fix c(0,1)=1
    using the free action of color permutations on the first edge; multiply
    the count by 3. No other symmetry reduction is made.
    """
    if N < 2:
        return [1] * (N+1)
    matrix = [[0]*N for _ in range(N)]
    counts = [1, 1]+[0]*(N-1)
    matrix[0][1] = 1

    def extend(k):
        counts[k] += 3
        if k == N:
            return

        def assign(i):
            if i < 0:
                extend(k+1)
                return
            allowed = 7
            for j in range(i+1, k):
                allowed &= matrix[i][j] | matrix[j][k]
                if allowed == 0:
                    return
            while allowed:
                bit = allowed & -allowed
                allowed -= bit
                matrix[i][k] = bit
                assign(i-1)

        assign(k-1)

    extend(2)
    return counts


def rank(seq):
    ans = [0]*len(seq)
    for i, v in enumerate(seq):
        ans[v] = i
    return ans


def labelled_pair_hash(n):
    orders = list(permutations(range(n)))
    ranks = [rank(p) for p in orders]
    counts = Counter()
    for a in ranks:
        for b in ranks:
            key = sum(1 << (i*n+j) for i in range(n) for j in range(n)
                      if a[i] < a[j] and b[i] < b[j])
            counts[key] += 1
    assert sum(counts.values()) == factorial(n)**2
    return sum(v*v for v in counts.values()), len(counts)


def graph(p):
    return [sum(1 << j for j in range(len(p))
                if (i-j)*(p[i]-p[j]) < 0) for i in range(len(p))]


def strong_modules(adj):
    n = len(adj)
    modules = [s for s in range(1, 1 << n)
               if all((adj[v] & s) in (0, s)
                      for v in range(n) if not (s >> v & 1))]
    return [s for s in modules if all(not(s & t) or (s & t) in (s, t)
                                    for t in modules)]


def children(s, strong):
    proper = [t for t in strong if t != s and t & s == t]
    return sorted((t for t in proper if not any(t != u and t & u == t
                                               for u in proper)),
                  key=lambda t: (t & -t).bit_length())


def quotient(adj, kids):
    reps = [(t & -t).bit_length()-1 for t in kids]
    return [sum(1 << j for j, v in enumerate(reps) if adj[u] >> v & 1)
            for u in reps]


def forced_realizers(p):
    """Every candidate first order, forced second order, full triple test."""
    n = len(p)
    for order in permutations(range(n)):
        a = rank(order)
        out = [0]*n
        Q = [0]*n
        for i, j in combinations(range(n), 2):
            if p[i] < p[j]:
                if a[i] > a[j]:
                    break
                out[i] |= 1 << j
            elif a[i] < a[j]:
                Q[i] |= 1 << j
                out[j] |= 1 << i
            else:
                Q[j] |= 1 << i
                out[i] |= 1 << j
        else:
            if all(not(out[j] & ~out[i]) for i in range(n)
                   for j in range(n) if out[i] >> j & 1):
                yield Q


def structure_audit(N):
    report = []
    for n in range(1, N+1):
        total = 0
        records = set()
        node_records = {}
        for p in permutations(range(n)):
            adj = graph(p)
            strong = strong_modules(adj)
            tree = {}
            expected = 1
            for s in strong:
                vs = [i for i in range(n) if s >> i & 1]
                vals = [p[i] for i in vs]
                assert max(vs)-min(vs)+1 == len(vs), (p,s)
                assert max(vals)-min(vals)+1 == len(vals), (p,s)
                if len(vs) == 1:
                    continue
                kids = children(s, strong)
                assert sum(kids) == s
                qa = quotient(adj, kids)
                k = len(kids)
                edges = sum(popcount(x) for x in qa)
                kind = 'E' if edges == 0 else 'C' if edges == k*(k-1) else 'P'
                if kind == 'P':
                    assert len(strong_modules(qa)) == k+1
                    # All graph modules, not merely strong modules, must be trivial.
                    assert all(any((qa[v] & t) not in (0,t) for v in range(k)
                                   if not(t >> v & 1))
                               for t in range(1,1 << k)
                               if popcount(t) not in (1,k))
                expected *= {'E':1, 'C':factorial(k), 'P':2}[kind]
                values = [min(p[i] for i in range(n) if t >> i & 1) for t in kids]
                skeleton = tuple(rank(sorted(range(k), key=lambda j: values[j])))
                tree[s] = (kids, skeleton)
            actual = 0
            for Q in forced_realizers(p):
                actual += 1

                def encode(s):
                    if popcount(s) == 1:
                        return ()
                    kids, skeleton = tree[s]
                    dirs = []
                    for i, j in combinations(range(len(kids)), 2):
                        left = [v for v in range(n) if kids[i] >> v & 1]
                        right = [v for v in range(n) if kids[j] >> v & 1]
                        if adj[left[0]] >> right[0] & 1:
                            signs = {bool(Q[u] >> v & 1) for u in left for v in right}
                            assert len(signs) == 1
                            dirs.append((i,j) if signs.pop() else (j,i))
                    local = (skeleton, tuple(dirs))
                    node_records.setdefault(len(kids),set()).add(local)
                    return local, tuple(encode(t) for t in kids)

                rec = encode((1 << n)-1)

                def decode(record):
                    if record == ():
                        return [0], [0]
                    (skeleton, dirs), subtrees = record
                    built = [decode(t) for t in subtrees]
                    sizes = [len(v) for v,q in built]
                    offsets = [sum(sizes[:i]) for i in range(len(sizes))]
                    value_offsets = [sum(sizes[j] for j in range(len(sizes))
                                         if skeleton[j] < skeleton[i])
                                     for i in range(len(sizes))]
                    values, oriented = [], []
                    for i, (v,q) in enumerate(built):
                        values.extend(x+value_offsets[i] for x in v)
                        oriented.extend(x << offsets[i] for x in q)
                    for i,j in dirs:
                        for u in range(offsets[i],offsets[i]+sizes[i]):
                            oriented[u] |= ((1 << sizes[j])-1) << offsets[j]
                    return values, oriented

                assert decode(rec) == (list(p),Q)
                assert rec not in records
                records.add(rec)
            assert actual == expected, (p, actual, expected)
            total += actual
        assert len(records) == total
        for k, local in node_records.items():
            assert len(local) <= 1+factorial(k)+2*(factorial(k)-2) <= 3*factorial(k)
        report.append(dict(n=n, total=total, unique_records=len(records),
                           observed_local_records={k:len(v) for k,v in node_records.items()}))
        print('STRUCTURE',json.dumps(report[-1]),flush=True)
    return report


def tree_audit(N):
    # S[s,m] sums products (j+1)! over all m-part compositions of s.
    # M[s,m] independently maximizes that product, storing an actual witness.
    S = [[0]*(N+1) for _ in range(N+1)]
    M = [[0]*(N+1) for _ in range(N+1)]
    witness = {}
    S[0][0] = M[0][0] = 1
    witness[0,0] = ()
    for s in range(1,N):
        for m in range(1,s+1):
            for j in range(1,s+1):
                if M[s-j][m-1]:
                    value = factorial(j+1)*M[s-j][m-1]
                    if value > M[s][m]:
                        M[s][m] = value
                        witness[s,m] = (j,)+witness[s-j,m-1]
                S[s][m] += factorial(j+1)*S[s-j][m-1]
            assert M[s][m] == 2**(m-1)*factorial(s-m+2)
            assert S[s][m] <= comb(s-1,m-1)*M[s][m]

    # Root recurrence, separately from Lagrange; ordinary, not exponential GF.
    W = [0]*(N+1)
    W[1] = 1
    for n in range(2,N+1):
        power = [1]+[0]*n
        for k in range(1,n+1):
            power = [sum(power[t-j]*W[j] for j in range(1,min(t,n-1)+1))
                     for t in range(n+1)]
            if k >= 2:
                W[n] += 3*factorial(k)*power[n]
    rows = []
    terms = []
    for n in range(2,N+1):
        lag = Fraction(0)
        middle = Fraction(0)
        for m in range(1,n):
            exact = Fraction(comb(n+m-1,m)*3**m*S[n-1][m],n*factorial(n))
            first = Fraction(comb(n+m-1,m)*3**m*comb(n-2,m-1)*M[n-1][m],
                             n*factorial(n))
            second = Fraction((12*n)**m,2*n*factorial(m)*factorial(m-1))
            assert exact <= first <= second
            assert comb(n+m-1,m)*factorial(m) <= (2*n)**m
            cancellation = Fraction(comb(n-2,m-1)*factorial(n-m+1),factorial(n))
            assert cancellation == Fraction((n-m+1)*(n-m),n*(n-1)*factorial(m-1))
            assert cancellation <= Fraction(1,factorial(m-1))
            lag += exact
            middle += second
            terms.append(dict(n=n,m=m,exact=str(exact),product_bound=str(first),
                              final_term_bound=str(second),worst_degrees=[j+1 for j in witness[n-1,m]]))
        assert lag == Fraction(W[n],factorial(n))
        rows.append(dict(n=n,W=W[n],normalized=str(lag),middle=str(middle)))
    # The last infinite-series bound is certified coefficient by coefficient:
    # 1/(r!)^2 <= 2^(2r)/(2r)!, a consequence of C(2r,r)<=4^r.
    for r in range(2*N+1):
        assert comb(2*r,r) <= 4**r
    print('TREE PASS: all',len(terms),'(n,m) terms; all degree-product maxima; root/Lagrange n<=',N,flush=True)
    return dict(rows=rows,terms=terms)


def partitions(n, lower=1):
    if n == 0:
        yield ()
    for j in range(lower,n+1):
        for rest in partitions(n-j,j):
            yield (j,)+rest


def bounded_component_counts(a, N):
    """Parallel unions of arbitrary connected 2D posets of size <=len(a)-1.

    Let c_s = sum_{connected labelled C, |C|=s} R(C)^2/s!.
    The labelled assembly identity is a_n = sum_k k! [x^n] C(x)^k.
    Recover c_s successively from the independently enumerated a_s, then
    compute the exact restricted-family contribution for arbitrary n.
    """
    K = len(a)-1
    c = [0]*(K+1)
    for n in range(1,K+1):
        power = [1]+[0]*n
        other = 0
        for k in range(1,n+1):
            power = [sum(power[t-j]*c[j] for j in range(1,min(t,K)+1))
                     for t in range(n+1)]
            if k >= 2:
                other += factorial(k)*power[n]
        c[n] = a[n]-other
        assert c[n] >= 0
    power = [1]+[0]*N
    result = [0]*(N+1)
    result[0] = 1
    for k in range(1,N+1):
        power = [sum(power[t-j]*c[j] for j in range(1,min(t,K)+1))
                 for t in range(N+1)]
        for n in range(k,N+1):
            result[n] += factorial(k)*power[n]
    assert result[:K+1] == a
    return c, result


def family_audit(N, a):
    """Exact contributions of every disjoint-union-of-chains size profile.

    Profile m_s components of size s: #labelled = n!/prod(m_s!), R=k!,
    where k=sum m_s. Chains have s! internal label orders, cancelling the
    usual block-size s! denominators. Singleton antichain is included.
    Layered posets (ordinal sums of antichains) are computed by a separate DP.
    """
    layered = [Fraction(0)]*(N+1)
    layered[0] = Fraction(1)
    for n in range(1,N+1):
        layered[n] = sum(Fraction(factorial(s),factorial(n)//factorial(n-s))*layered[n-s]
                         for s in range(1,n+1))
    rows = []
    connected, restricted = bounded_component_counts(a,N)
    print('CONNECTED component weights c_s:',connected,flush=True)
    for n in range(1,N+1):
        total = Fraction(0)
        best = Fraction(0)
        bestparts = None
        profiles = 0
        for parts in partitions(n):
            counts = Counter(parts)
            denom = factorial(n)
            for m in counts.values():
                denom *= factorial(m)
            contrib = Fraction(factorial(len(parts))**2,denom)
            total += contrib
            profiles += 1
            if contrib > best:
                best, bestparts = contrib, parts
        # Antichain plus exactly one chain of size m: all label orders counted.
        onechain = sum((Fraction(factorial(n-m+1)**2,
                                factorial(n)*factorial(n-m)) for m in range(2,n+1)),Fraction(1))
        assert onechain <= total
        assert onechain == 2-Fraction(1,factorial(n))
        rows.append(dict(n=n,profiles=profiles,disjoint_chains=str(total),
                         best_profile=bestparts,best_contribution=str(best),
                         antichain_plus_one_chain=str(onechain),layered=str(layered[n]),
                         bounded_components=str(Fraction(restricted[n],factorial(n))),
                         bounded_components_root=exp(log(float(Fraction(restricted[n],factorial(n))))/n),
                         disjoint_root=exp(log(float(total))/n),
                         layered_root=exp(log(float(layered[n]))/n)))
        if n <= 12 or n % 10 == 0:
            print('FAMILY',json.dumps(rows[-1]),flush=True)
    return dict(component_weights=connected,rows=rows)


def fingerprints(directory):
    return {str(p.relative_to(directory)):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(directory.rglob('*')) if p.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n',type=int,default=9)
    parser.add_argument('--tree-n',type=int,default=50)
    parser.add_argument('--structure-n',type=int,default=6)
    parser.add_argument('--family-n',type=int,default=40)
    args = parser.parse_args()
    if args.max_n < 1 or args.tree_n < 2 or args.family_n < args.max_n:
        parser.error('require max-n>=1, tree-n>=2, and family-n>=max-n')
    start = time.monotonic()
    print('Independent audit; standalone execution.',flush=True)
    a = triangular_counts(args.max_n)
    exact = []
    for n, value in enumerate(a):
        row = dict(n=n,a=value,b=str(Fraction(value,factorial(n))),
                   p=str(Fraction(value,factorial(n)**3)))
        if n <= 5:
            numerator, types = labelled_pair_hash(n)
            assert numerator == factorial(n)*value
            row.update(labelled_collision_numerator=numerator,labelled_posets=types)
        exact.append(row)
        print('EXACT',json.dumps(row),flush=True)
    structure = structure_audit(min(args.structure_n,args.max_n))
    for row in structure:
        assert row['total'] == a[row['n']]
    tree = tree_audit(args.tree_n)
    W = {row['n']:row['W'] for row in tree['rows']}
    for n in range(2,min(args.max_n,args.tree_n)+1):
        assert a[n] <= W[n]
    families = family_audit(args.family_n,a)
    out = dict(exact=exact,structure=structure,tree=tree,families=families,
               all_assertions_passed=True,
               elapsed_seconds=time.monotonic()-start)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS all exact checks; seconds',out['elapsed_seconds'],flush=True)


if __name__ == '__main__':
    main()
