#!/usr/bin/env python3
"""Independent exact integer audit of the factorial-tree majorant."""
from math import factorial, comb, exp, sqrt
from fractions import Fraction
from itertools import product
import json

def compositions(n,k):
    if k==0:
        if n==0: yield ()
        return
    if k==1:
        if n>=1: yield (n,)
        return
    for j in range(1,n-k+2):
        for tail in compositions(n-j,k-1):yield (j,)+tail

def tree_coeffs(N):
    w=[0]*(N+1);w[1]=1
    for n in range(2,N+1):
        power=[0]*(n+1);power[0]=1
        for k in range(1,n+1):
            power=[sum(power[t-j]*w[j] for j in range(1,min(t,n-1)+1)) for t in range(n+1)]
            if k>=2:w[n]+=3*factorial(k)*power[n]
    return w

def main():
    N=100;w=tree_coeffs(N)
    for n in range(2,13):
        lag=Fraction(0)
        for m in range(1,n):
            total=0
            for js in compositions(n-1,m):
                prod=1
                for j in js:prod*=factorial(j+1)
                assert prod<=2**(m-1)*factorial(n-m+1)
                total+=prod
            lag+=Fraction(comb(n+m-1,m)*3**m*total,n)
        assert lag==w[n],(n,lag,w[n])
    rows=[]
    for n in range(2,N+1):
        middle=sum((Fraction((12*n)**m,2*n*factorial(m)*factorial(m-1)) for m in range(1,n)),Fraction(0))
        assert Fraction(w[n],factorial(n))<=middle
        assert float(middle)<=6*exp(2*sqrt(12*n))
        rows.append(dict(n=n,W=w[n],middle=str(middle)))
    exact=json.load(open('exact_results.json'))
    for row in exact:
        if row['n']>=1: assert row['a']<=w[row['n']]
    json.dump(dict(max_n=N,all_passed=True,tree_coefficients=rows),open('tree_audit.json','w'),indent=2)
    print('PASS: root recurrence vs Lagrange for n<=12; every composition product for n<=12; tree bound for n<=100; exact a_n majorized.')

if __name__=='__main__':main()
