#!/usr/bin/env python3
"""Rigorous enclosures for the density of V. Deterministic; no floating point.
See the proof in the paper for convergence and conditional CRT probabilities.
"""
import argparse, hashlib, json, sys
from math import isqrt
from functools import lru_cache
from pathlib import Path

D = 10**30
K = 10000

def ceil(n, d): return (n+d-1)//d

def sieve(n):
    a = bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i::i] = bytes((n-i*i)//i+1)
    return [i for i in range(3,n+1,2) if a[i]]

primes=sieve(K)
# Sum over all odd primes: the omitted tail is bounded by integral_K^infty x^(-2) dx.
S=sum(ceil(D,p*p) for p in primes)+ceil(D,K)

@lru_cache(maxsize=50000)
def eligible(B):
    d=[i for i in range(1,isqrt(B)+1) if B%i==0]
    d += [B//i for i in d if i*i!=B]
    if 2*len(d)+1>K: raise ValueError('increase K')
    E=[]
    for p in primes:
        if p>2*len(d)+1: break
        if len({min(x%p,(-x)%p) for x in d if x%p})==(p-1)//2: E.append(p)
    return E

def enclosure(initial, cap):
    nodes=fringe=edges=0
    min_level=10**9
    max_level=0
    def visit(P,F,low,high,rem,level):
        nonlocal nodes,fringe,edges,min_level,max_level
        nodes+=1
        max_level=max(max_level,level)
        L=H=0
        F=F.copy()
        for p in eligible(initial*P):
            if p in F: continue
            edges+=1
            F.add(p); rem-=D//(p*p)
            if not 0<=rem<=D: raise ValueError('upper residual mass')
            # Status v_p >= 2 succeeds immediately. CRT: p has not been queried before.
            L+=low//(p*p); H+=ceil(high,p*p)
            a,b=low*(p-1)//(p*p),ceil(high*(p-1),p*p)
            if P*p<=cap:
                subL,subH=visit(P*p,F,a,b,rem,level+1)
                L+=subL; H+=subH
            else:
                # Any later success must use the square of an untested prime.
                fringe+=1; min_level=min(min_level,level+1)
                H+=ceil(b*rem,D)
            low,high=low*(p-1)//p,ceil(high*(p-1),p)
        return L,H
    lo,hi=visit(1,set(),D,D,S,0)
    return dict(B0=initial,nodes=nodes,edges=edges,fringe=fringe,min_cut_depth=min_level,
                max_node_depth=max_level,lo=lo,hi=hi)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--cap',type=int,default=100000)
    cap=ap.parse_args().cap
    if cap<1: raise ValueError('positive cap required')
    rows=[enclosure(B,cap) for B in (9,36,144,288)]
    def agg(k): return D+sum(w*r[k] for w,r in zip([56,4,2,1],rows))
    L,H=agg('lo')//128,ceil(agg('hi'),128)
    if not 0<L<H<D: raise ValueError('probabilities')
    def dec(n):return f'{n//D}.{n%D:030d}'
    print(json.dumps(dict(status='PASS',script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            python=sys.version.split()[0],cap=cap,sieve_limit=K,scale=D,rows=rows,
            lower=dec(L),upper=dec(H),width=dec(H-L)),indent=2))
if __name__=='__main__':main()
