from functools import cache
from itertools import product
from collections import Counter
from math import comb, prod, factorial
from schur_characters import *
import json
@cache
def character(s,c):
 if not c:return int(not s)
 n=len(s)
 b=[x+n-i-1 for i,x in enumerate(s)]
 ans=0
 for i,x in enumerate(b):
  y=x-c[0]
  if y<0 or y in b:continue
  d=sorted(b[:i]+[y]+b[i+1:],reverse=True)
  a=tuple(d[j]-n+j+1 for j in range(n) if d[j]-n+j+1)
  ans+=(-1)**(d.index(y)-i)*character(a,c[1:])
 return ans
@cache
def subsets(s):
 a,b=zip(*Counter(s).items()) if s else ((),())
 return [(tuple(i for i,k in zip(a,o) for _ in range(k)), (-1)**(len(s)-sum(o))*prod(comb(d,k) for d,k in zip(b,o)))for o in product(*(range(d+1) for d in b))]
@cache
def cycle(n):
 return {s:factorial(n)//prod(k**a*factorial(a) for k,a in Counter(s).items()) for s in partitions(n)}
@cache
def colour(n,s):
 q=sum(s)
 r=t=0
 for u,p in subsets(s):
  a,b=end(n,u);r+=a*p;t+=b*p
 return r,(-1)**q*t
@cache
def end(n,c):
 sq=tuple(sorted([k if k%2 else k//2 for k in c for _ in range(1 if k%2 else 2)],reverse=True))
 return (sum(character(s,c)**2 for s in partitions(sum(c)) if len(s)<=n),sum(character(s,sq) for s in partitions(sum(c)) if len(s)<=n))
@cache
def nat(sh,u):
 return sum(a*character(sh,c)*natfix(c,u) for c,a in cycle(sum(sh)).items())//factorial(sum(sh))
@cache
def natfix(c,u):
 return prod(sum(k for k in u if d%k==0) for d in c)
@cache
def cols(n,s,y):
 a=b=0
 for u,t in cycle(y).items():
  f=sum(p*nat(s,v) for v,p in subsets(u))
  r,w=colour(n,u)
  a+=(-1)**(y-len(u))*t*f*r
  b+=(-1)**(y-len(u))*t*f*w
 assert (a-b)%(2*factorial(y))==(a+b)%(2*factorial(y))==0
 return tuple((a+c*b)//(2*factorial(y)) for c in [-1,1])
