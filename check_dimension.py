"""Exact verification of the seed, the ordered construction and the noise transform."""
from fractions import Fraction as F
from itertools import product
from math import prod
import sympy as sp
if not __debug__:
    raise ValueError('Run without optimization.')
a,b = F(9,25),F(9,125)
poly = [(0,0),(F(2,5),0),(F(3,5),F(3,25)),(F(3,5),F(9,50)),(F(9,20),F(9,50))]
images = [(a,b),poly[2],poly[3],poly[4],(F(18,55),F(36,275))]
for (x,y),z in zip(poly,images):
    assert ((a-y)/(1-x),b/(1-x)) == z
    assert F(0)<=y<=F(2,5)*x
    for (c,d),(g,h) in zip(poly,poly[1:]+poly[:1]):
        assert (g-c)*(z[1]-d)-(h-d)*(z[0]-c)>=0


def probability(word):
    t,x,y = 1,a,b
    for ch in word[::-1]:
        t,x,y = (x,y,0) if ch else (t-x,t*a-y,t*b)
    return t


for word in product((0,1),repeat=12):
    assert (probability(word)>0) == ('111' not in ''.join(map(str,word)))


def moments(N,noise):
    k,r = divmod(N,3)
    q = [F(25,25*k+7*r)]*k+[F(7,25*k+7*r)]*r
    # A run of ones occupies a nonincreasing string of labels.
    # Each constant part contributes its own run polynomial before noise.
    z = sp.Symbol('z')
    H = sp.prod(1+w*z+(w*z)**2*a+(w*z)**3*b for w in q[:k])
    H *= sp.prod(1+w*z for w in q[k:])
    p = sp.Poly(H,z)
    assert p.degree()==N and p.nth(2)-F(N-1,2*N)==F(2*k,N*(25*k+7*r))
    # Minimal representation from the shift on run columns.
    v = sp.Matrix([p.nth(i+1) for i in range(N)])
    e = sp.eye(N)[:1,:]
    B = sp.zeros(N)
    for i in range(N-1):
        B[i,i+1]=1
    T = (1-noise)*B + noise*v*e/2
    y=v
    seq=[]
    for j in range(2*N-1):
        seq.append(y[0])
        y=T*y
    assert sp.Matrix(N,N,lambda i,j:seq[i+j]).det(method='domain-ge') != 0
    assert bool(seq[N]>0)==bool(noise)
    return seq


for N in range(3,22):
    for h in (0,F(1,20)):
        moments(N,h)
print('PASS: five cone vertices, 4096 seed words and 38 full-rank Hankel matrices, N=3..21.')
