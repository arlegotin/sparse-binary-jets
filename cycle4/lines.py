"""Affine parity lines on all integral parameters and their homogeneous transfers."""
from dataclasses import dataclass
from itertools import combinations
from math import gcd
from .core import base, exact, integer, moments, normalize, require, sign


def collisions(c, d):
    bad = set()
    for i,j in combinations(range(8),2):
        a,b = c[i]-c[j], d[j]-d[i]
        require(a or b, "identical lines")
        if b and a%b==0:
            bad.add(a//b)
    return sorted(bad)


@dataclass(frozen=True)
class Line:
    c: tuple
    d: tuple
    a: int
    T: int
    j: int = 1
    tau: int = 1

    def __post_init__(self):
        require(integer(self.a)%2 and integer(self.T)>0 and self.T%2==0 and
                integer(self.j) in (1,2), "line parameters")
        sign(self.tau)
        require(len(self.c)==len(self.d)==8 and all(integer(x)%2==0 for x in self.d),
                "line shape or slope parity")
        moments(self.c)
        collisions(self.c, self.d)
        for k in (-2,0,1,3):
            m = self.tau*(self.a+self.T*k)**self.j
            require(moments(self.raw(k))==(0,0,6*m), "affine identities")

    def raw(self, k):
        integer(k)
        return tuple(c+k*d for c,d in zip(self.c,self.d))

    def homogenize(self, x, y):
        require(integer(x)%2 and integer(y)%2, "odd coordinates")
        k = exact(x-self.a*y, self.T)
        raw = tuple(y*c+k*d for c,d in zip(self.c,self.d))
        m = self.tau*x**self.j*y**(3-self.j)
        require(moments(raw)==(0,0,6*m), "transfer identity")
        return raw,m

    def transfer(self, p, x=1, target_sign=1):
        raw,m = self.homogenize(sign(x),base(p))
        return normalize(raw,m,sign(target_sign)*abs(m))

    def reciprocal(self, x=1):
        """Line in k for p=r+Tk. Retain the raw sign before translation."""
        require(gcd(self.a,self.T)==1, "nonunit intercept")
        r = sign(x)*pow(self.a,-1,self.T)%self.T
        c,_ = self.homogenize(x,r)
        d = tuple(self.T*a-self.a*b for a,b in zip(self.c,self.d))
        return Line(c,d,r,self.T,3-self.j,self.tau*x**self.j)

    def slope_match(self):
        return sorted(self.d[:4])==sorted(self.d[4:])
