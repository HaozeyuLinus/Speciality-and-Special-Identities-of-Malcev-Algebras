"""Direct check of the link between the two constructions, in Z[omega].

Here omega^2 + omega + 1 = 0. Compare the defining products of C_d with
the normalized chain coefficients. Run with Python 3.10+ (no packages).
"""
from functools import cache
from itertools import combinations
import verify_malcev_embedding as base


# a + b*omega is stored as (a,b).
def times(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d


def scale(x, n):
    return x[0]*n, x[1]*n


def difference(x, y):
    return x[0]-y[0], x[1]-y[1]


one = (1, 0)


def lam(i):
    return (0, 1) if i % 2 == 0 else (-1, -1)


class Exterior:
    """A single basis monomial has a type, an ordered wedge and a scalar."""
    def __init__(self, d):
        self.d = d
        self.c = [one]
        for t in range(d):
            a = times(lam(-t-1), self.c[-1])
            self.c.append(scale(a, (-1)**(d-t)))
        self.b = one
        for t in range(d):
            self.b = times(self.b, difference(one, lam(t)))
        self.k = times(times(self.b, difference(one, lam(d+1))), self.c[d])
        if (0, 0) in [self.b, self.k]:
            raise ValueError('Zero normalization')

    def factor(self, kind, n):
        return lam(n) if kind == 'P' else lam(self.d-1-n)

    def ordinary(self, l, r):
        # Input order is preserved in the exterior coefficient in both
        # products px and xp, and likewise in products pq and qp.
        a, s = l
        b, t = r
        if a in ('P','Q') and b == 'Y' and len(s) < self.d:
            return (a, s+t), one
        if b in ('P','Q') and a == 'Y' and len(t) < self.d:
            return (b, t+s), self.factor(b, len(t))
        if a == 'P' and b == 'Q' and len(s)+len(t) == self.d:
            return ('Z', s+t), self.c[len(s)]
        if a == 'Q' and b == 'P' and len(s)+len(t) == self.d:
            return ('Z', t+s), times(lam(len(t)+1), self.c[len(t)])
        return None, (0,0)

    def evaluation(self, i, j=None):
        @cache
        def ev(tree):
            if isinstance(tree, str):
                if tree == i:
                    return ('P', ''), one
                if tree == j:
                    return ('Q', ''), one
                return ('Y',tree), one
            x, u = ev(tree[0])
            y, v = ev(tree[1])
            if x is None or y is None:
                return None, (0,0)
            z, a = self.ordinary(x,y)
            z1, b = self.ordinary(y,x)
            if z != z1:
                raise ArithmeticError('Unequal output types')
            return z, times(times(u,v),difference(a,b))

        norm = self.b if j is None else scale(self.k, (-1)**self.d)
        def check(w, expected):
            z, x = ev(w)
            if z:
                if z[0] != ('P' if j is None else 'Z') or len(z[1]) != self.d:
                    raise ArithmeticError('Incorrect exterior degree')
                x = scale(x,base.sign(i+(j or '')+z[1]))
            if x != scale(norm,expected):
                raise ArithmeticError(i,j,w,x,norm,expected)
        return check


def run(n):
    labels = '0123456'[:n]
    trees = base.words((1 << n)-1)
    checks = 0
    total = dict.fromkeys(trees,0)
    for i in labels:
        check = Exterior(n-1).evaluation(i)
        for w in trees:
            u = sum(c*base.sign(s) for c,s in base.chains(w) if s[0] == i)
            check(w,u)
            if n == 7:
                total[w] += base.U[i]*u
            checks += 1
    for i,j in combinations(labels,2):
        if n == 6 and (i,j) != ('0','1'):
            continue
        check = Exterior(n-2).evaluation(i,j)
        for w in trees:
            if n == 6:
                t = base.two_module_01(w)
            else:
                t = 0
                for c,s in base.chains(w[0]):
                    for e,r in base.chains(w[1]):
                        if {s[0],r[0]} == {i,j}:
                            q = len(r)-1
                            sign = base.sign(s[0]+r[0]+s[1:]+r[1:])
                            t -= c*e*sign*(-1)**(q*(q-1)//2)
            check(w,t)
            if n == 7:
                total[w] -= (base.U[i]*base.V[j]+base.U[j]*base.V[i])*t
            checks += 1
    if n == 7:
        for w in trees:
            if total[w] != base.theta(w):
                raise ArithmeticError('Theta', w)
    print('Degree',n,'words',len(trees),'exact coordinate comparisons',checks)


if __name__ == '__main__':
    run(6)
    run(7)

