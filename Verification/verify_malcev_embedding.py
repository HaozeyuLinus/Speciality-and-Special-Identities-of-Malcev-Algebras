#!/usr/bin/env python3
"""Verify the Malcev embedding counterexample and its sharp length bound.

Python 3.10+, standard library only. Run with no arguments.
All computations for the counterexample, including its dimension, use
exact arithmetic. Modular pivoting selects square minors and their
absolute determinants are then certified over the integers.
"""
from collections import Counter
from functools import cache
from itertools import permutations, product
from math import gcd

# Each leaf is a digit. A node (x,y) represents the product xy.
# A label set is a bit mask. The smaller child mask comes first.
@cache
def words(m):
    if m.bit_count() == 1:
        return (str(m.bit_length()-1),)
    return tuple((x, y) for i in range(1, m) if i & m == i and i < m-i
                 for x, y in product(words(i), words(m-i)))


@cache
def mask(t):
    if isinstance(t, str):
        return 1 << int(t)
    return mask(t[0]) | mask(t[1])


@cache
def normal(t):
    if isinstance(t, str):
        return t, 1
    (u, i), (v, j) = map(normal, t)
    if mask(u) < mask(v):
        return (u, v), i*j
    return (v, u), -i*j


def sign(s):
    return (-1)**sum(x > y for i, x in enumerate(s) for y in s[i+1:])


def J(x, y, z):
    return (((x, y), z), ((y, z), x), ((z, x), y))


# Each relation is a list of raw words with positive coefficients.
# The negative term of Sagle is encoded by reversing its top product.
def sagle(m):
    if m.bit_count() < 4:
        return
    for i in range(1, m):
        if i & m != i:
            continue
        for j in range(i+1, m-i):
            if j & (m-i) != j:
                continue
            for k in range(i+1, m-i-j):
                if k & (m-i-j) != k:
                    continue
                l = m-i-j-k
                if l <= i:
                    continue
                for a, b, c, d in product(*map(words, (i, j, k, l))):
                    yield (((b,d),(a,c)), (((a,b),c),d), (((b,c),d),a),
                           (((c,d),a),b), (((d,a),b),c))


def contexts(row, m):
    # Attach disjoint subtrees along the unique path to the root.
    if not m:
        yield row
        return
    i = m
    while i:
        for t in words(i):
            yield from contexts(tuple((x, t) for x in row), m-i)
        i = (i-1) & m


def all_sagle(full):
    for m in range(1, full+1):
        for row in sagle(m):
            yield from contexts(row, full-m)


TERMS = [(1, '456', '03', '12'), (1, '245', '03', '16'),
         (1, '146', '03', '25'), (-1, '346', '05', '12'),
         (-1, '234', '05', '16'), (1, '045', '12', '36'),
         (1, '014', '25', '36')]


def check_polarizations():
    # Expand the six signed four-term relations after imposing K.
    actual, expected = Counter(), Counter()
    for c, indices, q in [(-1, '1265', '03'), (1, '1263', '05'),
                          (1, '0356', '12'), (-1, '0352', '16'),
                          (1, '0136', '25'), (-1, '0152', '36')]:
        a, b, d, e = indices
        for v, m in [(a+b,1), (d+e,1), (a+d,-1), (b+e,-1)]:
            p = ''.join(sorted(v))
            t = ''.join(sorted(set('0123456') - set(p+q)))
            if (p in ('01','23') or q in ('01','23')
                    or t in ('124','034')):
                continue
            actual[t,p,q] += c*m*sign(t+p+q)
    for c, t, p, q in TERMS:
        expected[t,p,q] += c
        expected[t,q,p] -= c
    if actual != expected:
        raise ValueError('Polarization signs do not match')
    print('Six polarizations give the seven displayed differences.')


def D_terms(t, p, q):
    # The row is D(J(t), p, q), with p and q denoting pairs.
    y, z = tuple(p), tuple(q)
    for x in J(*t):
        yield from J(x, y, z)
        yield from [(x, (y, z))]*3


TABLE = {}
for triple in ('123', '145', '176', '246', '257', '347', '365'):
    i, j, k = map(int, triple)
    for _ in range(3):
        TABLE[i, j], TABLE[j, i] = k, -k
        i, j, k = j, k, i


def sgn(x):
    return (x > 0) - (x < 0)


@cache
def octonion(t, r):
    if isinstance(t, str):
        return r[int(t)]
    i, j = octonion(t[0], r), octonion(t[1], r)
    return sgn(i*j) * TABLE.get((abs(i), abs(j)), 0)


# Permutations of the positions of the seven entries.
GROUP = ['0123456', '1032456', '3210456', '2301456']
GROUP += [p[:5]+'65' for p in GROUP]
SEEDS = [(-1,'1214635'), (2,'1124347'), (-2,'1124257'),
         (2,'1112224'), (-2,'1124737')]
TESTS = [(c*s, tuple(int(t[int(i)]) for i in p))
         for c, t in SEEDS for p, s in zip(GROUP, [1,-1,1,-1,-1,1,-1,1])]


def omega(t):
    return sum(c*sgn(octonion(t, r)) for c, r in TESTS)


@cache
def chains(t):
    if isinstance(t, str):
        return [(1, t)]
    a, b = t
    result = []
    if isinstance(b, str):
        result += [(c, s+b) for c, s in chains(a)]
    if isinstance(a, str):
        result += [(-c, s+a) for c, s in chains(b)]
    return result


U = dict(zip('0123456', [-1,1,1,-1,0,0,0]))
V = dict(zip('0123456', [0,0,0,0,2,-1,-1]))


def theta(t):
    v = sum(c*sign(s)*U[s[0]] for c, s in chains(t))
    for (c, s), (d, r) in product(chains(t[0]), chains(t[1])):
        a, b = s[0], r[0]
        eps = (-1)**((len(r)-1)*(len(r)-2)//2)
        v += c*d*(U[a]*V[b]+U[b]*V[a])*sign(a+b+s[1:]+r[1:])*eps
    return v


def integer_rank(rows):
    # Primitive integer row operations. The rank is over the rationals.
    piv = {}
    for row in rows:
        while any(row):
            j = next(i for i, x in enumerate(row) if x)
            if j not in piv:
                piv[j] = row
                break
            v = piv[j]
            row = [x*v[j] - y*row[j] for x, y in zip(row, v)]
            d = gcd(*row)
            if d > 1:
                row = [x//d for x in row]
    return len(piv)


def prime_over_three(x):
    if x <= 0:
        raise ValueError('Expected positive gcd of minors')
    for p in (2, 3):
        while not x % p:
            x //= p
    if x == 1:
        return None
    i = 5
    while i*i <= x:
        if not x % i:
            return i
        i += 2
    return x


def uniform_rank(rows):
    # First bound all ranks from above by an exact rational calculation.
    r = integer_rank(rows)
    # Choose columns and rows by reduction, then compute the same minor
    # over Z. Any prime still dividing the gcd selects the next minor.
    d, p, count = 0, 5, 0
    while p is not None:
        elim, selected = Elimination(p), []
        for w in rows:
            a = {i: x for i, x in enumerate(w) if x}
            before = len(elim)
            elim.put(a.copy())
            if len(elim) > before:
                selected.append(a)
        if len(elim) != r:
            raise ValueError('Rank loss modulo', p, r, len(elim))
        h = abs_minor(selected, elim.piv)
        if h % p == 0:
            raise ValueError('Incorrect minor', h, p)
        d = gcd(d, h)
        p = prime_over_three(d)
        count += 1
    return r, count, d




def certificate():
    if len(words(127)) != 10395:
        raise ValueError('Wrong number of binary words')
    a = {w: omega(w) for w in words(127)}
    b = {w: theta(w) for w in words(127)}
    f = {w: a[w] - 9*b[w] for w in words(127)}
    octonion.cache_clear()

    def value(row, functional=f):
        return sum(c*functional[w] for t in row for w, c in [normal(t)])

    def check(rows, count, name):
        n = 0
        counts = Counter()
        for row in rows:
            counts[abs(value(row, a)), abs(value(row, b))] += 1
            if value(row):
                raise ValueError(name, row)
            n += 1
        if n != count:
            raise ValueError(name, n)
        wanted = {(0, 0): 45, (72, 8): 60} if n == 105 else {(0, 0): n}
        if counts != wanted:
            raise ValueError(name, counts)
        print(name, n, 'zero evaluations of lambda', dict(counts))

    check(all_sagle(127), 18900, 'Sagle')
    for s in ('01', '23', '124', '034'):
        row = (tuple(s),) if len(s) == 2 else J(*s)
        check(contexts(row, 127-mask(row[0])), 945 if len(s)==2 else 105, s)

    values = [c*value(D_terms(t, p, q)) for c, t, p, q in TERMS]
    if any(value(D_terms(t,p,q), b) for _,t,p,q in TERMS):
        raise ValueError('Theta must vanish on all seven terms')
    if values != [0, 0, 0, 0, -72, 0, -72]:
        raise ValueError(values)
    print('Signed summands', values, 'value on P', sum(values))

    ranks = [0]*7
    prod = 1
    counts = Counter()
    for m in range(1,128):
        rows = [[value(r) for r in contexts((t,), 127-m)] for t in words(m)]
        rank, count, g = uniform_rank(rows)
        prod *= g
        counts[count] += 1
        ranks[m.bit_count()-1] += rank
    print('Context matrices by number of integral minors:', sorted(counts.items()))
    if prod != 2**643*3**320 or counts != {1:90, 2:37}:
        raise ValueError(counts,prod)
    print("Product of the gcds of selected determinants: 2^643 * 3^320")
    if ranks != [7,19,87,208,57,7,1]:
        raise ValueError(ranks)
    print('Graded dimensions', ranks, 'total', sum(ranks))


# Modular elimination selects rows and columns. The rank bounds used
# for the theorem come from exact determinants computed below.
class Elimination:
    def __init__(self, prime=5):
        self.piv = {}
        self.p = prime

    def put(self, row):
        p = self.p
        while row:
            i = max(row)
            a = row.pop(i) % p
            if not a:
                continue
            if i not in self.piv:
                c = pow(a, -1, p)
                self.piv[i] = [(j, v*c % p) for j, v in row.items() if v % p]
                return
            for j, v in self.piv[i]:
                row[j] = row.get(j, 0) - a*v

    def __len__(self):
        return len(self.piv)


@cache
def tensor(t):
    if isinstance(t, str):
        return {t: 1}
    a, b = map(tensor, t)
    # With disjoint supports the concatenations here are all different.
    return {w: c for s, i in a.items() for r, j in b.items()
            for w, c in ((s+r, i*j), (r+s, -i*j))}


def samples(n, h=1):
    if not n:
        yield ()
        return
    for a in range(1, min(7,h)+1):
        for r in samples(n-1, 2*h if a==h else h):
            yield (a,)+r


# Absolute determinants of square integer submatrices.
# At each stage expand along one pivot column after integral elimination.
# If row w becomes (a*w-b*r)/h for pivot row r, multiply the correction
# factor by h/abs(a). The resulting absolute determinant is exact.
def abs_minor(rows, columns):
    from fractions import Fraction
    if len(rows) != len(columns):
        raise ValueError('Expected a square submatrix')
    matrix = [{j: c for j, c in row.items() if c and j in columns}
              for row in rows]
    active = set(range(len(matrix)))
    correction = Fraction(1)
    while active:
        i = min(active, key=lambda k: (len(matrix[k]), k))
        active.remove(i)
        r = matrix[i]
        if not r:
            return 0
        j = min(r, key=lambda k: (sum(k in matrix[t] for t in active),
                                  abs(r[k]), k))
        x = r[j]
        correction *= abs(x)
        for t in active:
            w = matrix[t]
            if j not in w:
                continue
            g = gcd(x, w[j])
            a, b = x//g, w[j]//g
            for c in w:
                w[c] *= a
            for c, y in r.items():
                w[c] = w.get(c, 0) - b*y
                if not w[c]:
                    del w[c]
            if not w:
                return 0
            h = gcd(*w.values())
            correction *= Fraction(h, abs(a))
            if h > 1:
                for c in w:
                    w[c] //= h
    if correction.denominator != 1:
        raise ArithmeticError('The determinant must be integral')
    return correction.numerator


def two_module_01(t):
    # On a product of chains put p in slot 0, q in slot 1 and four
    # vector inputs in the remaining slots. The q-chain has b appends.
    total = 0
    for (c, s), (d, r) in product(chains(t[0]), chains(t[1])):
        if (s[0], r[0]) == ('1', '0'):
            # Exchange the chains at the root and use anticommutativity.
            c, d, s, r = -d, c, r, s
        if (s[0], r[0]) == ('0', '1'):
            b = len(r)-1
            total += c*d*sign(s[1:]+r[1:])*(-1)**(b*(b-1)//2)
    return total


def low_degree(n):
    full = (1 << n)-1
    allw = words(full)
    idx = {t: i for i, t in enumerate(allw)}
    S = Elimination(5)
    sagle_rows = []
    for row in all_sagle(full):
        z = Counter()
        for t in row:
            w, c = normal(t)
            z[idx[w]] += c
        before = len(S)
        S.put(z.copy())
        if len(S) > before:
            sagle_rows.append(z)
    ds = abs_minor(sagle_rows, S.piv)
    w = [t for j, t in enumerate(allw) if j not in S.piv]
    A = Elimination(5)
    test_rows = []

    def add(test):
        if len(A) == len(w):
            return
        vals = {i: test(t) for i, t in enumerate(w)}
        before = len(A)
        A.put({i: c for i, c in vals.items() if c})
        if len(A) > before:
            test_rows.append(vals)

    for p in permutations('12345'[:n-1]):
        s = '0'+''.join(p)
        add(lambda t: tensor(t).get(s, 0))
    associative = len(A)
    for r in samples(n):
        add(lambda t: sgn(octonion(t, r)))
        octonion.cache_clear()
        if len(A) == len(w):
            break
    with_octonions = len(A)
    if n == 6:
        for i in '012345':
            add(lambda t: sum(c*sign(s) for c, s in chains(t) if s[0]==i))
    with_one = len(A)
    if n == 6:
        add(two_module_01)
    da = abs_minor(test_rows, A.piv)
    print(n, len(allw), len(S), ds, associative, with_octonions,
          with_one, len(A), da)
    if len(A) != len(w) or len(w) != [1,1,3,10,44,210][n-1]:
        raise ValueError('Ranks do not match in degree', n)
    if ds != [1,1,1,1,2,2**23*3**3][n-1]:
        raise ValueError('Sagle determinant failed in degree', n)
    if da != [1,1,3,3**4,2*3**24,2**17*3**101][n-1]:
        raise ValueError('Evaluation determinant failed in degree', n)


if __name__ == '__main__':
    check_polarizations()
    certificate()
    print('n words Sagle |det S| assoc with_O with_U joint |det A|')
    for n in range(1, 7):
        low_degree(n)
