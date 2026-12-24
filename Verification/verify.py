"""Reproduce the finite checks and verify the character counts with exact integers.

Run python3 verify.py. Optional flags: --candidate, --second-prime,
--combinatorics-only. Needs a C++17 compiler (g++ by default).
"""
import argparse
import itertools as it
from collections import Counter
from math import prod
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent


def partitions(n, cap=None):
    if n == 0:
        yield ()
        return
    for i in range(min(n, cap or n), 0, -1):
        for tail in partitions(n-i, i):
            yield (i,)+tail


def contains(a, b, horizontal):
    """Does a/b form a strip? Total size is fixed by the caller."""
    if len(b) > len(a):
        return False
    b = b+(0,)*(len(a)-len(b))
    for i, x in enumerate(a):
        if x < b[i]:
            return False
        if horizontal:
            if i+1 < len(a) and a[i+1] > b[i]:
                return False
        elif x-b[i] > 1:
            return False
    return True


def support(profile):
    shapes = {()}
    n = 0
    for block in profile:
        n += abs(block)
        shapes = {a for a in partitions(n)
                  if any(contains(a, b, block > 0) for b in shapes)}
    return shapes


def statistics(block):
    """Fixed points, two-cycles and twisted character of a block."""
    k = abs(block)
    for v in it.permutations(range(k)):
        fixed = sum(i == j for i, j in enumerate(v))
        pairs = sum(i < j and v[j] == i for i, j in enumerate(v))
        inv = sum(x > y for i, x in enumerate(v) for y in v[i+1:])
        yield fixed, pairs, (-1)**inv if block > 0 else 1


def twisted_dimension(profile):
    n = sum(map(abs, profile))
    eps = (-1)**((n-2)*(n-3)//2)
    subsets = [Counter(statistics(i)) for i in profile]
    total = 0
    for cases in it.product(*(c.items() for c in subsets)):
        fixed = sum(key[0] for key, mult in cases)
        pairs = sum(key[1] for key, mult in cases)
        sign_mult = prod(key[2]*mult for key, mult in cases)
        total += sign_mult*(fixed+fixed*(fixed-1)//2+eps*pairs)
    order = prod(sum(c.values()) for c in subsets)
    if total % order:
        raise RuntimeError("nonintegral character average")
    return total//order


def check_counts():
    covered = {n: set() for n in (8, 9, 10)}
    for row in (ROOT/'expected_profiles.txt').read_text().splitlines():
        cols, results = row.split(' upper=')
        profile = tuple(map(int, cols.split()))
        m, s, t, gap = (int(j.split('=')[-1]) for j in results.split())
        dim = twisted_dimension(profile)
        if not (0 <= s <= t <= m and dim == gap == m-t):
            raise RuntimeError(row)
        covered[sum(map(abs, profile))].update(support(profile))
    for n, result in covered.items():
        if result != set(partitions(n)):
            raise RuntimeError("missing partitions")
        print(f'Degree {n}: all {len(result)} partitions covered', flush=True)
    print('All signed character averages equal the tabulated gaps.', flush=True)


def verify(name, second=False):
    src = (ROOT/f'verify_{name}.cpp').read_text()
    if second:
        src = src.replace('P = 251', 'P = 113').replace('p=127;', 'p=113;')
        if '113' not in src:
            raise RuntimeError("prime replacement did not apply")
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'test.cpp'
        exe = Path(td)/'test'
        path.write_text(src)
        print('Compiling and running', name, 'modulo 113' if second else '', flush=True)
        subprocess.run([os.getenv('CXX','g++'), '-O3', '-std=c++17', str(path),
                        '-o', str(exe)], check=True)
        out = subprocess.check_output([str(exe)], text=True)
        print(out, end='', flush=True)
        if out.split() != (ROOT/f'expected_{name}.txt').read_text().split():
            raise RuntimeError('Results differ from the recorded run.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate', action='store_true')
    parser.add_argument('--second-prime', action='store_true')
    parser.add_argument('--combinatorics-only', action='store_true')
    opts = parser.parse_args()
    check_counts()
    if not opts.combinatorics_only:
        for case in ('small','profiles'):
            verify(case)
            if opts.second_prime:
                verify(case, True)
        if opts.candidate:
            verify('candidate')
    print('All requested checks passed.')

