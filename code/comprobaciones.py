import random
import sys

import numpy as np
from sympy import GF, Poly, symbols

p = 11
X11 = sys.argv[1] if len(sys.argv) > 1 else 'X11.bin'
d = np.fromfile(X11, dtype=np.uint8).reshape(-1, 128).astype(np.int64)
print('rows (u0=1):', len(d))

inv = np.array([0] + [pow(a, p - 2, p) for a in range(1, p)])
tail = (d[:, 11:72] * inv[d[:, 11]][:, None]) % p
key = np.ascontiguousarray(tail.astype(np.uint8)).view(np.dtype((np.void, 61))).ravel()
_, cnt = np.unique(key, return_counts=True)
print('tail classes', len(cnt), 'F =', cnt.max(), ' F*|X11| =', cnt.max() * 10 * len(d))

r12 = ((d[:, 12:] - d[:, 1:-11] + d[:, :-12]) % p == 0).all(axis=1)
r12b = ((d[:, 12:] - d[:, 11:-1] + d[:, :-12]) % p == 0).all(axis=1)
print('NV solutions of u_{i+12}=u_{i+1}-u_i:', 10 * r12.sum(), ' reversed:', 10 * r12b.sum())
r11 = ((d[:, 11:] + d[:, 1:-10] - d[:, :-11]) % p == 0).all(axis=1)
r11b = ((d[:, 11:] - d[:, 10:-1] - d[:, :-11]) % p == 0).all(axis=1)
print('NV solutions of u_{i+11}=u_i-u_{i+1}:', 10 * r11.sum(), ' reversed:', 10 * r11b.sum(), ' both:', 10 * (r11 & r11b).sum())
s = d[r11]
per = np.full(len(s), 120)
for P in sorted([q for q in range(1, 120) if 120 % q == 0], reverse=True):
    per[(s[:, :128 - P] == s[:, P:]).all(axis=1)] = P
u, c = np.unique(per, return_counts=True)
print('periods of NV solutions of u_{i+11}=u_i-u_{i+1}:', dict(zip(u.tolist(), (10 * c).tolist())))

x = symbols('x')
D = GF(p)


def P_(e):
    return Poly(e, x, domain=D)


def order(f):
    g, k = P_(x).rem(f), 1
    while not (g - P_(1)).rem(f).is_zero:
        g, k = (g * P_(x)).rem(f), k + 1
    return k


f = P_(x**12 - x + 1)
print('t^12-t+1 =', f.factor_list()[1])
print('order of t mod t^12-t+1:', order(f), ' mod Phi6*(t^12-t+1):', order(f * P_(x**2 - x + 1)))
print('t^278 = t-1 mod Phi6*f:', P_(x**278 - x + 1).rem(f * P_(x**2 - x + 1)).is_zero)
print('t^122 = t-1 mod Phi6*(t^12-t^11+1):', P_(x**122 - x + 1).rem(P_(x**12 - x**11 + 1) * P_(x**2 - x + 1)).is_zero)
g = P_(x**11 + x - 1)
print('t^11+t-1 =', g.factor_list()[1], ' orders:', [order(h) for h, _ in g.factor_list()[1]])


def bm(seq):
    n = len(seq)
    C, B, L, m, b = [1] + [0] * n, [1] + [0] * n, 0, 1, 1
    for i in range(n):
        dd = (seq[i] + sum(C[j] * seq[i - j] for j in range(1, L + 1))) % p
        if dd == 0:
            m += 1
            continue
        coef = dd * pow(b, p - 2, p) % p
        T = C[:]
        for j in range(m, n + 1):
            C[j] = (C[j] - coef * B[j - m]) % p
        if 2 * L <= i:
            L, B, b, m = i + 1 - L, T, dd, 1
        else:
            m += 1
    return C[:L + 1]


random.seed(1)
bad = 0
for t in random.sample(range(len(d)), 300):
    seq = [int(v) for v in d[t]]
    C = bm(seq[11:])
    L = len(C) - 1
    while len(seq) < 3000:
        seq.append((-sum(C[j] * seq[-j] for j in range(1, L + 1))) % p)
    row = np.array(seq, dtype=np.int64)
    ok = True
    while len(row):
        if (row % p == 0).any():
            ok = False
            break
        row = (row[1:] - row[:-1]) % p
    bad += not ok
print('random NV check on 300 sequences x 3000 terms: failures', bad)
