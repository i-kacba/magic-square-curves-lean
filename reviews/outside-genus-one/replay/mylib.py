"""Replay of Theorem G1E: tensor loader for the independent replay of drew2apps' Theorem G1E.

Only the tensor file of the outside project is used, as data: data/new24_exact.json (Apache 2.0, see data/SOURCE.md).
Its sha256 is checked on every load.
Conventions (checked against the file's own header): chart x = (E - alpha)/beta, y = (E + alpha)/beta,
eta = sum_k A_k dx^k dy^(24-k) / D^12, A_k = W_k Q_k, W_k = X^(12 - floor(k/2)) Y^(12 - floor((24-k)/2)),
X = x^3 - x, Y = y^3 - y, D = X Y ((x+y)^3 - 4(x+y)).
"""
import hashlib
import json
import os

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
TENSOR_FILE = os.path.join(HERE, 'data', 'new24_exact.json')
TENSOR_SHA256 = '5f7b4a7c29d571491b01251af45932cadddef6e846efffbf7fbd4de9ff0639f5'

XY = flint.fmpz_mpoly_ctx.get(('x', 'y'), 'lex')


def load_Q(path=TENSOR_FILE, names=None):
    with open(path, 'rb') as fh:
        assert hashlib.sha256(fh.read()).hexdigest() == TENSOR_SHA256, 'tensor file does not match its sha256'
    with open(path) as fh:
        head = fh.readline()
        assert head.startswith('Written by an AI model'), head
        data = json.loads(fh.read())['tensors']
    if names is None:
        names = ['pp_%d' % i for i in range(1, 10)]
    out = []
    for n in names:
        qk = []
        for k in range(25):
            d = {}
            for key, c in data[n][str(k)].items():
                a, b = map(int, key.split(','))
                c = int(c)
                if c:
                    d[(a, b)] = c
            qk.append(d)
        out.append(qk)
    return names, out


def A_polys(Qs):
    """A_k = W_k Q_k as fmpz_mpoly in (x, y); list over tensors of list over k."""
    x, y = XY.gens()
    X = x ** 3 - x
    Y = y ** 3 - y
    res = []
    for qk in Qs:
        row = []
        for k in range(25):
            Q = XY.from_dict(qk[k]) if qk[k] else XY.from_dict({})
            row.append(X ** (12 - k // 2) * Y ** (12 - (24 - k) // 2) * Q)
        res.append(row)
    return res


def D_poly():
    x, y = XY.gens()
    s = x + y
    return (x ** 3 - x) * (y ** 3 - y) * (s ** 3 - 4 * s)
