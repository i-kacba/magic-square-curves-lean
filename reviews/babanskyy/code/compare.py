"""Compare the independent S_19 rebuild with the companion repository's published files,
and locate the Bremner control inside the atlas.  Usage:
python3 -I compare.py OUR_ABC OUR_ATLAS_JSON THEIR_DIR"""
import sys, json
from math import isqrt

our_abc = {tuple(map(int, l.split())) for l in open(sys.argv[1])}
their_abc = {tuple(t) for t in json.load(open(sys.argv[3] + '/abc_S19.json'))}
print("ABC sets equal:", our_abc == their_abc, len(our_abc), len(their_abc))

ours = json.load(open(sys.argv[2]))
their_tri = {(t['m'], t['k']) for t in json.load(open(sys.argv[3] + '/triangles_S19.json'))}
our_tri = {(t['m'], t['k']) for t in ours['triangles']}
print("triangle sets equal:", our_tri == their_tri, len(our_tri))


def d4(M):
    out = []
    X = [list(r) for r in M]
    for _ in range(4):
        X = [list(r) for r in zip(*X[::-1])]
        out.append(tuple(tuple(r) for r in X))
        out.append(tuple(tuple(r) for r in X[::-1]))
    return out


def lines(M):
    rows = [sum(r) for r in M]
    cols = [sum(M[i][j] for i in range(3)) for j in range(3)]
    return rows + cols + [M[0][0] + M[1][1] + M[2][2], M[0][2] + M[1][1] + M[2][0]]


our_arr = {min(d4(tuple(tuple(r) for r in a['roots']))) for a in ours['arrays']}
their_arr = set()
bad = 0
for a in json.load(open(sys.argv[3] + '/atlas_9_7_S19.json')):
    r = a['roots']
    M = (tuple(r[0:3]), tuple(r[3:6]), tuple(r[6:9]))
    sq = [[x * x for x in row] for row in M]
    ls = lines(sq)
    vals = sorted(ls)
    # exactly seven equal line sums, nine distinct positive entries
    common = max(set(ls), key=ls.count)
    if ls.count(common) != 7 or len({x for row in sq for x in row}) != 9 or min(min(r) for r in M) <= 0:
        bad += 1
    their_arr.add(min(d4(M)))
print("their 384 arrays all genuine (9,7):", bad == 0, " atlas sets equal (D4-canonical roots):", our_arr == their_arr,
      len(our_arr), len(their_arr))

# Bremner control: difference 138600 carries two progressions (205,425,565), (23,373,527)
cls = {}
for t in ours['triangles']:
    cls.setdefault(t['n'], []).append(t)
n = 138600 // 4
for p in (2, 3, 5, 7, 11, 13, 17, 19):
    while n % (p * p) == 0:
        n //= p * p
print("Bremner D=138600: class n =", n, "; triangles in class:", [(t['m'], t['k'], t['sigma']) for t in cls.get(n, [])])
n2 = 41496 // 4
print("Bremner |S|=41496: class n =", n2, "; triangles in class:", [(t['m'], t['k'], t['sigma']) for t in cls.get(n2, [])])
