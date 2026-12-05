"""Independent finite-field certificate for the nine-line surface.

Run with Sage's Python (NumPy and Sage), then run the emitted Singular file.
Only the mathematical line/node conditions and the nine cell labels are inputs.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path
import random
import sys

import numpy as np
from sage.all import GF, Matrix

P = 65521
K = GF(P)
CELLS = list(product((-1, 0, 1), repeat=2))
TRIPLES = [
    tuple(i for i, (a, b) in enumerate(CELLS) if a == c) for c in (-1, 0, 1)
] + [
    tuple(i for i, (a, b) in enumerate(CELLS) if b == c) for c in (-1, 0, 1)
] + [(0, 4, 8), (2, 4, 6)]
ACTIONS = list(product((False, True), (-1, 1), (-1, 1)))


def apply(action, u, v):
    swap, a, b = action
    return (a*v, b*u) if swap else (a*u, b*v)


def image(mask, action):
    return sum(1 << CELLS.index(apply(action, *cell))
               for i, cell in enumerate(CELLS) if mask >> i & 1)


def exponents(n):
    return [(i, j, n-i-j) for i in range(n+1) for j in range(n-i+1)]


def reduced(rows):
    nr, nc = rows.shape
    mat = Matrix(K, nr, nc, rows.ravel().tolist())
    mat.echelonize()
    dims = mat.pivots()
    return np.array([int(x) for x in mat.matrix_from_rows(list(range(len(dims)))).list()], dtype=np.int64).reshape(len(dims), nc), dims


def kernel(rows):
    rref, pivots = reduced(rows)
    free = sorted(set(range(rows.shape[1])) - set(pivots))
    basis = np.zeros((rows.shape[1], len(free)), dtype=np.int64)
    basis[free, np.arange(len(free))] = 1
    basis[list(pivots), :] = -rref[:, free] % P
    return basis


def multiply_by_powers(table, linear, exponent, k, fmax):
    """Multiply batches by (constant + f*tangent)^exponent."""
    constant, tangent = int(linear[0]), int(linear[1])
    out = np.zeros_like(table)
    for t in range(fmax+1):
        for e in range(k+1):
            js = np.nonzero(exponent == e)[0]
            if e >= t and len(js):
                scalar = comb(e,t) * pow(constant % P,e-t,P) * pow(tangent % P,t,P) % P
                out[t:, :, js] = (out[t:, :, js] + scalar*table[:fmax+1-t, :, js]) % P
    return out


class Numerators:
    def __init__(self, a, m):
        self.a, self.m = a, m
        monomials = [(x, w) for x in exponents(a) for w in exponents(m)
                     if not (x[0] and w[0])]
        self.x, self.w = np.array(monomials).transpose(1,2,0)
        self.n = len(monomials)

    def jet(self, x, y, u, v, z, fmax):
        """Coefficients of f, ds in P(x+f*y, u*df+(v+f*z)*ds)."""
        m = self.m
        t = np.zeros((fmax+1, m+1, self.n), dtype=np.int64)
        t[0,0,:] = 1
        for i in range(3):
            t = multiply_by_powers(t, (x[i], y[i]), self.x[i], self.a, fmax)
        for i in range(3):
            nxt = np.zeros_like(t)
            for k in range(m+1):
                for e in range(k,m+1):
                    js = np.nonzero(self.w[i] == e)[0]
                    if not len(js):
                        continue
                    for j in range(min(fmax,k)+1):
                        coef = comb(e,k)*comb(k,j)*pow(int(u[i])%P,e-k,P)
                        coef = coef*pow(int(v[i])%P,k-j,P)*pow(int(z[i])%P,j,P)%P
                        nxt[j:,k:,js] = (nxt[j:,k:,js]+coef*t[:fmax+1-j,:m+1-k,js])%P
            t = nxt
        return t

    @lru_cache(None)
    def line(self, i, eps, e):
        a,b = CELLS[i]
        rows = [(j, self.m-k) for k in range(self.m+1)
                for j in range(max(0,e-(k+eps)//2))]
        if not rows:
            return np.zeros((0,self.n), dtype=np.int64)
        j,k = np.array(rows).T
        return np.concatenate([
            self.jet((-a*s-b,s,1), (1,0,0), (0,1,-s), (-1,-a,-b), (0,0,1),
                     int(j.max()))[j,k]
            for s in range(self.a+self.m+1)
        ])

    @lru_cache(None)
    def node(self, triple, cut):
        rows = [(j,k) for j in range(max(0,(cut+1)//2))
                for k in range(min(self.m+1,cut-2*j))]
        if not rows:
            return np.zeros((0,self.n),dtype=np.int64)
        j,k = np.array(rows).T
        first, _, last = triple
        x = np.cross((1,*CELLS[first]), (1,*CELLS[last]))
        chart = np.flatnonzero(x)[0]
        u,v = np.delete(np.eye(3,dtype=np.int64),chart,axis=0)
        return np.concatenate([
            self.jet(x,u+s*v,np.cross(x,u+s*v),np.cross(x,v),np.cross(u,v),
                     int(j.max()))[j,k]
            for s in range(self.a+self.m+1)
        ])

    def eval_monomials(self, points):
        a,b = points.T
        # On x0=1 we have w=(a db-b da,-db,da). Interpolate the binary
        # coefficients by evaluation at da=1, db=0,...,m.
        vals = []
        for t in range(self.m+1):
            entries = np.ones((len(a),self.n), dtype=np.int64)
            for col, exponent in zip((a,b,a*t-b,-t+0*a,0*a+1),
                                       (*self.x[1:],*self.w)):
                pw = np.array([pow(int(x)%P,i,P) for i in range(int(exponent.max())+1)
                               for x in col], dtype=np.int64).reshape(-1,len(a))
                entries = entries*pw[exponent].T%P
            vals.append(entries)
        vand = Matrix(K, [[pow(t,k,P) for k in range(self.m+1)] for t in range(self.m+1)])
        inv = np.array([int(x) for x in vand.inverse().list()], dtype=np.int64)
        result = np.stack(vals,axis=1)
        return (inv.reshape(self.m+1,self.m+1) @ result) % P


def spaces(m, n, points, compute_regular=True):
    polynomials = {}
    seen = set()
    off = {}
    regular = {}
    for mask in range(512):
        if mask.bit_count()%2 != n%2 or mask in seen:
            continue
        orbit = {image(mask,g):g for g in ACTIONS}
        seen.update(orbit)
        bits = [mask>>i&1 for i in range(9)]
        e = [(m+b)//2 for b in bits]
        a = sum(e)+(n-mask.bit_count())//2-2*m
        if a < 0:
            continue
        if a not in polynomials:
            polynomials[a] = Numerators(a,m)
        pol = polynomials[a]
        line_equations = np.concatenate([pol.line(i,b,e[i]) for i,b in enumerate(bits)])
        basis = kernel(line_equations)
        if not basis.shape[1]:
            continue
        if compute_regular:
            equations = np.concatenate([pol.node(tr, 2*sum(e[i] for i in tr)-m-sum(bits[i] for i in tr))
                                        for tr in TRIPLES])
            sub = kernel(equations @ basis % P)
        for char, action in orbit.items():
            swap,u,v = action
            # Pull back by the transpose of the action on the cell labels.
            if swap:
                u,v = v,u
                action = (swap,u,v)
            coords = np.array(apply(action, *points.T)).T
            ev = pol.eval_monomials(coords) @ basis % P
            weights = np.array([pow(int(comb(m,k)),-1,P)*u**(m-k)*v**k%P
                                for k in range(m+1)])
            ev = ev*weights[None,:,None]%P
            if swap:
                ev = ev[:,::-1,:]
            off[char] = ev
            if compute_regular and sub.shape[1]:
                regular[char] = ev @ sub % P
    return off, regular


def monomial_groups(forms):
    items = [(mask,i) for mask,v in sorted(forms.items()) for i in range(v.shape[2])]
    groups = defaultdict(list)
    for j,left in enumerate(items):
        for right in items[j:]:
            groups[left[0]^right[0]].append((left,right))
    return groups


def quadratic_rows(forms, columns, linear_values, m):
    masks = np.array([a[0]&b[0] for a,b in columns])
    multiplier = np.ones((len(linear_values),len(columns)),dtype=np.int64)
    for i, ls in enumerate(linear_values.T):
        flags = (masks>>i)&1!=0
        multiplier[:,flags] = multiplier[:,flags]*ls[:,None]%P
    a = np.stack([forms[t][:,:,i] for (t,i),_ in columns],axis=2)
    b = np.stack([forms[t][:,:,i] for _,(t,i) in columns],axis=2)
    diag = np.array([l==r for l,r in columns],dtype=bool)
    different = ~diag
    rows = []
    for i,j in combinations(range(m),2):
        value = a[:,i]*b[:,j+1]-a[:,i+1]*b[:,j]
        value[:,different] += (b[:,i]*a[:,j+1]-b[:,i+1]*a[:,j])[:,different]
        rows.append(value*multiplier%P)
    return np.concatenate(rows)


def maximal_cliques(available, used, forbidden, adj, output):
    if not available and not forbidden:
        output.append(tuple(sorted(used)))
    while available:
        v = min(available)
        available.remove(v)
        maximal_cliques(available & adj[v], used|{v}, forbidden & adj[v], adj, output)
        forbidden.add(v)


def check_moduli(m, points, forms, all_cliques):
    dim = {c:v.shape[2] for c,v in forms.items()}
    lin = (1 + points @ np.array(CELLS).T)%P
    groups = monomial_groups(forms)
    adj = defaultdict(set)
    ncols = nrank = defects = 0
    qrows = {}
    for mask, columns in sorted(groups.items()):
        r = quadratic_rows(forms, columns, lin, m)
        rr, piv = reduced(r)
        qrows[mask] = (columns,rr)
        if mask == 0:
            assert all(len(reduced(r[:,[j for j,(a,b) in enumerate(columns) if a[0]==c]])[1])
                       ==d*(d+1)//2 for c,d in dim.items())
            print("trivial block rank",len(piv),"of",len(columns),"all single characters full")
            continue
        ncols += len(columns)
        nrank += len(piv)
        if len(piv)<len(columns):
            defects += 1
            free = sorted(set(range(len(columns)))-set(piv))
            support = set(free)
            support.update(piv[j] for j in np.flatnonzero(rr[:,free].any(axis=1)))
            for j in support:
                (a,_),(b,_) = columns[j]
                adj[a].add(b)
                adj[b].add(a)
    counts = (len(groups)-1,ncols,nrank,defects,sum(map(len,adj.values()))//2)
    print("nontrivial blocks, columns, rank, deficient, touched pairs:",counts)
    cliques = []
    maximal_cliques(set(adj),set(),set(),adj,cliques)
    cliques = [c for c in cliques if len(c)>1]
    varcount = lambda c: sum(dim[x] for x in c)
    print("cliques (size, variables):", sorted(Counter((len(c),varcount(c)) for c in cliques).items()))
    if not cliques:
        return
    cliques = sorted(cliques, key=lambda c:(-varcount(c),-len(c),c))
    if not all_cliques:
        cliques = [c for j,c in enumerate(cliques)
                   if j<2 or (len(c),varcount(c)) not in {(len(d),varcount(d)) for d in cliques[:j]}]
    with Path(f"cliques{m}.sing").open("w") as out:
        for index,cl in enumerate(cliques):
            vars_ = {(c,j): k+1 for k,(c,j) in enumerate((c,j) for c in cl for j in range(dim[c]))}
            print(f"ring r{index}={P},(x(1..{len(vars_)})),dp;",file=out)
            equations = []
            for columns, rows in qrows.values():
                keep = [j for j,(a,b) in enumerate(columns) if a in vars_ and b in vars_]
                if not keep:
                    continue
                rr,_ = reduced(rows[:,keep])
                monomials = [f"x({vars_[columns[j][0]]})*x({vars_[columns[j][1]]})" for j in keep]
                for row in rr:
                    equations.append("+".join(f"{row[j]}*{monomials[j]}" for j in np.flatnonzero(row)))
            print("ideal I="+",\n".join(equations)+";",file=out)
            print("ideal G=std(I);",file=out)
            label = f"{index} masks {cl} dims {tuple(dim[c] for c in cl)} quadrics {len(equations)} dim "
            print(f'print("{label}"+string(dim(G)));',file=out)
        print("quit;",file=out)


def test_control(m):
    # Coefficients already divided by their binomial factors. The middle
    # terms of a synthetic pure power exercise polarization and binomial weights.
    a = np.array([[(pow(2,m-k,P)*pow(5,k,P))%P for k in range(m+1)]])
    b = a.copy()
    b[0,m] += 1
    col = [((0,0),(0,0))]
    lin = np.ones((1,9),dtype=np.int64)
    assert not quadratic_rows({0:a[:,:,None]},col,lin,m).any()
    assert quadratic_rows({0:b[:,:,None]},col,lin,m).any()


if __name__ == "__main__":
    m = int(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv)>2 else 0
    test_control(m)
    rng = random.Random(42001+m)
    points = np.array([(a,b) for a,b in ((rng.randrange(P),rng.randrange(P)) for _ in range(82))
                       if all((1+a*i+b*j)%P for i,j in CELLS)])[:80]
    forms, regular = spaces(m,n,points)
    print(f"degree {m}, twist {n}, prime {P}, points {len(points)}, characters {len(forms)}, "
          f"off {sum(v.shape[-1] for v in forms.values())}, regular {sum(v.shape[-1] for v in regular.values())}")
    if n==0:
        if m==4:
            assert len(regular)==1 and set(regular)=={0}
            assert quadratic_rows(regular,[((0,0),(0,0))],np.ones((len(points),9),dtype=np.int64),m).any()
        check_moduli(m, points, forms, True)
    elif m==4 and n==-1:
        assert set(forms)=={16} and forms[16].shape[-1]==1
        for ab, (a,b,c,d,e) in zip(points[:2],forms[16][:2,:,0]):
            J = (int(a)*(int(c)*int(e)-int(d)**2)
                 -int(b)*(int(b)*int(e)-int(d)*int(c))
                 +int(c)*(int(b)*int(d)-int(c)**2))%P
            print("tau sample",tuple(int(x) for x in ab),"normalized",tuple(map(int,(a,b,c,d,e))),"J",J)
            assert J
