"""Traces after removing the trivial lattices of the elliptic quotients."""

DIMENSIONS = {'8a+': 4, '8a-': 5, '8b+': 4, '8b-': 6, '8c+': 5}


def powers_in_field(field, p, r):
    """Elements in primitive-root power order, with the corresponding discrete logs."""
    import numpy as np

    q = p**r
    poly, primitive = field.find_irreducible(p, r)
    if r == 1:
        powers = np.empty(q-1, dtype=np.int64)
        value = 1
        for e in range(q-1):
            powers[e] = value
            value = value * primitive % p
    else:
        powers = np.empty(q-1, dtype=np.int64)
        value = [1] + [0]*(r-1)
        places = [p**i for i in range(r)]
        for e in range(q-1):
            powers[e] = sum(a*b for a, b in zip(value, places))
            top = value[-1]
            value = [(x-top*y) % p for x, y in zip([0]+value[:-1], poly)]
    assert len(set(powers)) == q-1
    logs = np.zeros(q, dtype=np.int64)
    logs[powers] = np.arange(q-1)
    return powers, logs


def elliptic_traces(field, p, r):
    """Character sums on the affine cubic fibres and the fibre at infinity."""
    import numpy as np

    q = p**r
    powers, logs = powers_in_field(field, p, r)
    chi = np.ones(q, dtype=np.int8)
    chi[powers[1::2]] = -1
    chi[0] = 0
    elems = np.arange(q, dtype=np.int64)
    negs = field.neg_vec(elems, p, r)
    sq = np.zeros(q, dtype=np.int64)
    sq[powers] = powers[2*logs[powers] % (q-1)]
    lo = p**(r//2)
    a, b = np.arange(lo, dtype=np.int64), np.arange(q//lo, dtype=np.int64)
    add_lo = field.add_vec(a[:, None]+0*a[None, :], a[None, :], p, r//2)
    add_hi = lo*field.add_vec(b[:, None]+0*b[None, :], b[None, :], p, (r+1)//2)

    def shifted(shift):
        """x -> chi(x-shift), with x in element order."""
        minus = negs[shift]
        indices = add_hi[minus//lo, :, None] + add_lo[minus % lo, None, :]
        return chi[indices].reshape(q)

    one = shifted(1)
    out = {'8a+': 0, '8a-': 0, '8b+': 0, '8b-': 0, '8c+': -1}
    linear_twist = chi[field.add_vec(negs, 1, p, r)]
    quadratic_twist = chi[field.add_vec(negs[sq], 1, p, r)]
    for grid_size, prefix in ((1, '8a'), (2, '8b')):
        left = sq[field.add_vec(elems, grid_size, p, r)]
        right = sq[field.add_vec(negs, grid_size, p, r)]
        paired = powers[(logs[left]+logs[right]) % (q-1)]
        paired[(left == 0) | (right == 0)] = 0
        for s in range(q):
            pair = shifted(left[s])*shifted(right[s])
            plus_sum = int(np.dot(one.astype(np.int64), pair.astype(np.int64)))
            minus_sum = int(np.dot(shifted(paired[s]).astype(np.int64), pair.astype(np.int64)))
            out[prefix+'+'] += int(chi[p-1] * linear_twist[s]) * plus_sum
            out[prefix+'-'] += int(linear_twist[s]) * minus_sum
            if grid_size == 1:
                out['8c+'] += int(chi[p-1] * quadratic_twist[s]) * plus_sum
    return out
