"""Check the missing perpendicular-pair Riemann--Roch control at p=65521."""
from collections import defaultdict
import numpy as np
from verify import CELLS, P, TRIPLES, reduced, spaces

selected = (1, 4)
positions = [(a,0) for a in range(2,18)] + [(0,b) for b in range(2,18)]
points = np.array(positions)
forms, _ = spaces(1,7,points,compute_regular=False)
values = (1+points@np.array(CELLS).T)%P
denoms = {}
for mask in forms:
    factors = values[:,[i for i in range(9) if (mask>>i)&1]]
    denoms[mask] = np.array([pow(int(np.prod(row,dtype=object))%P,-1,P) for row in factors])
subgroup = {0}
for index in selected:
    first,middle,last = TRIPLES[index]
    for pair in ((first,middle),(middle,last)):
        step = sum(1<<j for j in pair)
        subgroup |= {step^g for g in subgroup}
groups = defaultdict(list)
for mask in forms:
    groups[min(mask^g for g in subgroup)].append(mask)
ambient = sum(a.shape[2] for a in forms.values())
rank = 0
for group in groups.values():
    offsets = {c:sum(forms[d].shape[2] for d in group[:i]) for i,c in enumerate(group)}
    columns = sum(forms[c].shape[2] for c in group)
    rows = []
    for k,index in enumerate(selected):
        line_mask = sum(1<<j for j in TRIPLES[index])
        projection = {c & ~line_mask for c in group}
        for family in projection:
            block = np.zeros((16,2,columns),dtype=np.int64)
            for mask in group:
                if mask&~line_mask != family:
                    continue
                samples = slice(16*k,16*(k+1))
                num = forms[mask][samples]
                weight = denoms[mask][samples]
                if (mask & line_mask).bit_count() >= 2:
                    weight = weight*values[samples,TRIPLES[index][0]]%P
                begin = offsets[mask]
                block[:,:,begin:begin+num.shape[2]] = num*weight[:,None,None]%P
            rows.append(block.reshape(-1,columns))
    rank += len(reduced(np.concatenate(rows))[1])
print(f"p={P} m=1 J=6 S={selected}, ambient {ambient}; rank {rank}; kernel {ambient-rank}; RR {2016+16*len(selected)}")
assert ambient-rank == 2048
