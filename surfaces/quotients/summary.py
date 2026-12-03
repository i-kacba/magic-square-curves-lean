"""Per-configuration summary of quotient kinds (counts up to Stab(A)). Run: python summary.py"""
from collections import Counter
from catalogue import main
reps7, catalogue, per_A = main()
kinds = ['rational', 'K3', 'Enriques', 'K3 (non-minimal)', 'Enriques (non-minimal)',
         'properly elliptic', 'general type']
print('| A | ' + ' | '.join(kinds) + ' | total |')
print('|---|' + '---:|' * (len(kinds) + 1))
for k, A in enumerate(reps7):
    c = Counter()
    for key_A, (key, inv) in per_A[A].items():
        kind = inv['kind']
        if kind in ('K3', 'Enriques') and inv['n'] == 7:
            kind += ' (non-minimal)'
        c[kind] += 1
    assert sum(c[x] for x in kinds) == len(per_A[A])
    print(f"| A{k+1} | " + ' | '.join(str(c[x]) for x in kinds) + f" | {len(per_A[A])} |")
