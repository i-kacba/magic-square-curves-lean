# Numerical cross-check. For each eight-line double plane type, project the normalised
# Frobenius traces a(p)/p on U onto the 8 quadratic characters of conductor dividing 24 (fields unramified
# outside 2, 3): n_chi = mean of chi(p) a(p)/p ~ multiplicity of chi in the Galois action on algebraic classes of U.
import numpy as np, sys, json
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return [int(x) for x in np.nonzero(s)[0]]
cells=[(i,j) for i in (-1,0,1) for j in (-1,0,1)]
rel={'8a':(1,0),'8b':(1,1),'8c':(0,0)}
N=int(sys.argv[1]); res={k:[] for k in rel}
for p in primes(N):
    if p<5: continue
    chi=np.full(p,-1,np.int8); chi[(np.arange(1,p,dtype=np.int64)**2)%p]=1; chi[0]=0
    S,D=np.meshgrid(np.arange(p,dtype=np.int32),np.arange(p,dtype=np.int32),indexing='ij')
    vals={c:chi[(1+c[0]*S+c[1]*D)%p] for c in cells}
    d=np.arange(p,dtype=np.int32)
    for name,c0 in rel.items():
        prod=np.ones((p,p),np.int8)
        for c in cells:
            if c!=c0: prod=prod*vals[c]
        tot=int(prod.astype(np.int64).sum())
        pr=np.ones(p,np.int64)
        for c in cells:
            if c!=c0: pr=pr*chi[(c[0]+c[1]*d)%p]
        tot+=int(pr.sum()); v=1
        for c in cells:
            if c!=c0: v*=int(chi[c[1]%p])
        res[name].append((p,tot+v))
json.dump(res,open('oct_traces_%d.json'%N,'w'))
def kron(dsc,p):  # Kronecker symbol (dsc/p) for odd prime p
    r=pow(dsc%p,(p-1)//2,p); return -1 if r==p-1 else r
discs=[1,-4,8,-8,-3,12,-24,24]
for name in rel:
    ps=np.array([a for a,_ in res[name]]); r=np.array([b for _,b in res[name]],float)/ps
    line=[]
    for dsc in discs:
        ch=np.array([kron(dsc,int(p)) for p in ps],float)
        line.append('chi_%d: %+.2f'%(dsc,(ch*r).mean()))
    sel=(ps%24==1)
    print(name,'n=%d'%len(ps),'| '+'  '.join(line),'| 2nd moment %.2f'%(r**2).mean(),'| mean over p=1 mod 24: %.2f (n=%d)'%(r[sel].mean(),sel.sum()),'| sd of each projection ~ %.2f'%(np.sqrt((r**2).mean()/len(ps))))
