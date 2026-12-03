# Numerical cross-check: traces of Frobenius on the complement U of the obvious
# classes of the eight-line double planes w^2 = prod_{c != c0} (m + i S + j D), for primes p >= 5.
# a(p) = sum over P^2(F_p) of chi(f).  Mean of a(p)/p over primes ~ number of Q-rational algebraic classes in U.
import numpy as np, sys
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return [int(x) for x in np.nonzero(s)[0]]
cells=[(i,j) for i in (-1,0,1) for j in (-1,0,1)]
rel={'8a':(1,0),'8b':(1,1),'8c':(0,0)}
N=int(sys.argv[1]) if len(sys.argv)>1 else 700
res={k:[] for k in rel}
for p in primes(N):
    if p<5: continue
    chi=np.zeros(p,np.int64); sq=(np.arange(1,p,dtype=np.int64)**2)%p; chi[:]=-1; chi[sq]=1; chi[0]=0
    S,D=np.meshgrid(np.arange(p,dtype=np.int64),np.arange(p,dtype=np.int64),indexing='ij')
    for name,c0 in rel.items():
        tot=0
        # chart m=1
        prod=np.ones((p,p),np.int64)
        for (i,j) in cells:
            if (i,j)==c0: continue
            prod=prod*chi[(1+i*S+j*D)%p]
        tot+=int(prod.sum())
        # chart m=0,S=1
        d=np.arange(p,dtype=np.int64); pr=np.ones(p,np.int64)
        for (i,j) in cells:
            if (i,j)==c0: continue
            pr=pr*chi[(i+j*d)%p]
        tot+=int(pr.sum())
        # point (0:0:1)
        v=1
        for (i,j) in cells:
            if (i,j)==c0: continue
            v*=int(chi[j%p])
        tot+=v
        res[name].append((p,tot))
for name in rel:
    arr=res[name]; ps=np.array([a for a,_ in arr]); tr=np.array([b for _,b in arr],float)
    r=tr/ps
    print(name,'primes',len(ps),'mean a/p = %.3f'%r.mean(),' mean (a/p)^2 = %.3f'%(r**2).mean(), ' max|a/p| = %.2f'%np.abs(r).max())
    for mod,label in ((4,'mod 4'),(3,'mod 3'),(8,'mod 8'),(24,'mod 24')):
        out=[]
        for cl in sorted(set(int(x)%mod for x in ps)):
            sel=(ps%mod==cl)
            if sel.sum()>=5: out.append('%d:%.2f(n=%d)'%(cl,r[sel].mean(),sel.sum()))
        print('   by p',label,' '.join(out))
    print('   first traces',arr[:8])
