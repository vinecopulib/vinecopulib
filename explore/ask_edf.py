import sys,collections,numpy as np
D=collections.defaultdict(list)
for l in open(sys.argv[1]):
    f=l.rstrip().split(';'); D[f[3],int(f[1]),int(f[4]),f[0]].append([float(x) for x in f[5:]])
mu={l.split(':')[0]:float(l.split()[-1]) for l in open(sys.argv[2]) if 'mean log density' in l}
print('overfit n (in-sample - out-of-sample log-likelihood) / npars: #823, exponent 0.4, exponent 1/3; mean over the 12 shapes [smallest, largest]')
for m in ('constant','linear','quadratic'):
    for n in (200,1000,10000):
        s=f'{m:10s}{n:6d}'
        for v in (1,2,3):
            q=[n*(A[4]-(mu[k]-A[1]))/A[3] for k in mu for A in [np.array(D[m,n,v,k]).mean(0)]]
            s+=f'   {np.mean(q):.2f} [{min(q):.2f}, {max(q):.2f}]'
        print(s)
