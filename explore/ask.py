import sys,collections,numpy as np
D=collections.defaultdict(dict); order=[]
for l in open(sys.argv[1]):
    f=l.rstrip().split(';'); k=(f[0],int(f[1]),f[3]); 
    if f[0] not in order: order.append(f[0])
    D[k].setdefault(int(f[2]),{})[int(f[4])]=[float(x) for x in f[5:]]
order.sort(key=lambda s:(s[0]!='X',)); V=sorted(next(iter(next(iter(D.values())).values())))
base=V[0]; print('versions',V,'base',base)
for me in ('constant','linear','quadratic','all'):
    print('=====',me)
    for n in (200,1000,10000):
        for s in order:
            ms=[me] if me!='all' else ['constant','linear','quadratic']; 
            A=np.array([[ [D[s,n,m][r][v][:4] for v in V] for r in sorted(D[s,n,m])] for m in ms])  # method, rep, version, stat
            L=A[...,0].mean(1); d=100*(L/L[:,:1]-1); se=100*(A[...,0]-A[...,:1,0]).std(1,ddof=1)/np.sqrt(A.shape[1])/L[:,:1]
            K=1e3*(A[...,1]-A[...,:1,1]).mean(1)
            print(f'{n:6d} {s:24s} L1 {base}: {L[:,0].mean():.4f}  change %: '+' '.join('%+6.1f(%.1f)'%(d[:,i].mean(),np.sqrt((se[:,i]**2).sum())/len(ms)) for i in range(1,len(V)))+'   loss 1e-3 nats: '+' '.join('%+7.1f'%K[:,i].mean() for i in range(1,len(V)))+'   factor '+' '.join('%.2f'%x for x in np.median(A[0,...,2],0))+'   npars '+' '.join('%.0f'%x for x in A[...,3].mean((0,1))))
        for g in 'XU':
            X=[]
            for s in order:
                if s[0]!=g: continue
                for m in ms: L=np.array([[D[s,n,m][r][v][0] for v in V] for r in D[s,n,m]]).mean(0); X.append(100*(L/L[0]-1))
            print(f'{n:6d} mean {g}: '+' '.join('%+.1f'%x for x in np.mean(X,0)[1:]))
