import numpy as np, sys
from scipy.stats import norm, t as st, rankdata, gamma
from scipy.special import gammaln
rng=np.random.default_rng(20261229)
G=np.arange(-3.6,3.61,.12); X,Y=np.meshgrid(G,G,indexing='ij'); P=np.c_[X.ravel(),Y.ravel()]; PU=norm.cdf(P); base=norm.pdf(P).prod(1); da=.12**2
# --- the two rules, written from their definitions
def old(z,cor,lam=.01,K=5):   # #823
    n=len(z); r=np.c_[rankdata(z[:,0]),rankdata(z[:,1])]/n-.5/n; k=np.arange(1,K+1)
    A,B=[np.cos(np.pi*np.outer(r[:,j],k)) for j in(0,1)]; A-=A.mean(0);B-=B.mean(0)
    C11,C22,C12=A.T@A/n,B.T@B/n,A.T@B/n;L=lam*np.diag(k**4.)
    i1=np.linalg.inv(np.linalg.cholesky(C11+L));i2=np.linalg.inv(np.linalg.cholesky(C22+L));U,s,V=np.linalg.svd(i1@C12@i2.T)
    p,q=i1.T@U[:,0],i2.T@V[0]; m=min(1,p@C12@q/np.sqrt((p@C11@p)*(q@C22@q)))
    return (max(abs(cor),.25/np.sqrt(n))/m)**(m/2)
def curv(z,cor):              # R by the integral of |t|^4 |phi|^2, both signs of the second frequency
    n=len(z); s=(z[:,0]+z[:,1])/np.sqrt(2+2*cor); d=(z[:,0]-z[:,1])/np.sqrt(2-2*cor); tot={}
    es=[np.exp(1j*j*s) for j in range(11)]; ed=[np.exp(1j*j*d) for j in range(11)]
    for j in range(-10,11):
        for k in range(-10,11):
            q=j*j+k*k
            if q>100: continue
            a=es[abs(j)] if j>=0 else es[-j].conj(); b=ed[abs(k)] if k>=0 else ed[-k].conj()
            tot[q]=tot.get(q,0)+q*q*(abs((a@b)/n)**2-2/n)
    c=np.cumsum([tot[q] for q in sorted(tot)]); return max(0,c.max())/(2*np.pi*(1-1/n))
new=lambda z,cor:1.15*max(1,curv(z,cor))**-.4
# --- constant method: Gaussian kernel, covariance n^(-1/3) S * factor, on the normal scale; mass per margin restored by a few rescalings
W=norm.cdf(G+.06)-norm.cdf(G-.06)
def fit(z,cor,f):
    n=len(z);S=np.array([[1,cor],[cor,1]])*n**(-1/3)*f; L=np.linalg.inv(np.linalg.cholesky(S)); a=z@L.T; b=P@L.T; out=np.zeros(len(P))
    for i in range(0,n,2000):
        D=((b[:,None,0]-a[None,i:i+2000,0])**2+(b[:,None,1]-a[None,i:i+2000,1])**2); out+=np.exp(-.5*D).sum(1)
    c=(out/n*np.linalg.det(L)/(2*np.pi)*da).reshape(X.shape)
    for _ in range(15): c*=(W/c.sum(1))[:,None]; c*=W/c.sum(0)
    return c.ravel()
# --- copulas: sampler and cell mass
def gm(rs,ws):
    def s(n):
        r=np.array(rs)[rng.choice(len(rs),n,p=ws)];e=rng.standard_normal((n,2));return np.c_[e[:,0],r*e[:,0]+np.sqrt(1-r*r)*e[:,1]]
    d=sum(w*np.exp(-(X**2-2*r*X*Y+Y**2)/(2*(1-r*r)))/(2*np.pi*np.sqrt(1-r*r)) for r,w in zip(rs,ws)); return s,d.ravel()*da
def stu(r,v):
    def s(n):
        e=rng.standard_normal((n,2));e[:,1]=r*e[:,0]+np.sqrt(1-r*r)*e[:,1];return norm.ppf(st.cdf(e/np.sqrt(rng.chisquare(v,n)/v)[:,None],v))
    q=st.ppf(PU,v);Q=(q[:,0]**2-2*r*q[:,0]*q[:,1]+q[:,1]**2)/(1-r*r)
    c=np.exp(gammaln(v/2+1)-gammaln(v/2))/(np.pi*v*np.sqrt(1-r*r))*(1+Q/v)**(-v/2-1)/st.pdf(q,v).prod(1); return s,c*base*da
def clay(th):
    def s(n): g=rng.gamma(1/th,size=(n,1));return norm.ppf((1+rng.exponential(size=(n,2))/g)**(-1/th))
    u,v=PU.T; return s,(1+th)*(u*v)**(-1-th)*(u**-th+v**-th-1)**(-2-1/th)*base*da
def frank(th):
    def s(n):
        u,p=rng.random((2,n));v=-np.log1p(p*np.expm1(-th)/(p+np.exp(-th*u)*(1-p)))/th;return norm.ppf(np.c_[u,v])
    u,v=PU.T;e=np.exp; return s,th*(1-e(-th))*e(-th*(u+v))/(1-e(-th)-(1-e(-th*u))*(1-e(-th*v)))**2*base*da
def reg(g,sd):   # u uniform, w = g(u) + sd e, both to normal margins
    ug=(np.arange(4000)+.5)/4000;gu=g(ug);wg=np.linspace(gu.min()-6*sd,gu.max()+6*sd,3000);F=np.array([norm.cdf((w-gu)/sd).mean() for w in wg]);f=np.array([norm.pdf((w-gu)/sd).mean()/sd for w in wg])
    def s(n):
        u=rng.random(n);w=g(u)+sd*rng.standard_normal(n);return norm.ppf(np.clip(np.c_[u,np.interp(w,wg,F)],1e-12,1-1e-12))
    keep=np.r_[True,np.diff(F)>1e-14];w=np.interp(PU[:,1],F[keep],wg[keep]);c=norm.pdf((w-g(PU[:,0]))/sd)/sd/np.interp(w,wg,f);return s,c*base*da
std={'gauss .5':gm([.5],[1]),'gauss -.75':gm([-.75],[1]),'gauss .2':gm([.2],[1]),'t(.5,5)':stu(.5,5),'t(0,4)':stu(0,4),'clayton 1.5':clay(1.5),'frank 6':frank(6.)}
oth={'gauss mix +-.85':gm([.85,-.85],[.5,.5]),'gauss mix .9/0':gm([.9,0],[.3,.7]),'zigzag':reg(lambda u:np.abs(((2.3*u)%1)-.5),.08),'quartic':reg(lambda u:(2*u-1)**4-(2*u-1)**2,.05),'heterosc':reg(lambda u:np.where(u<.5,u,0*u+.3),.1),'sin noisy':reg(lambda u:np.sin(2*np.pi*u),.6)}
print('mass of the true cells', {k:round(v[1].sum(),3) for k,v in {**std,**oth}.items()})
for n,R in((200,150),(1000,50),(10000,6)):
    for name,S in(('standard',std),('others',oth)):
        gr=[]
        for k,(s,tr) in S.items():
            E=[];Fa=[]
            for _ in range(R):
                x=s(n);z=norm.ppf(np.c_[rankdata(x[:,0]),rankdata(x[:,1])]/(n+1));cor=np.clip(np.corrcoef(z.T)[0,1],-.95,.95);f=[old(z,cor),new(z,cor)]
                E.append([np.abs(fit(z,cor,a)-tr).sum() for a in f]);Fa.append(f)
            E=np.array(E);m=E.mean(0);d=100*(m[1]/m[0]-1);se=100*np.std(E[:,1]-E[:,0])/np.sqrt(R)/m[0];gr.append(d);print(f'n={n:<6}{k:16s} L1 #823 {m[0]:.4f} new {m[1]:.4f}  {d:+6.1f}% (se {se:.1f})  factors {np.mean(Fa,0).round(2)}',flush=True)
        print(f'n={n} {name}: mean {np.mean(gr):+.1f}%',flush=True)
