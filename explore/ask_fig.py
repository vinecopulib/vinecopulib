import sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import norm
O=sys.argv[1]; ink='#1a1a19'; mute='#6b6a66'
cm=LinearSegmentedColormap.from_list('b',['#ffffff','#cce3fd','#9dc8f7','#6aabf1','#338ced','#2370cd','#1757ac','#0e3d7e'])
rows=[(2,'X shape','mixture, correlation 0.9 / −0.9'),(7,'U shape','Y = X² + 0.5 ε')]
fig,ax=plt.subplots(2,5,figsize=(13,5.9),constrained_layout=True); z=np.linspace(-4,4,101)
for i,(k,a,b) in enumerate(rows):
    D=np.loadtxt(f'{O}/dens{k}.txt').reshape(101,101,4); u=np.loadtxt(f'{O}/obs{k}.txt'); x=norm.ppf(u); top=np.quantile(D[...,0][D[...,0]>1e-3],.985)
    e=[abs(D[...,j]-D[...,0]).sum()*.08**2 for j in range(4)]
    ax[i,0].plot(x[:,0],x[:,1],'o',ms=2.2,color='#2370cd',mew=0,alpha=.55)
    for j,t in enumerate(('True density','main','#823','new rule')):
        im=ax[i,j+1].pcolormesh(z,z,D[...,j].T,cmap=cm,vmin=0,vmax=top,shading='gouraud',rasterized=True)
        ax[i,j+1].set_title(t if j==0 else f'{t}: error {e[j]:.2f}',color=ink,fontsize=11)
    ax[i,0].set_title('Sample, n = 1,000',color=ink,fontsize=11); ax[i,0].set_ylabel(f'{a}\n{b}',color=ink,fontsize=11)
    c=fig.colorbar(im,ax=ax[i,:],shrink=.85,pad=.01,extend='max'); c.outline.set_visible(False); c.ax.tick_params(labelsize=8,colors=mute); c.set_label('density',color=mute,fontsize=9)
for a in ax.ravel(): a.set_xlim(-3.2,3.2);a.set_ylim(-3.2,3.2);a.set_aspect('equal');a.set_xticks([-2,0,2]);a.set_yticks([-2,0,2]);a.tick_params(labelsize=8,colors=mute,length=0);[s.set_color('#d9d8d3') for s in a.spines.values()]
fig.suptitle('tll fits (constant method) to one sample, on the normal scale. Error: integrated absolute difference from the true density',color=ink,fontsize=11.5)
fig.savefig(sys.argv[2],dpi=130,facecolor='white')
