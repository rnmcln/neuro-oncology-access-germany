import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({
    'font.family':'sans-serif',
    'font.sans-serif':['Arial','Liberation Sans','Nimbus Sans','DejaVu Sans'],
    'font.size':10,'axes.linewidth':0.8,'svg.fonttype':'none','pdf.fonttype':42,
    'xtick.direction':'out','ytick.direction':'out'})

big=np.load('study2/grid_road_big.npz'); DUR={k:big['dur_'+k] for k in ['D1','D2','D3','D4']}
# Okabe-Ito colour-blind-safe palette + distinct line styles for greyscale legibility
style={'D1':('#0072B2','-' ,'Certified neuro-oncology centres'),
       'D2':('#009E73','--','Personalised oncology / DNPM'),
       'D3':('#E69F00','-.','Dedicated SRS platforms'),
       'D4':('#D55E00',(0,(1,1)),'Proton therapy')}

XMAX=180
t=np.linspace(0,XMAX,1801)
fig,ax=plt.subplots(figsize=(6.6,4.2),dpi=600)
# subtle reference lines behind the curves
for x in (30,60,90,120):
    ax.axvline(x,color='0.82',lw=0.6,zorder=1)
# empirical cumulative curves (no smoothing)
for k in ['D1','D2','D3','D4']:
    d=np.sort(DUR[k]); y=100*np.searchsorted(d,t,side='right')/len(d)
    col,ls,lab=style[k]
    ax.plot(t,y,color=col,linestyle=ls,lw=2.2,solid_capstyle='round',
            dash_capstyle='round',label=lab,zorder=3)
ax.set_xlim(0,XMAX); ax.set_ylim(0,100)
ax.set_xticks(range(0,XMAX+1,30)); ax.set_yticks(range(0,101,20))
ax.set_xlabel('Drive time to nearest site (minutes)',fontsize=10)
ax.set_ylabel('Population within drive time (%)',fontsize=10)
ax.tick_params(labelsize=9)
ax.spines[['top','right']].set_visible(False)
ax.margins(x=0)
# compact legend outside the plotting area, on the right, ordered top-to-bottom
leg=ax.legend(loc='center left',bbox_to_anchor=(1.02,0.5),frameon=False,
              fontsize=9,handlelength=2.6,labelspacing=0.9,borderaxespad=0)
fig.subplots_adjust(left=0.10,right=0.66,top=0.97,bottom=0.13)

base='study2/fig1_drivetime_curves'
fig.savefig(base+'.svg',bbox_inches='tight')
fig.savefig(base+'.pdf',bbox_inches='tight')
fig.savefig(base+'_600dpi.png',dpi=600,bbox_inches='tight')
fig.savefig(base+'_600dpi.tiff',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
print("Fig1 saved: svg, pdf, _600dpi.png, _600dpi.tiff")
print("threshold check (<=30/60/90/120):")
for k in ['D1','D2','D3','D4']:
    print(" ",k,[round(100*np.mean(DUR[k]<=x),1) for x in (30,60,90,120)])
