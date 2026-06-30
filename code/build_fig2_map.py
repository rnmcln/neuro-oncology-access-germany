import json, csv, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'sans-serif',
    'font.sans-serif':['Arial','Liberation Sans','Nimbus Sans','DejaVu Sans'],
    'font.size':10,'svg.fonttype':'none','pdf.fonttype':42})
gj=json.load(open('states.geojson'))
def rings(feat):
    g=feat['geometry']; polys=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
    return [np.array(p[0]) for p in polys]
def load(fn):
    R=list(csv.DictReader(open(fn))); return np.array([[float(r['lon']),float(r['lat'])] for r in R])
# colour-blind-safe colours + distinct marker shapes (legible in greyscale)
caps=[('a','Certified neuro-oncology centres (n=66)','study2/sites_d1_neuroonc.csv','#0072B2','o',15),
      ('b','Personalised oncology / DNPM (n=29)','study2/sites_d2_precision.csv','#009E73','s',17),
      ('c','Dedicated SRS platforms (n=16)','study2/sites_d3_radiosurgery.csv','#E69F00','^',34),
      ('d','Proton therapy (n=4)','study2/sites_d4_proton.csv','#D55E00','D',48)]
fig,axes=plt.subplots(1,4,figsize=(11,4.3),dpi=600)
for ax,(lab,name,fn,col,mk,ms) in zip(axes,caps):
    for feat in gj['features']:
        for r in rings(feat): ax.plot(r[:,0],r[:,1],color='0.75',lw=0.5,zorder=1)
    P=load(fn)
    ax.scatter(P[:,0],P[:,1],s=ms,c=col,marker=mk,edgecolor='white',linewidth=0.5,zorder=3)
    ax.set_aspect(1/np.cos(np.radians(51))); ax.axis('off')
    ax.set_xlim(5.5,15.5); ax.set_ylim(47.1,55.2)
    ax.text(0.02,0.99,lab,transform=ax.transAxes,fontsize=13,fontweight='bold',va='top')
    ax.text(0.5,-0.03,name,transform=ax.transAxes,fontsize=9,ha='center',va='top',color=col,fontweight='bold')
fig.subplots_adjust(left=0.005,right=0.995,top=0.99,bottom=0.10,wspace=0.05)
base='study2/fig2_site_map'
fig.savefig(base+'.svg',bbox_inches='tight')
fig.savefig(base+'.pdf',bbox_inches='tight')
fig.savefig(base+'_600dpi.png',dpi=600,bbox_inches='tight')
fig.savefig(base+'_600dpi.tiff',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
print("Fig2 saved: svg, pdf, _600dpi.png, _600dpi.tiff")
