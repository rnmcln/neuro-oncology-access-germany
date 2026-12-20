import numpy as np, json
from matplotlib.path import Path
rng=np.random.default_rng(7)

big=np.load('study2/grid_road_big.npz'); samp=big['samp']
DUR={k:big['dur_'+k] for k in ['D1','D2','D3','D4']}
N=len(samp)
g=np.load('grid_cells.npz'); slat=g['lat'][samp]; slon=g['lon'][samp]; spop=g['pop'][samp]
aux=np.load('study2/grid_road_aux.npz'); MAT=aux['MAT']
sl=np.load('study2/_aux_slices.npy',allow_pickle=True).item()
def block(name): a,b=sl[name]; return MAT[:,a:b]
d3=block('d3'); x3=block('x3'); d4=block('d4'); x4=block('x4')

def share(d,t): return 100*np.mean(d<=t)
def stats(d):
    return dict(w30=round(share(d,30),1),w60=round(share(d,60),1),w90=round(share(d,90),1),
               w120=round(share(d,120),1),mean=round(float(d.mean()),1),median=round(float(np.median(d)),1),
               beyond60=round(share(d,1e9)-share(d,60),1))
# PPS sample => unweighted statistics
out={'n_sample':N,'caps':{}}
for k in ['D1','D2','D3','D4']:
    out['caps'][k]=stats(DUR[k])

# bootstrap CIs for w60 and increments
def ci(vals):
    lo,hi=np.percentile(vals,[2.5,97.5]); return [round(lo,1),round(hi,1)]
B=1000
boot={k:{'w60':[],'mean':[]} for k in ['D1','D2','D3','D4']}
incb={k:[] for k in ['D2','D3','D4']}; condb={k:[] for k in ['D2','D3','D4']}
for _ in range(B):
    idx=rng.integers(0,N,N)
    for k in ['D1','D2','D3','D4']:
        boot[k]['w60'].append(share(DUR[k][idx],60)); boot[k]['mean'].append(DUR[k][idx].mean())
    d1b=DUR['D1'][idx]
    for k in ['D2','D3','D4']:
        dk=DUR[k][idx]
        incb[k].append((dk-d1b).mean())
        m=d1b<=60; condb[k].append(100*np.mean((dk[m]<=60)))
for k in ['D1','D2','D3','D4']:
    out['caps'][k]['w60_CI']=ci(boot[k]['w60']); out['caps'][k]['mean_CI']=ci(boot[k]['mean'])
# increments (raw mean diff = diff of means; consistent with Table2)
out['increment']={}
for k in ['D2','D3','D4']:
    # report increment as the difference of the rounded mean drive times so that
    # Table 3 is exactly consistent with Table 2 (mean of per-cell differences
    # equals the difference of means; rounding is applied to the displayed means)
    inc=round(out['caps'][k]['mean'],1)-round(out['caps']['D1']['mean'],1)
    m=DUR['D1']<=60; cond=100*np.mean(DUR[k][m]<=60)
    out['increment'][k]=dict(extra_min=round(float(inc),1),extra_CI=ci(incb[k]),
                             cond_reach60=round(float(cond),1),cond_CI=ci(condb[k]))

# cross-border on 50k (exact): domestic vs +foreign
def mins(*arrs): return np.minimum.reduce(arrs)
d3dom=d3.min(1); d3cb=np.minimum(d3dom,x3.min(1))
d4dom=d4.min(1); d4cb=np.minimum(d4dom,x4.min(1))
out['crossborder']={
 'D3':{'dom60':round(share(d3dom,60),1),'cb60':round(share(d3cb,60),1),
       'dom120':round(share(d3dom,120),1),'cb120':round(share(d3cb,120),1)},
 'D4':{'dom60':round(share(d4dom,60),1),'cb60':round(share(d4cb,60),1),
       'dom120':round(share(d4dom,120),1),'cb120':round(share(d4cb,120),1)}}

# leave-one-out on 50k full matrices for D3,D4
import csv
def names(fn): return [r['loc'] for r in csv.DictReader(open(fn))]
def loo(MATc,sitenames):
    base=share(MATc.min(1),1e9)-share(MATc.min(1),60)
    res=[]
    for j in range(MATc.shape[1]):
        keep=np.delete(MATc,j,1); newmin=keep.min(1)
        res.append((sitenames[j],round((share(newmin,1e9)-share(newmin,60))-base,2)))
    res.sort(key=lambda x:-x[1]); return round(base,1),res[:5]
out['loo']={}
b3,r3=loo(d3,names('study2/sites_d3_radiosurgery.csv')); out['loo']['D3']={'base_beyond60':b3,'top':r3}
b4,r4=loo(d4,names('study2/sites_d4_proton.csv'));      out['loo']['D4']={'base_beyond60':b4,'top':r4}

# CyberKnife sensitivity: add plausible extra CK sites? report effect of removing-vs-adding handled in text;
# here report D3 with only cranial-dedicated (GammaKnife+ZAP-X) vs full pooled
dev=[r['dedicated_cranial'] for r in csv.DictReader(open('study2/sites_d3_radiosurgery.csv'))]
cran=np.array([i for i,v in enumerate(dev) if v.strip().lower() in('1','true','yes')])
d3cran=d3[:,cran].min(1)
out['d3_split']={'pooled_w60':round(share(d3.min(1),60),1),
                 'cranial_only_w60':round(share(d3cran,60),1),
                 'n_cranial':int(len(cran)),'n_pooled':d3.shape[1]}

# per-state assignment via point-in-polygon.
# Polygon holes are honoured (a point in a hole is not inside), and where several
# state outlines contain a point (nested city-states: Berlin in Brandenburg,
# Bremen in Niedersachsen), the smallest-area state is chosen.
gj=json.load(open('states.geojson'))
def ring_area(r):
    a=np.array(r); x=a[:,0]; y=a[:,1]
    return abs(np.sum(x*np.roll(y,-1)-np.roll(x,-1)*y))/2.0
def state_geom(feat):
    g=feat['geometry']
    polys=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
    paths=[]; area=0.0
    for poly in polys:                         # poly[0]=outer ring, poly[1:]=holes
        outer=Path(np.array(poly[0])); holes=[Path(np.array(h)) for h in poly[1:]]
        paths.append((outer,holes)); area+=ring_area(poly[0])-sum(ring_area(h) for h in poly[1:])
    return paths,area
pts=np.column_stack([slon,slat])
state_assign=np.full(N,'',dtype=object)
best_area=np.full(N,np.inf)
for feat in gj['features']:
    nm=feat['properties']['name']; paths,area=state_geom(feat)
    inside=np.zeros(N,bool)
    for outer,holes in paths:
        ins=outer.contains_points(pts)
        for h in holes: ins&=~h.contains_points(pts)
        inside|=ins
    take=inside & (area<best_area)             # smallest containing state wins
    state_assign[take]=nm; best_area[take]=area
out['per_state']={}
for nm in sorted(set(state_assign)):
    if nm=='': continue
    m=state_assign==nm
    out['per_state'][nm]={'n':int(m.sum()),
        **{k:round(share(DUR[k][m],60),1) for k in ['D1','D2','D3','D4']}}
out['unassigned']=int((state_assign=='').sum())

# urban/rural via density tiers (cell pop = inhabitants/km^2), DEGURBA-style approximation
dens=spop
tier=np.where(dens>=1500,'urban (>=1500/km2)',np.where(dens>=300,'intermediate (300-1499)','rural (<300)'))
out['urban_rural']={}
for t in ['urban (>=1500/km2)','intermediate (300-1499)','rural (<300)']:
    m=tier==t
    out['urban_rural'][t]={'pop_share':round(100*m.mean(),1),
        **{k:round(share(DUR[k][m],60),1) for k in ['D1','D2','D3','D4']}}

json.dump(out,open('study2/results_big.json','w'),indent=1,default=str)
print(json.dumps(out,indent=1,default=str)[:2600])
