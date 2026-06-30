import numpy as np, csv, requests, time, os, sys, json

t0=time.time(); BUDGET=float(sys.argv[1]) if len(sys.argv)>1 else 38.0
OUT='study2/grid_road_big.npz'
g=np.load('grid_cells.npz'); lat=g['lat']; lon=g['lon']; pop=np.clip(g['pop'],0,None)
idx=np.where(pop>0)[0]; w=pop[idx]/pop[idx].sum()
N=50000
rng=np.random.default_rng(20260630)
samp=rng.choice(idx,size=N,replace=True,p=w)
slat=lat[samp]; slon=lon[samp]

def load(fn):
    R=list(csv.DictReader(open(fn)))
    return np.array([[float(r['lat']),float(r['lon'])] for r in R])
caps={'D1':load('study2/sites_d1_neuroonc.csv'),
      'D2':load('study2/sites_d2_precision.csv'),
      'D3':load('study2/sites_d3_radiosurgery.csv'),
      'D4':load('study2/sites_d4_proton.csv')}
# cross-border augmented sets for D3/D4
xb=list(csv.DictReader(open('study2/sites_crossborder.csv')))
xb_d3=np.array([[float(r['lat']),float(r['lon'])] for r in xb if 'rs' in r['capability'].lower() or 'radio' in r['capability'].lower() or r['capability'].lower() in('d3','rs')])
xb_d4=np.array([[float(r['lat']),float(r['lon'])] for r in xb if 'proton' in r['capability'].lower() or r['capability'].lower()=='d4'])

if os.path.exists(OUT):
    d=np.load(OUT,allow_pickle=True); dur={k:d['dur_'+k] for k in caps}; done={k:d['done_'+k] for k in caps}
else:
    dur={k:np.full(N,np.nan) for k in caps}; done={k:np.zeros(N,bool) for k in caps}

BASE="http://router.project-osrm.org/table/v1/driving/"; sess=requests.Session()
def route_batch(cells_la, cells_lo, sites):
    M=len(sites)
    coords=";".join([f"{lo},{la}" for la,lo in sites]+[f"{lo},{la}" for la,lo in zip(cells_la,cells_lo)])
    srcs=";".join(str(M+i) for i in range(len(cells_la)))
    dests=";".join(str(i) for i in range(M))
    for att in range(4):
        try:
            j=sess.get(f"{BASE}{coords}",params={'sources':srcs,'destinations':dests,'annotations':'duration'},timeout=25).json()
            if j.get('code')=='Ok':
                D=np.array(j['durations'],float)/60.0  # cells x sites
                return np.nanmin(D,axis=1)
        except Exception: time.sleep(1.0)
    return None

# batch sizes keep total coords <=180
BS={'D1':110,'D2':140,'D3':160,'D4':170}
order=['D4','D3','D2','D1']  # cheap first
for cap in order:
    sites=caps[cap]; B=BS[cap]; nb=0
    rem=np.where(~done[cap])[0]
    for s in range(0,len(rem),B):
        if time.time()-t0>BUDGET: break
        bi=rem[s:s+B]
        out=route_batch(slat[bi],slon[bi],sites)
        if out is not None:
            dur[cap][bi]=out; done[cap][bi]=True; nb+=len(bi)
        time.sleep(0.15)
    np.savez_compressed(OUT,samp=samp,**{f'dur_{k}':dur[k] for k in caps},**{f'done_{k}':done[k] for k in caps})
    if time.time()-t0>BUDGET: break

prog={k:int(done[k].sum()) for k in caps}
print("progress /50000:",prog,"elapsed %.0fs"%(time.time()-t0))
