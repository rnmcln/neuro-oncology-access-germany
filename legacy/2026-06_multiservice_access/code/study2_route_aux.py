import numpy as np, csv, requests, time, os, sys
t0=time.time(); BUDGET=float(sys.argv[1]) if len(sys.argv)>1 else 38.0
OUT='study2/grid_road_aux.npz'
big=np.load('study2/grid_road_big.npz'); samp=big['samp']
g=np.load('grid_cells.npz'); slat=g['lat'][samp]; slon=g['lon'][samp]; N=len(samp)

def load(fn,filt=None):
    R=list(csv.DictReader(open(fn)))
    if filt: R=[r for r in R if filt(r)]
    return np.array([[float(r['lat']),float(r['lon'])] for r in R])
d3=load('study2/sites_d3_radiosurgery.csv')          # 16
d4=load('study2/sites_d4_proton.csv')                # 4
x3=load('study2/sites_crossborder.csv',lambda r:'radio' in r['capability'].lower())  # foreign RS
x4=load('study2/sites_crossborder.csv',lambda r:'proton' in r['capability'].lower()) # foreign proton
SITES=np.vstack([d3,x3,d4,x4]); M=len(SITES)
sl={'d3':(0,16),'x3':(16,16+len(x3)),'d4':(16+len(x3),16+len(x3)+4),'x4':(16+len(x3)+4,M)}
np.save('study2/_aux_slices.npy',sl)
if os.path.exists(OUT):
    d=np.load(OUT); MAT=d['MAT']; done=d['done']
else:
    MAT=np.full((N,M),np.nan); done=np.zeros(N,bool)
BASE="http://router.project-osrm.org/table/v1/driving/"; sess=requests.Session()
dests=";".join(str(i) for i in range(M)); B=150
rem=np.where(~done)[0]
for s in range(0,len(rem),B):
    if time.time()-t0>BUDGET: break
    bi=rem[s:s+B]
    coords=";".join([f"{lo},{la}" for la,lo in SITES]+[f"{lo},{la}" for la,lo in zip(slat[bi],slon[bi])])
    srcs=";".join(str(M+i) for i in range(len(bi)))
    ok=False
    for att in range(4):
        try:
            j=sess.get(f"{BASE}{coords}",params={'sources':srcs,'destinations':dests,'annotations':'duration'},timeout=25).json()
            if j.get('code')=='Ok':
                MAT[bi,:]=np.array(j['durations'],float)/60.0; done[bi]=True; ok=True; break
        except Exception: time.sleep(1.0)
    time.sleep(0.15)
    if s% (B*5)==0: np.savez_compressed(OUT,MAT=MAT,done=done)
np.savez_compressed(OUT,MAT=MAT,done=done)
print("aux routed:",int(done.sum()),"/",N,"cols",M,"elapsed %.0fs"%(time.time()-t0))
