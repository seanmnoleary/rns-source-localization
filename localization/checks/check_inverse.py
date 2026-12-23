# Noise-free simulated dipoles through each patient's own lead field: distance from the sLORETA maximum to the true source. Run from localization/: python checks/check_inverse.py
import sys,os,glob,numpy as np,mne,re,time
sys.path.insert(0,'.');sys.dont_write_bytecode=True
import mne_seeg_pipeline_volume as P
mne.set_log_level('ERROR');rng=np.random.default_rng(0)
seen=set()
for f in sorted(glob.glob(os.environ.get('RNS_CACHE_DIR','../input/cache_volume')+'/*/mne/*vol3p0mm_md2p0_skull_openmeeg*fwd.fif')):
    s=f.split('/')[-3]
    if s in seen: continue
    seen.add(s);t=time.time();fw=mne.read_forward_solution(f);G=np.asarray(fw['sol']['data'],float);rr=fw['source_rr']*1e3;n=G.shape[0]
    p=np.eye(n)-1./n;A=rng.normal(size=(n,n));C=A@A.T/n+np.eye(n)
    W,rank=P._whitener(C,p);Gw=W@G;Gw*=np.sqrt(rank/np.sum(Gw**2));U,sv,_=np.linalg.svd(Gw,full_matrices=False)
    lam=1/9;Ci=U@((1/(sv**2+lam))[:,None]*U.T);B=P._resolution_blocks(Gw,Ci);eb=[];et=[]
    pos=np.array([c['loc'][:3] for c in fw['info']['chs']])*1e3
    for i in rng.choice(len(rr),50,replace=False):
        q=rng.normal(size=3);m=Gw[:,3*i:3*i+3]@q
        o=P.inverse_estimator_maps(Gw,m,lam,('sLORETA_block','sLORETA_trace'),B=B,svd=(U,sv))
        eb.append(np.linalg.norm(rr[o['sLORETA_block'].argmax()]-rr[i]));et.append(np.linalg.norm(rr[o['sLORETA_trace'].argmax()]-rr[i]))
    print(s,G.shape,'sources',len(rr),'error mm, block: max',round(max(eb),2),'| one scalar per location: median',round(np.median(et),1),'max',round(max(et),1),'|',round(time.time()-t),'s',flush=True)
