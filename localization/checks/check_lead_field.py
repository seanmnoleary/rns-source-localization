# Lead field used in the pipeline (OpenMEEG, ico 3) against the exact solution for a three-layer sphere. Run from localization/: python checks/check_lead_field.py
import sys,numpy as np,mne
sys.path.insert(0,'.');sys.dont_write_bytecode=True
import mne_seeg_pipeline_volume as P,openmeeg as om
from mne.surface import _get_ico_surface
from scipy.special import eval_legendre
R=np.array([.070,.076,.082]);s=np.array([.3,.006,.3]);N=200
def ana(r0,q,pts):   # radial dipole on +z at r0, potential at interior points; expansion scaled by R1
    a=R/R[0];x0=r0/R[0];r=np.linalg.norm(pts,axis=1);ct=pts[:,2]/r;V=np.zeros(len(pts))
    for n in range(1,N):
        S=q*n*x0**(n-1)/(4*np.pi*s[0]*R[0]**2)
        # unknown A | B,C | D,E ; region k: X x^n + Y x^-(n+1)
        M=np.zeros((5,5));b=np.zeros(5)
        # scale growing terms by outer radius
        u=lambda x,k:(x/a[min(k,2)])**n; du=lambda x,k:n*(x/a[min(k,2)])**n/x
        w=lambda x,k:(a[k-1]/x)**(n+1) if k else x**-(n+1.); dw=lambda x,k:-(n+1)*w(x,k)/x
        M[0]=[u(a[0],0),-u(a[0],1),-w(a[0],1),0,0];b[0]=-S*a[0]**-(n+1.)
        M[1]=[s[0]*du(a[0],0),-s[1]*du(a[0],1),-s[1]*dw(a[0],1),0,0];b[1]=s[0]*S*(n+1)*a[0]**-(n+2.)
        M[2]=[0,u(a[1],1),w(a[1],1),-u(a[1],2),-w(a[1],2)]
        M[3]=[0,s[1]*du(a[1],1),s[1]*dw(a[1],1),-s[2]*du(a[1],2),-s[2]*dw(a[1],2)]
        M[4]=[0,0,0,du(a[2],2),dw(a[2],2)]
        A=np.linalg.solve(M,b)[0];V+=A*(r/R[0])**n*eval_legendre(n,ct)
    d=pts-np.array([0,0,r0]);return V+q*d[:,2]/(4*np.pi*s[0]*np.linalg.norm(d,axis=1)**3)
rng=np.random.default_rng(0);p=rng.normal(size=(150,3));p/=np.linalg.norm(p,axis=1)[:,None];p*=(rng.uniform(.01,.064,150))[:,None]
for ico in (3,):
    g=_get_ico_surface(ico);v=g['rr'];t=np.asarray(g['tris'],np.int64);ms=[]
    for rad in R:
        tt=t if P._signed_volume(v*rad,t)<0 else t[:,[0,2,1]];ms.append((np.ascontiguousarray(v*rad),np.ascontiguousarray(tt)))
    geom=om.make_nested_geometry(ms,list(s));nv=sum(len(m[0]) for m in ms)
    for r0 in (.02,.045,.06):
        G=P._openmeeg_internal_gain(None,None,ico,s,np.array([[0,0,r0]]),p,geom=geom,n_verts=nv)[:,2];V=ana(r0,1.,p)
        G=G-G.mean();V=V-V.mean();inf=(p-[0,0,r0])[:,2]/(4*np.pi*.3*np.linalg.norm(p-[0,0,r0],axis=1)**3);inf-=inf.mean()
        print('mesh',ico,'vertices',nv,'dipole at',int(r0*1e3),'mm: relative error %.2f%%'%(100*np.linalg.norm(G-V)/np.linalg.norm(V)),'correlation %.5f'%np.corrcoef(G,V)[0,1],'| infinite medium error %.0f%%'%(100*np.linalg.norm(inf-V)/np.linalg.norm(V)),flush=True)
