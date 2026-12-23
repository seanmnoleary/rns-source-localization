"""White-background screenshots of threeBrain viewers in six orientations.
usage: screenshot_viewers.py OUTDIR viewer.html=PTRNS01_consensus [viewer.html=NAME ...]   (runs headless Chrome)"""
import sys,os,time,base64,io,json,tempfile
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from cdp import Chrome
import numpy as np
from PIL import Image
VIEWS=["right","left","anterior","posterior","superior","inferior"]
HOOK=b"viewerMode : HTMLWidgets.viewerMode\n    });"
SET="""(()=>{const v=window.__w.viewer,c=v.controlCenter,s=(n,x)=>{const k=c.gui?c.gui.getController(n):null;if(k&&!k.isfake)k.setValue(x)};
 v.canvas.disableSideCanvas(); for(const o of [v.canvas.compass.container,v.canvas.compass.rulerContainer]) o&&o.removeFromParent(); s('Show Panels',false);
 s('Background Color','#FFFFFF');s('Overlay Coronal',false);s('Overlay Axial',false);s('Overlay Sagittal',false);
 s('Display Coordinates','hidden');s('Show Legend',false);s('Show Time',false);
 s('Left Opacity',OP);s('Right Opacity',OP);s('Voxel Opacity',0.85);
 return c.gui.controllersRecursive?c.gui.controllersRecursive().map(k=>k._name+'='+(()=>{try{return k.getValue()}catch(e){return '?'}})()).join('; '):Object.keys(c)})()"""
ZOOM=1.3; PAD=12; WIDTH=1100
def grab(c,view):
    """six-view render of the 3D canvas only; returns image and a tkrRAS -> pixel affine"""
    r=c.js("""(async()=>{const v=window.__w.viewer.canvas,m=v.mainCamera;m.setPosition2('"""+view+"""');m.zoom="""+str(ZOOM)+""";m.updateProjectionMatrix();
      v.needsUpdate=true;await new Promise(r=>setTimeout(r,500));m.updateMatrixWorld();
      const R=v.main_renderer;R.clear();R.render(v.scene,m);const e=R.domElement,u=e.toDataURL('image/png');
      const p=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]].map(a=>{const q=new THREE.Vector3(...a).project(m);return [(q.x+1)/2*e.width,(1-q.y)/2*e.height]});
      return JSON.stringify({u:u,p:p,z:m.zoom})})()""")
    r=json.loads(r); im=Image.open(io.BytesIO(base64.b64decode(r["u"].split(",")[1]))).convert("RGBA")
    bg=Image.new("RGBA",im.size,"white"); bg.alpha_composite(im); return bg.convert("RGB"),np.array(r["p"])
def crop(im):
    a=np.asarray(im).min(axis=2)<250; y=np.where(a.any(1))[0]; x=np.where(a.any(0))[0]
    assert x[0]>2 and y[0]>2 and x[-1]<im.width-3 and y[-1]<im.height-3,"view runs off the canvas"
    return x[0]-PAD,y[0]-PAD,x[-1]+PAD+1,y[-1]+PAD+1
def load(c,path):
    t=open(path,"rb").read(); assert t.count(HOOK)==1
    f=tempfile.NamedTemporaryFile(suffix=".html",delete=False); f.write(t.replace(HOOK,HOOK+b" window.__w=widget;")); f.close()
    c.go(f.name); t0=time.time()
    while True:
        time.sleep(.4)
        try:
            if c.js("!!(window.__w&&window.__w.viewer&&window.__w.viewer.ready)"): break
        except RuntimeError: pass
        if time.time()-t0>90: raise SystemExit("viewer did not load: "+path)
    time.sleep(1); os.unlink(f.name)

if __name__=="__main__":
    out=sys.argv[1]; os.makedirs(out,exist_ok=True); c=Chrome(2400,2100)
    try:
        for a in sys.argv[2:]:
            path,name=a.rsplit("=",1); load(c,path); c.js(SET.replace("OP","0.25")); time.sleep(.5); meta={}
            for v in VIEWS:
                im,p=grab(c,v); b=crop(im); k=im.crop(b); s=WIDTH/k.width
                k.resize((WIDTH,round(k.height*s)),Image.LANCZOS).save(f"{out}/{name}_{v}.png",dpi=(400,400))
                # pixel = o + M * (x,y,z in tkrRAS mm), in the saved image
                meta[v]=dict(o=((p[0]-[b[0],b[1]])*s).tolist(),M=((p[1:]-p[0])*s).T.tolist(),px_per_mm=float(np.linalg.norm(p[1:]-p[0],axis=1).max()*s),size=[WIDTH,round(k.height*s)])
            json.dump(meta,open(f"{out}/{name}.json","w")); print(name,"ok",flush=True)
    finally: c.close()
