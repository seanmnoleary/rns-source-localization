"""Six-view screenshots of every map with the structures the maps can lie in: the pial mesh of the viewers, plus the
cerebellum and brainstem (FreeSurfer wmparc stored in the viewer) and an outline of the source volume (all points of the
3 mm source grid, i.e. the grey background of the 2D figures). Contacts, maps and colours are those of the viewers.
usage: views_with_source_volume.py [PTRNS01 ...]   (headless Chrome; run ../localization/three_brain_run.R first)"""
import sys,os,glob,json,base64,gzip,re,io,tempfile,importlib,time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
V=importlib.import_module("screenshot_viewers"); from cdp import Chrome
import numpy as np, nibabel as nib, mne
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
IN=os.environ.get("RNS_INPUT_DIR",os.path.join(H,"..","input")); E=lambda k,d:os.environ.get(k,os.path.join(IN,d))
MAPS=E("RNS_SOURCE_MAPS_DIR","source_localization"); UPD=E("RNS_MAPS_UPDATE_DIR","source_maps_update"); CACHE=E("RNS_CACHE_DIR","cache_volume")
OUT=E("RNS_VIEWS_DIR","views_with_source_volume"); os.makedirs(OUT,exist_ok=True)
b64=lambda a:base64.b64encode(a.tobytes()).decode()
GZ="""const gz=async a=>{const s=new Blob([a]).stream().pipeThrough(new CompressionStream('gzip'));const u=new Uint8Array(await new Response(s).arrayBuffer());let r='';for(let i=0;i<u.length;i+=32768)r+=String.fromCharCode.apply(null,u.subarray(i,i+32768));return btoa(r)};"""

def keys(path):
    """same colour keys as prepare_overlay_nifti(threshold=0.9, quantile): 1..255 from the 90th percentile to the maximum"""
    n=nib.load(path); a=np.nan_to_num(np.asarray(n.dataobj,float),posinf=0,neginf=0); nz=a[a>0]; t=np.quantile(nz,.9); hi=nz.max()
    k=np.round(np.clip((a-t)/(hi-t),0,1)*255); k[a<=t]=0; k[(a>t)&(k<1)]=1
    h=nib.Nifti1Image(k.astype(np.int32),n.affine,n.header); h.header.set_data_dtype(np.int32); h.header.set_slope_inter(1,0); return gzip.compress(h.to_bytes())
def swap(html,path,tag):
    """the viewer with its map replaced by the one at `path`"""
    g=keys(path); m=re.search(rb"<script[^>]*"+tag+rb"_keys\.nii\.gz'[^>]*>\s*([A-Za-z0-9+/=\s]+)</script>",html); assert m,tag
    s=m.group(0); new=re.sub(rb"data-size='\d+'",b"data-size='%d'"%len(g),s); new=re.sub(rb"data-parition-size='\d+'",b"data-parition-size='%d'"%len(g),new)
    new=new.replace(m.group(1),base64.b64encode(g)); return html.replace(s,new)

def source_mesh(p):
    f=glob.glob(f"{CACHE}/{p}/mne/{p}_vol3p0mm_md2p0_skull-src.fif"); s=mne.read_source_spaces(f[0],verbose="ERROR")[0]
    g=s["rr"][s["vertno"]]*1000; lo=g.min(0)-9; n=np.ceil((g.max(0)+9-lo)/1.5).astype(int); ax=[lo[i]+1.5*np.arange(n[i]) for i in range(3)]
    d=cKDTree(g).query(np.stack(np.meshgrid(*ax,indexing="ij"),-1).reshape(-1,3),workers=2)[0].reshape(n)
    v,f,_,_=marching_cubes(gaussian_filter(d,2.2),2.9); return v*1.5+lo,f
def hindbrain_mesh(c):
    q=json.loads(c.js("(async()=>{"+GZ+"""let x;window.__w.viewer.canvas.scene.traverse(o=>{if(/^mesh_datacube_Atlas - wmparc/.test(o.name))x=o.userData.instance});
      return JSON.stringify({d:await gz(new Uint16Array(x.voxelData)),s:[x.modelShape.x,x.modelShape.y,x.modelShape.z],T:x._transform.elements,B:x.model2vox.elements})})()"""))
    a=np.frombuffer(gzip.decompress(base64.b64decode(q["d"])),"u2").reshape([int(i) for i in q["s"]],order="F")
    A=np.reshape(q["T"],(4,4)).T@np.linalg.inv(np.reshape(q["B"],(4,4)).T)
    v,f,_,_=marching_cubes(gaussian_filter(np.isin(a,[7,8,46,47,15,16]).astype("f4"),.9),.5,step_size=2); return (np.c_[v,np.ones(len(v))]@A.T)[:,:3],f
ADD="""(()=>{const v=window.__w.viewer.canvas,dec=(s,T)=>{const b=atob(s),u=new Uint8Array(b.length);for(let i=0;i<b.length;i++)u[i]=b.charCodeAt(i);return new T(u.buffer)};
 for(const [n,p,f,col,edge,face,pw] of %s){const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(dec(p,Float32Array),3));g.setIndex(new THREE.BufferAttribute(dec(f,Uint32Array),1));g.computeVertexNormals();
  const m=new THREE.ShaderMaterial({transparent:true,depthWrite:false,side:THREE.DoubleSide,uniforms:{c:{value:new THREE.Color(col)}},
   vertexShader:'varying vec3 n;void main(){n=normalize(normalMatrix*normal);gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.);}',
   fragmentShader:`varying vec3 n;uniform vec3 c;void main(){float e=pow(1.-abs(normalize(n).z),${pw.toFixed(1)});gl_FragColor=vec4(c,${face.toFixed(3)}+${edge.toFixed(3)}*e);}`});
  const o=new THREE.Mesh(g,m);o.name=n;o.renderOrder=-10;o.layers.enableAll();v.scene.add(o)}return Object.keys(THREE).length})()"""
def views(c,html,name,meshes):
    f=tempfile.NamedTemporaryFile(suffix=".html",delete=False); f.write(html); f.close(); V.load(c,f.name); os.unlink(f.name)
    # the viewers already hold these surfaces: take them out so they are not drawn twice
    c.js("(()=>{const s=window.__w.viewer.canvas.scene,k=[];s.traverse(x=>{if(/^context_/.test(x.name))k.push(x)});k.forEach(x=>x.removeFromParent())})()")
    c.js(V.SET.replace("OP","0.25")); time.sleep(.5)
    if meshes is None: meshes=[("cerebellum and brainstem",*hindbrain_mesh(c),"#8c8c8c",.26,.05,1.5)]+[("source volume",*source_mesh(name[:7]),"#5f7fa0",.42,.012,3.5)]
    c.js(ADD%json.dumps([[n,b64(np.asarray(v,"f4")),b64(np.asarray(t,"u4")),*r] for n,v,t,*r in meshes])); meta={}
    for w in V.VIEWS:
        im,p=V.grab(c,w); b=V.crop(im); k=im.crop(b); s=V.WIDTH/k.width; k.resize((V.WIDTH,round(k.height*s)),Image.LANCZOS).save(f"{OUT}/{name}_{w}.png",dpi=(400,400))
        meta[w]=dict(o=((p[0]-[b[0],b[1]])*s).tolist(),M=((p[1:]-p[0])*s).T.tolist(),px_per_mm=float(np.linalg.norm(p[1:]-p[0],axis=1).max()*s),size=[V.WIDTH,round(k.height*s)])
    json.dump(meta,open(f"{OUT}/{name}.json","w")); print(name,"ok",flush=True); return meshes

if __name__=="__main__":
    pats=sys.argv[1:] or sorted(os.path.basename(d) for d in glob.glob(f"{MAPS}/PTRNS*") if os.path.isdir(d)); c=Chrome(2400,2100)
    try:
        for p in pats:
            upd=os.path.isdir(f"{UPD}/{p}"); m=None; h=open(f"{MAPS}/{p}/threebrain/{p}_consensus_viewer.html","rb").read()
            if upd: h=swap(h,f"{UPD}/{p}/ALL_SEIZURES_VOLUME/{p}_ALLSZ_consensus_magnitude_min.nii.gz",b"Consensus")
            m=views(c,h,f"{p}_consensus",m)
            for f in sorted(glob.glob(f"{MAPS}/{p}/threebrain/{p}_sz*_FULL_viewer.html")):
                z=re.search(r"_(sz\d+)_",f).group(1); h=open(f,"rb").read()
                if upd: h=swap(h,f"{UPD}/{p}/{z}/FULL_VOLUME/{p}_{z}__FULL__VOLUME_source_map.nii.gz",z.encode())
                views(c,h,f"{p}_{z}",m)
    finally: c.close()
