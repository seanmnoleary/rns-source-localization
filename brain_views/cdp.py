"""Minimal headless-Chrome driver (own temporary profile, separate from the everyday Chrome)."""
import subprocess, tempfile, json, time, base64, urllib.request, websocket, shutil, os
CH="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
class Chrome:
    def __init__(s, w=1600, h=1600):
        s.d=tempfile.mkdtemp(prefix="tbshot_")
        s.p=subprocess.Popen([CH,"--headless=new","--remote-debugging-port=0","--remote-allow-origins=*","--user-data-dir="+s.d,
            "--no-first-run","--allow-file-access-from-files","--hide-scrollbars",f"--window-size={w},{h}","about:blank"],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        f=s.d+"/DevToolsActivePort"
        while not os.path.exists(f) or not open(f).read().strip(): time.sleep(.1)
        port=open(f).read().split()[0]
        t=[x for x in json.load(urllib.request.urlopen(f"http://127.0.0.1:{port}/json")) if x["type"]=="page"][0]
        s.ws=websocket.create_connection(t["webSocketDebuggerUrl"],timeout=120,max_size=None) if False else websocket.create_connection(t["webSocketDebuggerUrl"],timeout=120)
        s.n=0; s.cmd("Page.enable"); s.cmd("Emulation.setDeviceMetricsOverride",width=w,height=h,deviceScaleFactor=1,mobile=False)
    def cmd(s,m,**k):
        s.n+=1; s.ws.send(json.dumps(dict(id=s.n,method=m,params=k)))
        while True:
            r=json.loads(s.ws.recv())
            if r.get("id")==s.n:
                if "error" in r: raise RuntimeError(r["error"])
                return r["result"]
    def js(s,e):
        r=s.cmd("Runtime.evaluate",expression=e,awaitPromise=True,returnByValue=True)
        if "exceptionDetails" in r: raise RuntimeError(json.dumps(r["exceptionDetails"])[:800])
        return r["result"].get("value")
    def go(s,path): s.cmd("Page.navigate",url="file://"+urllib.request.quote(path))
    def shot(s,f): open(f,"wb").write(base64.b64decode(s.cmd("Page.captureScreenshot",format="png")["data"]))
    def close(s): s.p.terminate(); s.p.wait(); shutil.rmtree(s.d,ignore_errors=True)
