"""One color picture for each find of the next radio round: LOFAR's light in orange over the visible sky. Wide glows from the 20 arcsecond map without unrelated compact sources, smoothed to 60 arcseconds; odd shapes from the 20 arcsecond map as it is."""
import os,sys,json; sys.path.insert(0,os.getcwd())
import numpy as np, wide2, shapepics; from PIL import Image, ImageDraw, ImageFont; from scipy import ndimage as nd
N=900
def tasks():
    A={t['n']:t for t in json.load(open('.cache/r4/list.json'))+json.load(open('.cache/r4/six.json'))}; W={t['n']:t for t in json.load(open('.cache/r5/tasks_wide.json'))}; M={a['n']:a for a in json.load(open('.cache/r5/master0.json'))}; out=[]
    for n,a in M.items():
        t=A[n]; s=a['las']*(1.55 if a['kind']=='wide' else 1.45); size=round(max(s,2*t['R']*(.95 if a['kind']=='wide' else .9)),1); out.append(dict(n=n,kind=a['kind'],ra=t['ra'],dec=t['dec'],R=W.get(n,t)['R'],own=W.get(n,{}).get('own') or ([t['host'][:2]] if t.get('host') else []),seeds=t.get('seeds') or [],size=min(size,34)))
    return out
def wide(t,path):
    m,(l,S,z,fp,mask,X,Y)=wide2.wide(t['ra'],t['dec'],t['R'],[tuple(q) for q in t['own']],seeds=[tuple(q) for q in t['seeds']]); s=t['size']; O,lay=shapepics.sky(t['ra'],t['dec'],s); O=np.asarray(O).astype(np.float32)/255; O=np.clip((O-.02)*.92,0,1)
    v=S/z; px=abs(X[0,1]-X[0,0]); n=v.shape[0]; g=(np.arange(N)+.5)/N*s-s/2; east=X[0,0]>X[0,-1]; col=((-g if east else g)*(-1 if not east else 1)); rows=np.interp(-g[::-1][::-1],Y[:,0],np.arange(n)); cols=np.interp(-g if True else g,X[0] if X[0,0]<X[0,-1] else X[0][::-1],np.arange(n)); cols=cols if X[0,0]<X[0,-1] else n-1-cols
    V=nd.map_coordinates(np.nan_to_num(v),np.meshgrid(rows,cols,indexing='ij'),order=1,mode='nearest'); top=np.nanpercentile(v[fp],97) if fp.any() else 8
    R=shapepics.glow(np.clip(V-.7,0,None),1.,max(1.5*top,9)); im=1-(1-O)*(1-.88*R); return finish(im,s,path),lay
def finish(im,s,path):
    im=Image.fromarray((np.clip(im,0,1)*255).astype(np.uint8)); q=ImageDraw.Draw(im); bar=next(b for b in (10,5,2,1) if b<=s/4.4); w=bar/s*N; F=ImageFont.truetype(shapepics.matplotlib_font(),26); q.line([(34,N-34),(34+w,N-34)],fill=(255,255,255),width=4); q.text((34,N-74),f"{bar}\u2032",fill=(255,255,255),font=F); im.save(path,quality=82); return path
def picture(t,path):
    if t['kind']=='wide': return wide(t,path)
    return shapepics.picture(dict(frame=(t['ra'],t['dec'],t['size'])),path)
if __name__=='__main__':
    os.makedirs('pics6',exist_ok=True); T=tasks(); want=[int(a) for a in sys.argv[1:]]
    for t in T:
        if want and t['n'] not in want: continue
        try: print(t['n'],t['kind'],t['size'],picture(t,f"pics6/{t['n']}.jpg"),flush=True)
        except Exception as e: import traceback; print(t['n'],'FAILED',traceback.format_exc()[-300:],flush=True)
