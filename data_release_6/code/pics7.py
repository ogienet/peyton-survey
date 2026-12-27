"""Color pictures of the finds: LOFAR's light in orange over the visible sky. The pictures of pics6.py with frames that fit the complete outlines, and one of B2 1736+37B with its far lobe."""
import os,sys,json; sys.path[:0]=[os.getcwd(),'peyton6']
import numpy as np, pics6, shapepics, wide2; from scipy import ndimage as nd; from PIL import Image
N=900; PAN={391,173,25}      # fields where the Legacy Surveys lack a color: Pan-STARRS instead
def pan(ra,dec,s):
    f=f'.cache/opt/{ra:.4f}_{dec:.4f}_{s}_{N}_cds.jpg'
    if not os.path.exists(f):
        import urllib.request, urllib.parse
        u='https://alasky.cds.unistra.fr/hips-image-services/hips2fits?'+urllib.parse.urlencode(dict(hips='CDS/P/PanSTARRS/DR1/color-i-r-g',width=N,height=N,fov=s/60,projection='TAN',coordsys='icrs',ra=ra,dec=dec,format='jpg')); open(f,'wb').write(urllib.request.urlopen(u,timeout=90).read())
    return Image.open(f).convert('RGB'),'PS1 (CDS)'
LEGACY=shapepics.sky
def b2(path):
    m=np.load('.cache/r6/b2_maps.npz'); s=26.; cx,cy=.9,-5.2; ra0,de0=264.587219,37.559399; dec=de0+cy/60; ra=ra0+cx/60/np.cos(np.radians(dec)); O,lay=shapepics.sky(ra,dec,s); O=np.asarray(O).astype(np.float32)/255; O=np.clip((O-.02)*.92,0,1)
    X,Y=m['X'],m['Y']; v=m['S60']/float(m['z60']); XX,YY=np.meshgrid(X,Y); inner=(np.abs(XX)<2.6)&(YY>-4.2)&(YY<5.0); l=m['l']; sg=1.4826*np.median(np.abs(l-np.median(l))); w=nd.gaussian_filter(inner.astype(float),3); sharp=nd.gaussian_filter(l,.7)/sg
    g=(np.arange(N)+.5)/N*s-s/2; o=np.argsort(X); cols=np.interp(-g+cx,X[o],o.astype(float)); rows=np.interp(-g+cy,Y,np.arange(len(Y))); M=np.meshgrid(rows,cols,indexing='ij'); V=nd.map_coordinates(np.nan_to_num(v),M,order=1); U=nd.map_coordinates(sharp,M,order=1); W=nd.map_coordinates(w,M,order=1)[...,None]
    R=shapepics.glow(np.clip(V-.7,0,None),1.,34.)*(1-W)+W*shapepics.glow(np.clip(U-1.,0,None),1.,300.); im=1-(1-O)*(1-.9*R); pics6.finish(im,s,path); return lay
def run(want):
    F={f['n']:f for f in json.load(open('.cache/r6/final6.json'))}; T={t['n']:t for t in pics6.tasks()}; out={}
    for n in want:
        if n==288: out[n]=(26.,b2('pics6/288.jpg')); continue
        shapepics.sky=pan if n in PAN else LEGACY
        t=dict(T[n]); f=F[n]; t['size']=round(min(max(1.45*f['size'],t['size']),34),1); t['R']+=4.; c=np.cos(np.radians(t['dec'])); out[n]=(t['size'],pics6.picture(t,f'pics6/{n}.jpg')[1])
    return out
if __name__=='__main__': print(run([int(a) for a in sys.argv[1:]]))
