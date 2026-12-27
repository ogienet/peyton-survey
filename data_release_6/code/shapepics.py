"""One color picture for each odd shape: LOFAR's radio light in orange over the visible sky (Legacy Surveys, else Pan-STARRS)."""
import sys, os; sys.path.insert(0, os.getcwd())
import numpy as np, oddfig, look; from PIL import Image, ImageDraw, ImageFont; from scipy import ndimage as nd
N=900
def glow(v, sg, top):
    """radio light to color: nothing below 2 times the noise, then deep orange to pale gold"""
    x=np.clip((np.arcsinh(np.clip(v,0,None)/(2.5*sg))-np.arcsinh(.7))/(np.arcsinh(max(top,8*sg)/(2.5*sg))-np.arcsinh(.7)),0,1); k=np.array([0,.25,.55,.8,1.])
    return np.stack([np.interp(x,k,c) for c in ([0,.55,.98,1.,1.],[0,.13,.42,.72,.93],[0,.02,.05,.25,.72])],-1)
def sky(ra,dec,s):
    """the visible sky: Legacy Surveys, else the color map of Pan-STARRS as served by CDS"""
    O,lay=look.optical(ra,dec,s,N)
    if lay!='PS1': return O,lay
    f=f'.cache/opt/{ra:.4f}_{dec:.4f}_{s}_{N}_cds.jpg'
    if not os.path.exists(f):
        import urllib.request, urllib.parse
        u='https://alasky.cds.unistra.fr/hips-image-services/hips2fits?'+urllib.parse.urlencode(dict(hips='CDS/P/PanSTARRS/DR1/color-i-r-g',width=N,height=N,fov=s/60,projection='TAN',coordsys='icrs',ra=ra,dec=dec,format='jpg'))
        d=urllib.request.urlopen(u,timeout=90).read(); open(f,'wb').write(d)
    return Image.open(f).convert('RGB'),'PS1 (CDS)'
def picture(it, path):
    ra,dec,s=it['frame']; L=oddfig.radio(ra,dec,s); O,lay=sky(ra,dec,s); O=np.asarray(O).astype(np.float32)/255; O=np.clip((O-.02)*.92,0,1)
    q=np.nanpercentile(L,[16,50]); sg=max(q[1]-q[0],.05); v=np.nan_to_num(L-q[1]); v=nd.gaussian_filter(v,.6); top=np.nanpercentile(v,99.5); z=N/v.shape[0]; g=(np.arange(N)+.5)/z-.5; V=nd.map_coordinates(v,np.meshgrid(g,g,indexing='ij'),order=3,mode='nearest')[::-1]
    R=glow(V,sg,top); im=1-(1-O)*(1-.92*R); im=Image.fromarray((np.clip(im,0,1)*255).astype(np.uint8)); d=ImageDraw.Draw(im)
    bar=next(b for b in (10,5,2,1,.5) if b<=s/4.4); px=bar/s*N; F=ImageFont.truetype(matplotlib_font(),26); d.line([(34,N-34),(34+px,N-34)],fill=(255,255,255),width=4); d.text((34,N-74),f"{bar}\u2032" if bar>=1 else "30\u2033",fill=(255,255,255),font=F)
    im.save(path,quality=82); return lay,round(float(sg),3),round(float(top),2)
def matplotlib_font():
    import matplotlib; return os.path.join(matplotlib.get_data_path(),'fonts/ttf/DejaVuSans.ttf')
