"""One color picture for each of the widest glows: LOFAR's wide light in orange over the visible sky, and the entries of the web gallery."""
import sys, os, json; sys.path.insert(0,os.getcwd())
import numpy as np, pandas as pd, widelist, widelobes, shapepics, gridpic; from PIL import Image, ImageDraw, ImageFont; from scipy import ndimage as nd
N=900; SIZE={30:60,31:34,32:34,33:42,34:20,35:28,36:32,37:26}; JETS={32,33,34,35,36}
def picture(o,path):
    s=SIZE[o['no']]; ra,dec=o['ra'],o['dec']; m,d=widelobes.measure(ra,dec,o['size'],o['seeds'],join=o['join']); O,lay=shapepics.sky(ra,dec,s); O=np.asarray(O).astype(np.float32)/255; O=np.clip((O-.02)*.92,0,1)
    v=d['F']/d['sg']
    if o['no'] in JETS: b=nd.gaussian_filter(d['b'],25/d['px']/2.355); base=np.median(b[d['g']]); sb=1.48*np.median(np.abs(b[d['g']]-base)); v=np.maximum(v,np.where(nd.binary_dilation(~d['g'],iterations=1),(b-base)/sb*.8,-9))
    px=d['px']; n=v.shape[0]; g=(np.arange(N)+.5)/N*s-s/2; rows=(g*60/px)+(n-1)/2; V=nd.map_coordinates(np.nan_to_num(v),np.meshgrid(rows,rows,indexing='ij'),order=1,mode='nearest')[::-1]
    top=np.nanpercentile(d['F'][d['R']]/d['sg'],97); R=shapepics.glow(np.clip(V-.7,0,None),1.,top if o['no'] not in JETS else top*1.6); im=1-(1-O)*(1-.9*R); im=Image.fromarray((np.clip(im,0,1)*255).astype(np.uint8)); q=ImageDraw.Draw(im); bar=next(b for b in (10,5,2,1) if b<=s/4.4); w=bar/s*N; F=ImageFont.truetype(shapepics.matplotlib_font(),26); q.line([(34,N-34),(34+w,N-34)],fill=(255,255,255),width=4); q.text((34,N-74),f"{bar}\u2032",fill=(255,255,255),font=F); im.save(path,quality=82); return lay
TEXT={30:('Two lobes wider than the Moon','Two faint clouds of radio light touch each other. Together they measure 42 arcminutes, and the full Moon measures 31. The galaxy UGC 3911 lies close to the center of their light. If it made them, its jets have probably switched off.'),
31:('A dim oval','A dim oval of radio light surrounds a galaxy with a small radio core. Other telescopes give only hints of it.'),
32:('A giant S','The jets of this galaxy bend into a wide letter S with a hook at each end.'),
33:('Hidden outer lobes','The bright inner part of this radio galaxy was known. LOFAR shows faint lobes outside it, three times as long.'),
34:('Two tails that nearly close a ring','Two tails leave the galaxy on one side and curve toward each other.'),
35:('Several radio galaxies in one glow','A bright chain of radio light holds at least two galaxies with long tails, inside one wide, dim glow. We don’t know how far away they are. We first took the chain for a single giant, and our second check showed that this was wrong.'),
36:('A tail in a group of galaxies','A tail of radio light runs through the group of galaxies around IC 1259. Only its bright southern end was in older catalogs.'),
37:('A smooth oval','A dim, smooth oval of radio light beside the galaxy V Zw 87. We do not know what made it.')}
def entries():
    c=pd.read_csv('peyton3/peyton_catalog_3.csv').set_index('number'); E=[]
    for n,(t,dd) in TEXT.items():
        r=c.loc[f'Peyton-R{n}']; h=r.ra_deg/15; H=int(h); M=int((h-H)*60); S=int(round(((h-H)*60-M)*60)); 
        if S==60: S=0; M+=1
        a=abs(r.dec_deg); D=int(a); m=int(round((a-D)*60)); 
        if m==60: m=0; D+=1
        e=dict(n=n,f=f'x-{n}.jpg',t=t,d=dd,c=r.constellation,pos=f"{H:02d}h {M:02d}m {S:02d}s, {'+' if r.dec_deg>=0 else '−'}{D:02d}° {m:02d}′",g=r.evidence,by=r.seen_by,size=r['size'].replace('arcmin','arcminutes'),z=f'redshift {r.redshift:.3f}' if n!=35 else 'distance unknown',len=f'{r.size_kpc*3.26156/1000:.1f} million light-years long' if n!=35 else '')
        if isinstance(r.first_report,str): e['first']=r.first_report; e['u']=r.first_report_link
        E.append(e)
    return E
if __name__=='__main__':
    for o in widelist.WIDE: print(o['no'],picture(o,f"gallery3/img/x-{o['no']}.jpg"))
    t=open('gallery3/data3.js').read(); j=json.loads(t[t.index('{'):t.rindex('}')+1]); j['W']=entries(); j['csv']=open('peyton3/peyton_catalog_3.csv').read(); open('gallery3/data3.js','w').write('window.PEYTON3='+json.dumps(j,ensure_ascii=False)+';\n'); print(list(j),len(j['G']),len(j['S']),len(j['W'])); print(json.dumps(j['W'][0],ensure_ascii=False))
    im=Image.new('RGB',(4*380,2*380))
    for i,n in enumerate(SIZE): im.paste(Image.open(f'gallery3/img/x-{n}.jpg').resize((376,376)),((i%4)*380,(i//4)*380))
    im.save('.cache/wide/pics.jpg',quality=85)
