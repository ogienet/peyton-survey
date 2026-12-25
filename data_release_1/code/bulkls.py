import sys,re,urllib.parse,time,concurrent.futures as cf; sys.path.insert(0,'../lib')
from pslib import get
H='https://gaia-dr4.eu-1.cdn77-storage.com/'
def page(p,tok=None,delim=None):
    u=H+'?list-type=2&max-keys=1000&prefix='+urllib.parse.quote(p)+(('&delimiter='+delim) if delim else '')+('&continuation-token='+urllib.parse.quote(tok,safe='') if tok else '')
    x=get(u,timeout=90).decode(); m=re.search(r'<NextContinuationToken>([^<]+)<',x)
    return [q for q in re.findall(r'<Prefix>([^<]*)</Prefix>',x) if q!=p],[(k,int(s)) for k,s in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',x)],m.group(1) if m else None
R='Gaia/gdr4/Photometry/EpochPhotometry/data/'
P,K,t=page(R,delim='/'); 
while t: a,b,t=page(R,t,'/'); P+=a; K+=b
print(len(P),P[:3],P[-3:],len(K))
def allk(p):
    out=[];t=None
    while True:
        _,k,t=page(p,t); out+=k
        if not t: return out
t0=time.time()
with cf.ThreadPoolExecutor(12) as ex: L=[k for l in ex.map(allk,P) for k in l]
open('epoch_files.txt','w').write('\n'.join(f'{k[len(R):]} {s}' for k,s in L)); print(len(L),'files',round(sum(s for _,s in L)/1e12,2),'TB',round(time.time()-t0),'s'); print(L[0],L[1],L[-1])
