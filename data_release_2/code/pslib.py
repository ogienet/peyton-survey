# Peyton Survey shared helpers: polite, retrying HTTP and S3 access
import requests, threading, time, re, json, urllib.parse, concurrent.futures as cf, os, io, csv
UA={'User-Agent':'PeytonSurvey/0.1 (research; CONTACT_EMAIL)'}
_l=threading.local()
def ses():
    if not hasattr(_l,'s'):
        _l.s=requests.Session(); _l.s.headers.update(UA)
        a=requests.adapters.HTTPAdapter(pool_connections=8,pool_maxsize=8,max_retries=0); _l.s.mount('https://',a)
    return _l.s
def get(u,timeout=60,rng=None,tries=5,params=None):
    for i in range(tries):
        try:
            r=ses().get(u,timeout=timeout,headers={'Range':'bytes=%d-%d'%rng} if rng else None,params=params)
            if r.status_code in (200,206): return r.content
            if r.status_code in (404,400,403): raise FileNotFoundError(f'{r.status_code} {u[:200]} {r.text[:200]}')
        except FileNotFoundError: raise
        except Exception as e: err=e
        else: err=RuntimeError(r.status_code)
        time.sleep(1.5*(i+1)**1.5)
    raise RuntimeError(f'gave up {u[:160]}: {err}')
def getj(u,**k): return json.loads(get(u,**k))
def post(u,data,timeout=300,tries=5):
    for i in range(tries):
        try:
            r=ses().post(u,data=data,timeout=timeout)
            if r.status_code==200: return r.content
            if r.status_code in (400,404,403): raise FileNotFoundError(f'{r.status_code} '+re.sub(r'<[^>]+>',' ',r.text)[:700])
            err=RuntimeError(f'{r.status_code}')
        except FileNotFoundError: raise
        except Exception as e: err=e
        time.sleep(3+4*i)
    raise RuntimeError(f'gave up {u[:120]}: {err}')
def s3list(bucket,prefix='',delim=None,maxpages=10**6):
    P=[];K=[];tok=None
    for _ in range(maxpages):
        u=f'https://{bucket}.s3.amazonaws.com/?list-type=2&max-keys=1000&prefix={urllib.parse.quote(prefix)}'+(f'&delimiter={delim}' if delim else '')+(f'&continuation-token={urllib.parse.quote(tok,safe="")}' if tok else '')
        x=get(u).decode()
        P+=[p for p in re.findall(r'<Prefix>([^<]*)</Prefix>',x) if p!=prefix]
        K+=[(k,int(s)) for k,s in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',x)]
        m=re.search(r'<NextContinuationToken>([^<]+)<',x)
        if not m: return P,K,True
        tok=m.group(1)
    return P,K,False
def s3get(bucket,key,rng=None,timeout=300): return get(f'https://{bucket}.s3.amazonaws.com/{urllib.parse.quote(key)}',rng=rng,timeout=timeout)
def tap(base,q,timeout=600,fmt='csv',lang='ADQL'):
    return post(base.rstrip('/')+'/sync',{'REQUEST':'doQuery','LANG':lang,'FORMAT':fmt,'QUERY':q},timeout=timeout).decode()
def rows(t): return list(csv.DictReader(io.StringIO(t)))
def pmap(f,it,n=8):
    with cf.ThreadPoolExecutor(n) as ex: return list(ex.map(f,it))
