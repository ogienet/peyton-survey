import urllib.request, urllib.parse, time, re, io, csv
B='https://gea.esac.esa.int/tap-server/tap/'
UA={'User-Agent':'PeytonSurvey/0.1 (research; CONTACT_EMAIL)'}
def _o(u,data=None,timeout=120):
    return urllib.request.urlopen(urllib.request.Request(u,data=data,headers=UA),timeout=timeout)
def sync(q,tries=6,timeout=180,fmt='csv'):
    d=urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':fmt,'QUERY':q}).encode()
    for i in range(tries):
        try: return _o(B+'sync',d,timeout).read().decode()
        except urllib.error.HTTPError as e:
            b=e.read().decode(errors='replace')
            if e.code in (500,502,503,504) and i<tries-1 and 'ParseException' not in b and 'annot' not in b[:3000]: time.sleep(4+6*i); continue
            m=re.search(r'message\W+([^<\n]+)',b); raise RuntimeError(f'{e.code} '+re.sub(r'<[^>]+>',' ',b)[:900])
        except Exception as e:
            if i==tries-1: raise
            time.sleep(5)
def asyncq(q,maxwait=3600,poll=5,quiet=False):
    d=urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','PHASE':'RUN','QUERY':q}).encode()
    for i in range(8):
        try: r=_o(B+'async',d); break
        except urllib.error.HTTPError as e:
            b=e.read().decode(errors='replace')
            if e.code==503 and i<7: time.sleep(5+5*i); continue
            raise RuntimeError(f'{e.code} '+re.sub(r'<[^>]+>',' ',b)[:900])
    loc=r.geturl(); t=time.time()
    while time.time()-t<maxwait:
        try: ph=_o(loc+'/phase').read().decode().strip()
        except Exception: ph='?'
        if ph=='COMPLETED': break
        if ph in('ERROR','ABORTED'): raise RuntimeError(re.sub(r'<[^>]+>',' ',_o(loc+'/error').read().decode())[:900])
        time.sleep(poll)
    else: raise TimeoutError(loc)
    if not quiet: print('job',loc.split('/')[-1],round(time.time()-t),'s')
    for i in range(5):
        try: return _o(loc+'/results/result',timeout=600).read().decode()
        except Exception as e: time.sleep(5)
    raise RuntimeError('no result')
def rows(txt): return list(csv.DictReader(io.StringIO(txt)))
