import requests,time,re
UA={'User-Agent': 'PeytonSurvey/0.1 (research; CONTACT_EMAIL)'}
def votable(df,cols):
    s='<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="up">'
    for c in cols: s+=f'<FIELD name="{c}" datatype="{"char" if df[c].dtype.kind=="O" or df[c].dtype.kind=="U" or str(df[c].dtype).startswith("str") else ("long" if df[c].dtype.kind=="i" else "double")}"'+(' arraysize="*"' if (df[c].dtype.kind=="O" or df[c].dtype.kind=="U" or str(df[c].dtype).startswith("str")) else '')+'/>'
    s+='<DATA><TABLEDATA>'+''.join('<TR>'+''.join(f'<TD>{str(v).replace("&","&amp;").replace("<","&lt;")}</TD>' for v in r)+'</TR>' for r in df[list(cols)].itertuples(index=False))+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
    return s.encode()
def tap_up(q,df,cols,name='up',base='https://gea.esac.esa.int/tap-server/tap/',maxwait=3000):
    fs={'t1':('t1.vot',votable(df,cols),'application/x-votable+xml')}
    d={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','PHASE':'RUN','QUERY':q,'UPLOAD':f'{name},param:t1'}
    for i in range(8):
        r=requests.post(base+'async',data=d,files=fs,headers=UA,timeout=180,allow_redirects=False)
        if r.status_code in (303,302,200): break
        if r.status_code in(503,500,502): time.sleep(5+4*i); continue
        raise RuntimeError(f'{r.status_code} '+re.sub(r'<[^>]+>',' ',r.text)[-600:])
    loc=r.headers['Location']; t=time.time()
    while time.time()-t<maxwait:
        try: ph=requests.get(loc+'/phase',headers=UA,timeout=60).text.strip()
        except Exception: ph='?'
        if ph=='COMPLETED': return requests.get(loc+'/results/result',headers=UA,timeout=900).text
        if ph in('ERROR','ABORTED'): raise RuntimeError(re.sub(r'<[^>]+>',' ',requests.get(loc+'/error',headers=UA).text)[-700:])
        time.sleep(6)
    raise TimeoutError(loc)
