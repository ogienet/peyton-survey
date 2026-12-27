"""Reads the text of arXiv papers on radio galaxies, giants, relics and LoTSS (their TeX files with all tables where there are any, else the PDF) and looks for the places and names of our radio finds in them."""
import urllib.request,urllib.parse,re,time,json,os,gzip,tarfile,io,csv,sys
import numpy as np
D='.cache/r6/scan'; os.makedirs(D,exist_ok=True)
Q=['ti:"giant radio"','abs:"giant radio galaxies"','abs:"giant radio galaxy"','abs:"giant radio source"','abs:"giant radio sources"','abs:"double-double radio"','abs:"remnant radio"','abs:"dying radio"','abs:"restarted radio"','abs:"restarting radio"','abs:"episodic" AND abs:"radio galaxy"','abs:"radio relic" AND abs:LOFAR','abs:"radio relics" AND abs:LOFAR','abs:"radio phoenix"','abs:"radio halo" AND abs:LOFAR','abs:"diffuse radio emission" AND abs:LOFAR','abs:"diffuse radio" AND abs:"galaxy groups"','abs:"bent-tail"','abs:"bent radio"','abs:"wide-angle tail"','abs:"wide-angle-tail"','abs:"narrow-angle tail"','abs:"head-tail"','abs:"tailed radio"','abs:"odd radio circle"','abs:"odd radio circles"','abs:"X-shaped radio"','abs:"winged radio"','abs:"S-shaped" AND abs:"radio galaxies"','abs:"LoTSS"','abs:"LOFAR Two-metre"','abs:"LOFAR" AND abs:"radio galaxies"','abs:"LOFAR" AND abs:"radio galaxy"','abs:"LOFAR" AND abs:"galaxy clusters"','abs:"ultra-steep spectrum" AND abs:radio','abs:"fossil plasma"','abs:"re-energized" AND abs:radio','abs:"Radio Galaxy Zoo"','abs:"RAD@home"','abs:"B2 radio galaxies"','abs:"FR I radio galaxies" AND abs:VLA','abs:"NVSS" AND abs:"radio galaxies"','abs:"TGSS" AND abs:"radio galaxies"','abs:"low-frequency" AND abs:"radio galaxies" AND abs:lobes','abs:"BL Lac" AND abs:"extended radio"']
def ids():
    p=D+'/ids.json'
    if os.path.exists(p): return json.load(open(p))
    I={}
    for q in Q:
        for s in (0,100,200):
            u='https://export.arxiv.org/api/query?'+urllib.parse.urlencode(dict(search_query=q,start=s,max_results=100,sortBy='submittedDate',sortOrder='descending'))
            for k in range(4):
                try: t=urllib.request.urlopen(u,timeout=60).read().decode(); break
                except Exception: t=''; time.sleep(6)
            E=re.findall(r'<entry>.*?<id>http://arxiv.org/abs/([^<]+)</id>.*?<published>([^<]+)</published>.*?<title>(.*?)</title>',t,re.S)
            for a,d,b in E: I.setdefault(re.sub(r'v\d+$','',a),[d[:10],re.sub(r'\s+',' ',b)])
            time.sleep(3)
            if len(E)<100: break
    json.dump(I,open(p,'w')); return I
def fetch(i):
    p=f"{D}/{i.replace('/','_')}.txt.gz"
    if os.path.exists(p): return gzip.open(p,'rt',encoding='utf-8',errors='replace').read()
    t=''; kind=''
    for u in (f'https://export.arxiv.org/e-print/{i}',f'https://export.arxiv.org/pdf/{i}'):
        try:
            r=urllib.request.urlopen(u,timeout=90); b=r.read(26_000_000); time.sleep(3)
            if len(b)>=26_000_000: continue
            if b[:2]==b'\x1f\x8b': b=gzip.decompress(b)
            if b[:4]==b'%PDF':
                import pypdfium2 as P; d=P.PdfDocument(b); t='\n'.join(d[k].get_textpage().get_text_range() for k in range(len(d))); kind='pdf'
            elif b[257:262]==b'ustar':
                T=tarfile.open(fileobj=io.BytesIO(b)); t='\n'.join(T.extractfile(m).read().decode('utf-8','replace') for m in T if m.isfile() and m.name.lower().endswith(('.tex','.txt','.csv','.dat','.tab','.tbl','.tsv','.mrt','.ltx'))); kind='tex'
            else: t=b.decode('utf-8','replace'); kind='tex'
            if len(t)>2000: break
        except Exception as e: time.sleep(4)
    with gzip.open(p,'wt',encoding='utf-8') as h: h.write('KIND '+kind+'\n'+t)
    return 'KIND '+kind+'\n'+t
S=lambda s:-1 if s in ('-','\u2212','\u2013') else 1
def pos(t):
    for m in re.finditer(r'(?<!\d)(\d{2})(\d{2})(\d{2}(?:\.\d+)?)\s*(?:\$|\\,|~|\{|\}|\\text|\\mathrm)*\s*([+\-\u2212\u2013])\s*(?:\$|\{|\})*\s*(\d{2})(\d{2})(\d{2}(?:\.\d+)?)?(?!\d)',t):
        h,a,s,g,d,b,c=m.groups()
        if int(h)<24 and int(a)<60 and int(d)<90 and int(b)<60: yield (int(h)+int(a)/60+float(s)/3600)*15,S(g)*(int(d)+int(b)/60+float(c or 0)/3600),m.start(),0
    for m in re.finditer(r'(?<!\d)(\d{2})(\d{2})(\d{2})(\d{1,2})\s*(?:\$|\{|\})*\s*([+\-\u2212\u2013])\s*(?:\$|\{|\})*\s*(\d{2})(\d{2})(\d{2})(\d?)(?!\d)',t):
        h,a,s,x,g,d,b,c,_=m.groups()
        if int(h)<24 and int(a)<60 and int(s)<60 and int(d)<90 and int(b)<60: yield (int(h)+int(a)/60+(int(s)+int(x)/10**len(x))/3600)*15,S(g)*(int(d)+int(b)/60+int(c)/3600),m.start(),0
    for m in re.finditer(r'J\s?(\d{2})(\d{2})(?:\.(\d))?\s*(?:\$|\\,|~|\{|\})*\s*([+\-\u2212\u2013])\s*(?:\$|\{|\})*\s*(\d{2})(\d{2})(?!\d)',t):
        h,a,x,g,d,b=m.groups()
        if int(h)<24 and int(a)<60 and int(d)<90 and int(b)<60: yield (int(h)+(int(a)+(float('0.'+x) if x else .5))/60)*15,S(g)*(int(d)+(int(b)+.5)/60),m.start(),1
    for m in re.finditer(r'(?<![\d.])(\d{1,3}\.\d{2,})(?:\s|&|,|;|\$|\\,|~|\()*([+\-\u2212\u2013]?)\s*(\d{1,2}\.\d{2,})(?!\d)',t):
        a,g,d=m.groups()
        if float(a)<360 and float(d)<90: yield float(a),S(g)*float(d),m.start(),0
    n=re.sub(r"\\(?:text|mathrm|rm|textrm|hbox|fh|fm|fs|fd|farcm|farcs|arcmin|arcsec|circ|deg|degr|prime|,|;|!|:)|[\^${}~&'\"]|(?<=\d)[hmsd](?=[\s\d{}^$:.])|\u00b0|\u2032|\u2033",lambda q:' '*len(q.group(0)),t)
    for m in re.finditer(r'(?<![\d.])(\d{1,2})[:\s]+(\d{2})[:\s]+(\d{2}(?:\s?\.\s?\d+)?)[\s,;|]+([+\-\u2212\u2013]?)\s*(\d{1,2})[:\s]+(\d{2})[:\s]+(\d{2}(?:\s?\.\s?\d+)?)',n):
        h,a,s,g,d,b,c=m.groups(); s=s.replace(' ',''); c=c.replace(' ','')
        if int(h)<24 and int(a)<60 and float(s)<60 and int(d)<90 and int(b)<60: yield (int(h)+int(a)/60+float(s)/3600)*15,S(g)*(int(d)+int(b)/60+float(c)/3600),m.start(),0
def targets():
    T=[]; N={}
    for f in json.load(open('.cache/r6/final6.json')):
        for q in [f['mid']]+([f['home']] if f['home'] else []): T.append((f['no'],q[0],q[1],min(max(f['size']/2,2.5),12)))
        N[f['no']]=f['obj']
    for r in csv.DictReader(open('peyton3/peyton_catalog_3.csv',encoding='utf-8')):
        m=re.match(r'([\d.]+)',r['size'])
        if 'degree' in r['size'] or not m: continue
        T.append((r['number'],float(r['ra_deg']),float(r['dec_deg']),min(max(float(m.group(1))/2,2.5),12))); N[r['number']]=r['object']
    P=[]
    for k,v in N.items():
        for q in re.split(r' and |, |; ',v):
            m=re.match(r'^(NGC|UGC|IC|CGCG|VII Zw|V Zw|I Zw|B2|4C|3C|MCG|Abell)\s*([+\-\d][\w+\-.]*)$',q.strip())
            if m: P.append((k,re.compile(r'(?<![\w+\-])'+re.sub(r'(?:\\)? ',r'[\\s~\\\\,$-]*',re.escape(q.strip())).replace(r'\+',r'\s*\$?\+\$?\s*')+r'(?![\w.]?\d)')))
    P+=[('Peyton-R38',re.compile(r'1736\s*\$?\+\$?\s*37')),('Peyton-R71',re.compile(r'0256\s*\$?\+\$?\s*35(?!\d)')),('Peyton-R72',re.compile(r'0732\s*\$?\+\$?\s*25(?!\d)')),('Peyton-R77',re.compile(r'1727\s*\$?\+\$?\s*502')),('Peyton-R65',re.compile(r'(?<![A-Za-z])A(?:bell|CO)?\s?1809(?!\d)'))]
    return T,P
def main():
    I=ids(); T,P=targets(); R=np.array([t[1] for t in T]); C=np.array([t[2] for t in T]); W=np.array([t[3] for t in T]); H=[]; n=dict(tex=0,pdf=0,none=0); np_=0; t0=time.time(); print(len(I),'papers',len(T),'places',len(P),'names',flush=True)
    for j,(i,(d,ti)) in enumerate(I.items()):
        t=fetch(i); k=t[5:8]; t=t[t.index('\n')+1:]; n[k if k in n else 'none']+=1
        for a,b,s,rough in pos(t):
            np_+=1; q=np.hypot(((R-a+180)%360-180)*np.cos(np.radians(b)),C-b)*60
            for w in np.where(q<(W if not rough else np.maximum(W,4)))[0]: H.append((T[w][0],i,d,ti[:90],round(float(q[w]),1),'rough' if rough else 'exact',re.sub(r'\s+',' ',t[max(0,s-50):s+190])))
        for no,x in P:
            m=x.search(t)
            if m: H.append((no,i,d,ti[:90],-1,'name',re.sub(r'\s+',' ',t[max(0,m.start()-80):m.end()+160])))
        if j%50==0: json.dump(dict(done=j+1,of=len(I),kinds=n,positions=np_,hits=H),open(D+'/result.json','w'))
    json.dump(dict(done=len(I),of=len(I),kinds=n,positions=np_,hits=H,minutes=round((time.time()-t0)/60)),open(D+'/result.json','w')); print('done',n,np_,len(H))
if __name__=='__main__': main()
