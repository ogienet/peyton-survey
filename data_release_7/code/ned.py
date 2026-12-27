"""Peyton Survey VII: everything that NED has inside or next to each galaxy"""
import sys,os,pickle,time,numpy as np; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data_release_1','code')); import nedq
D=sys.argv[1]; L=pickle.load(open(D+'/ned7_in.pkl','rb')); f=D+'/ned7.pkl'; O=pickle.load(open(f,'rb')) if os.path.exists(f) else {}
def nedmany(L,tmo=180):
    w=' OR '.join(f"CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',{a:.6f},{b:.6f},{r/3600:.6f}))=1" for _,a,b,r in L); q=f"SELECT prefname,ra,dec,prefphytype,z,n_crosref,n_notes FROM objdir WHERE {w}"
    R=nedq.rows(nedq.tap('https://ned.ipac.caltech.edu/tap',q,timeout=tmo)); o={t:[] for t,_,_,_ in L}
    for r in R:
        a,b=float(r['ra']),float(r['dec'])
        for t,a0,b0,rd in L:
            s=np.hypot(((a-a0+180)%360-180)*np.cos(np.radians(b0)),b-b0)*3600
            if s<=rd: o[t].append(dict(name=r['prefname'],ra=a,dec=b,typ=r['prefphytype'],z=r['z'],n=int(r['n_crosref'] or 0),notes=int(r['n_notes'] or 0),sep=round(float(s),1)))
    return o
T=[x for x in L if x[0] not in O]; t=time.time()
for a in range(0,len(T),10):
    for k in range(4):
        try: O.update(nedmany(T[a:a+10])); break
        except Exception as e: print(a,repr(e)[:100],flush=True); time.sleep(3)
    time.sleep(.3)
    if a%100==0: pickle.dump(O,open(f,'wb')); print(a,len(O),round(time.time()-t),flush=True)
pickle.dump(O,open(f,'wb')); print('DONE',len(O),round(time.time()-t),flush=True)
