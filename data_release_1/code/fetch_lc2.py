import sys,os,time,pickle,concurrent.futures as cf; G=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,G+'/../lib')
import csv,gbulk
src=sys.argv[1:-1]; out=sys.argv[-1]; ids=[]
for f in src: ids+=[int(r['source_id']) for r in csv.DictReader(open(f))]
ids=list(dict.fromkeys(ids)); LC=pickle.load(open(out,'rb')) if os.path.exists(out) else {}
todo=[i for i in ids if i not in LC]; print('todo',len(todo),flush=True); ST=gbulk.Store(G+'/epoch_files.txt'); t=time.time(); bad=0
def f(i):
    try: return i,ST.get(i)
    except Exception as e: return i,repr(e)[:200]
with cf.ThreadPoolExecutor(8) as ex:
    for k,(i,r) in enumerate(ex.map(f,todo)):
        if isinstance(r,dict): LC[i]=r
        else:
            bad+=1
            if bad<6: print(i,r,flush=True)
        if k%400==399: print(k+1,bad,round(time.time()-t),'s',flush=True); pickle.dump(LC,open(out+'.t','wb')); os.replace(out+'.t',out)
pickle.dump(LC,open(out+'.t','wb')); os.replace(out+'.t',out); print('DONE',len(LC),'bad',bad,round(time.time()-t),'s',flush=True)
