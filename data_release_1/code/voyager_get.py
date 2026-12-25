import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','lib'))
from pslib import *
D=os.path.dirname(os.path.abspath(__file__)); O='https://opus.pds-rings.seti.org/opus/api/'
Q='mission=Voyager&instrument=Voyager+ISS'
N=getj(O+'meta/result_count.json?'+Q)['data'][0]['result_count']; print('count',N,flush=True)
cols='opusid,target,time1,observationduration,VGISSfilter,VGISScamera,planet,note'
def page(a):
    m=getj(O+f'data.json?{Q}&limit=1000&startobs={a}&cols={cols}',timeout=180)['page']
    i=getj(O+f'images/med.json?{Q}&limit=1000&startobs={a}',timeout=180)['data']
    return m,i
meta={};img={}
starts=list(range(1,N+1,1000))
with cf.ThreadPoolExecutor(4) as ex:
    for k,(m,i) in enumerate(ex.map(page,starts)):
        for r in m: meta[r[0]]=r[1:]
        for r in i: img[r['opus_id']]=r['img']
        if k%20==0: print('pages',k,len(meta),len(img),flush=True)
json.dump({'cols':cols.split(',')[1:],'meta':meta,'img':img},open(D+'/index.json','w')); print('index',len(meta),len(img),flush=True)
os.makedirs(D+'/med',exist_ok=True); t=time.time(); done=[0,0]
def dl(o):
    f=f'{D}/med/{o}.jpg'
    if os.path.exists(f) and os.path.getsize(f)>200: done[0]+=1; return
    try: b=get('https://opus.pds-rings.seti.org/holdings/previews/'+img[o],timeout=60)
    except Exception as e: done[1]+=1; return
    open(f+'.t','wb').write(b); os.replace(f+'.t',f); done[0]+=1
    if done[0]%4000==0: print(done,round(time.time()-t),'s',flush=True)
with cf.ThreadPoolExecutor(16) as ex: list(ex.map(dl,list(img)))
print('DONE',done,round(time.time()-t),'s',flush=True)
