
import os,sys,json; sys.path.insert(0,os.getcwd()); import numpy as np, wide2
def one(a):
    t,add=a; t=dict(t); t['R']=t['R']+add
    try:
        m,(l,S,z,fp,mask,X,Y)=wide2.wide(t['ra'],t['dec'],t['R'],[tuple(q) for q in t.get('own',())],seeds=[tuple(q) for q in t.get('seeds',())],ex=t.get('ex')); np.savez_compressed(f".cache/r6/wide_arr/{t['n']}_{add}.npz",l=l.astype('f4'),S=S.astype('f4'),z=z,fp=fp,mask=mask,X=X[0].astype('f4'),Y=Y[:,0].astype('f4'),ra=t['ra'],dec=t['dec'],R=t['R']); return t['n'],add,m
    except Exception as e: return t['n'],add,repr(e)[:150]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    T=json.load(open('.cache/r5/tasks_wide.json')); J=[(t,4.0) for t in T]; R=[]
    with ProcessPoolExecutor(3) as ex:
        for r in ex.map(one,J): R.append(r); print(r,flush=True)
    json.dump(R,open('.cache/r6/remeas.json','w'))
