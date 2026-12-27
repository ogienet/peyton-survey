
import os,sys,json; sys.path.insert(0,os.getcwd()); import numpy as np, wide2
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy import ndimage as nd
def one(t):
    n,ra,dec,R=t; p=f'.cache/r6/big/{n}.npz'
    try:
        if not os.path.exists(p):
            m,(l,S,z,fp,mask,X,Y)=wide2.wide(ra,dec,R,[(ra,dec)],px=7.5); np.savez_compressed(p,l=l.astype('f4'),S=S.astype('f4'),z=z,mask=mask,X=X[0].astype('f4'),Y=Y[:,0].astype('f4'),ra=ra,dec=dec)
        return n,'ok'
    except Exception as e: return n,repr(e)[:200]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    T=json.load(open(sys.argv[1])); os.makedirs('.cache/r6/big',exist_ok=True)
    with ProcessPoolExecutor(3) as ex:
        for r in ex.map(one,T): print(*r,flush=True)
