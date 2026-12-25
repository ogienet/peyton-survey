import os,sys,time,json,numpy as np,torch,timm,cv2,concurrent.futures as cf,warnings; warnings.filterwarnings('ignore')
D=os.path.dirname(os.path.abspath(__file__)); os.environ['HF_HOME']=D+'/../models/hf'
torch.set_num_threads(2); J=json.load(open(D+'/index.json')); ids=sorted(J['img'])
m=timm.create_model('vit_small_patch16_dinov3.lvd1689m',pretrained=True,num_classes=0).eval().to(memory_format=torch.channels_last)
MU=np.array([.485,.456,.406],'f4')[:,None,None]; SD=np.array([.229,.224,.225],'f4')[:,None,None]
def rd(o):
    p=f'{D}/med/{o}.jpg'
    if not os.path.exists(p): return None
    a=cv2.imread(p,0)
    if a is None: return None
    s=(a.mean(),a.std(),float((a>250).mean()),float((a<5).mean()))
    b=cv2.resize(a,(224,224),interpolation=cv2.INTER_AREA).astype('f4')/255
    return (np.repeat(b[None],3,0)-MU)/SD,s
E=np.zeros((len(ids),384),'f4'); S=np.zeros((len(ids),4),'f4'); ok=np.zeros(len(ids),bool); t=time.time(); BS=32
with cf.ThreadPoolExecutor(3) as ex, torch.inference_mode(), torch.autocast('cpu',torch.bfloat16):
    for i in range(0,len(ids),BS):
        R=list(ex.map(rd,ids[i:i+BS])); g=[j for j,r in enumerate(R) if r]
        if not g: continue
        x=torch.from_numpy(np.stack([R[j][0] for j in g])).to(memory_format=torch.channels_last); e=m(x).float().numpy()
        for q,j in enumerate(g): E[i+j]=e[q]; S[i+j]=R[j][1]; ok[i+j]=True
        if (i//BS)%100==0: print(i,round((i+BS)/(time.time()-t),1),'img/s',flush=True); 
np.savez(D+'/emb.npz',ids=np.array(ids),E=E.astype('f2'),S=S,ok=ok); print('DONE',ok.sum(),round(time.time()-t),'s',flush=True)
