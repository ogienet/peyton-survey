# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""Peyton Survey II, Euclid: shape features (Zoobot encoder trained on Euclid images) of the visible-light cutouts"""
import os,sys,time,pickle,numpy as np,torch,timm,cv2,warnings; warnings.filterwarnings('ignore')
P=os.environ.get('PEYTON_WORK','working_data'); torch.set_num_threads(2)
Z=timm.create_model('convnext_nano',pretrained=False,num_classes=0); sd=torch.load(P+'/models/zoo/pytorch_model.bin',map_location='cpu',weights_only=True); print(Z.load_state_dict(sd,strict=False)); Z=Z.eval().to(memory_format=torch.channels_last)
E=[];I=[];t=time.time();n=0
for part in (0,1):
    L=pickle.load(open(f'{P}/euclid/cut/{part}.pkl','rb'))
    for i in range(0,len(L),32):
        b=L[i:i+32]; X=np.stack([cv2.cvtColor(cv2.imdecode(np.frombuffer(d['jpg'],'u1'),0),cv2.COLOR_GRAY2RGB) for d in b]).astype('f4')/255
        with torch.inference_mode(),torch.autocast('cpu',torch.bfloat16):
            E.append(Z(torch.from_numpy(X.transpose(0,3,1,2)).contiguous().to(memory_format=torch.channels_last)).float().numpy().astype('f2'))
        I+=[(d['object_id'],d['ra'],d['dec'],part,i+j) for j,d in enumerate(b)]; n+=len(b)
        if (i//32)%50==0: print(part,n,round(time.time()-t),'s',flush=True)
    np.savez(P+'/euclid/emb.npz',z=np.concatenate(E),i=np.array(I,dtype=[('id','i8'),('ra','f8'),('dec','f8'),('part','i2'),('k','i4')]))
print('DONE',n,round(time.time()-t),'s')
