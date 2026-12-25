import os,sys,time,glob,pickle,numpy as np,torch,timm,cv2,warnings; warnings.filterwarnings('ignore')
D=os.path.dirname(os.path.abspath(__file__)); os.environ['HF_HOME']=D+'/../models/hf'; torch.set_num_threads(2)
prs=sys.argv[1].split(',')
Z=timm.create_model('hf_hub:mwalmsley/zoobot-encoder-euclid',pretrained=True,num_classes=0).eval().to(memory_format=torch.channels_last)
MU=np.array([.485,.456,.406],'f4'); SD=np.array([.229,.224,.225],'f4')
print('zoobot cfg',Z.pretrained_cfg.get('mean'),Z.pretrained_cfg.get('std'),Z.pretrained_cfg.get('input_size'),flush=True)
for pr in prs:
    F=sorted(glob.glob(f'{D}/cut_{pr}/*.pkl')); M=[];E1=[];E2=[];t=time.time();n=0
    for k,f in enumerate(F):
        L=pickle.load(open(f,'rb'))
        for i in range(0,len(L),32):
            b=L[i:i+32]; X=np.stack([cv2.cvtColor(cv2.imdecode(np.frombuffer(d['jpg'],'u1'),1),cv2.COLOR_BGR2RGB) for d in b]).astype('f4')/255
            with torch.inference_mode(),torch.autocast('cpu',torch.bfloat16):
                x=torch.from_numpy(X.transpose(0,3,1,2)).contiguous(); a=torch.nn.functional.interpolate(x,224,mode='bilinear',antialias=True).to(memory_format=torch.channels_last)
                E1.append(Z(a).float().numpy().astype('f2'))
                pass
        for j,d in enumerate(L): M.append({**{q:v for q,v in d.items() if q!='jpg'},'f':f,'j':j})
        n+=len(L)
        if k%20==0: print(pr,k,len(F),n,round(time.time()-t),'s',flush=True)
    np.savez(f'{D}/emb_{pr}.npz',z=np.concatenate(E1)); pickle.dump(M,open(f'{D}/meta_{pr}.pkl','wb')); print('DONE',pr,n,round(time.time()-t),'s',flush=True)
