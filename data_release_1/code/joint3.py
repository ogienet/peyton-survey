# Run it from the survey folder. PEYTON_WORK is the folder with the working data, PEYTON_SURVEY the one with the lists.
import os
"""Peyton Survey: joint light and position fits with ASAS-SN Sky Patrol V3 in place of the older ASAS-SN points. usage: joint3.py out.pkl Peyton-N ..."""
import sys,os,time,pickle,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
G=os.environ.get('PEYTON_WORK','working_data')+'/gaia'; sys.path.insert(0,G); sys.path.insert(0,G+'/../lib')
import joint,ulens,gast,final3; from ulens import Au,J0
F3=pickle.load(open(G+'/final3.pkl','rb')); cat=final3.cat; import re; SID={r.number:int(re.search(r'\d{16,20}',str(r.object)).group()) for r in cat.itertuples() if re.search(r'\d{16,20}',str(r.object))}
class Ev3(ulens.Event):
    def phot(s,p,dark=False,full=False):
        R=[];P={}
        for k,(t,f,e) in s.B.items():
            tau,b,_=s.vec(t,s.sun[k],p); A=Au(np.hypot(tau,b)); e=e*s.sc[k]; w=1/e**2
            if dark and not k.startswith('ASASSN3'): c0=(w*A*f).sum()/(w*A*A).sum(); c1=0.
            else:
                W=w.sum(); a=(w*A).sum()/W; m=(w*f).sum()/W; v=(w*(A-a)**2).sum(); c0=(w*(A-a)*(f-m)).sum()/v if v>0 else 0.; c1=m-c0*a
                if c1<0: c0=(w*A*f).sum()/(w*A*A).sum(); c1=0.
                if c0<0: c0,c1=0.,m
            r=(f-c0*A-c1)/e; R.append(r); P[k]=(c0,c1,r)
        return (np.concatenate(R),P) if full else np.concatenate(R)
def make(n):
    i=SID[n]; t0,tE=F3[n]['t0'],F3[n]['tE']; T=gast.transits(gast.load(i)); ra,de=float(joint.EV.loc[i].ra),float(joint.EV.loc[i].dec); B=joint.binb(ulens.bands(joint.LC[i],joint.X.get(i))); B.update(final3.v3(n,t0,tE))
    A=gast.design(T); b,s,C,c,k,j,r=gast.wls(A,T[:,1],T[:,2]); T=T[np.abs(T[:,1]-A@b)<np.maximum(6*np.hypot(T[:,2],j),4)]
    return i,Ev3(B,T,ra,de,t0)
if __name__=='__main__':
    out=sys.argv[1]; O=pickle.load(open(out,'rb')) if os.path.exists(out) else {}
    for n in sys.argv[2:]:
        i,E0=make(n); o=F3[n]; joint.make=lambda i_,y_,E0=E0:E0; t0y=2010+(o['t0']-J0)/365.25
        for dark in (True,False):
            t=time.time(); E0.sc={k:1. for k in E0.B}
            E,R=joint.study(i,t0y,o['tE'],o['u0'],dark); sg=max(R,key=lambda s:R[s]['L'])
            # also start from the light-curve solution itself
            for s_ in (1,-1):
                if o['par']:
                    q=joint.joint(E,[o['t0'],s_*o['u0'],o['tE'],o['piN'],o['piE']],R[sg]['x'][5],dark); L=joint.lnl(E,q.x,dark)
                    if L>R[s_]['L']: x=q.x; a=E.astro(joint.up(x),th=x[5]); a0=E.astro(joint.up(x),th=0.); r,P=E.phot(joint.up(x),dark,True); R[s_]=dict(L=L,x=x,c0=float((a0**2).sum()),c1=float((a**2).sum()),n=len(a),P={k:(P[k][0],P[k][1],float((P[k][2]**2).mean()),len(P[k][2])) for k in P})
            sg=max(R,key=lambda s:R[s]['L']); S=[]; best=max(R[s]['L'] for s in R)
            for s_ in R:
                if R[s_]['L']>best-12: C,l=joint.mcmc(E,R[s_]['x'],dark,ns=1500,seed=2+s_); S.append((R[s_]['L'],C,l,s_))
            # join the two signs of the closest approach by their share of the evidence, taken from the samples' own likelihoods
            wt=np.array([np.exp(np.median(z[2])-max(np.median(y[2]) for y in S)) for z in S]); wt/=wt.sum(); rng=np.random.default_rng(5); C=np.concatenate([z[1][rng.choice(len(z[1]),int(24000*w_))] for z,w_ in zip(S,wt) if w_>.001])
            pie=np.hypot(C[:,3],C[:,4]); M=C[:,5]/(ulens.KAP*pie); wp=1/np.maximum(pie,1e-4)
            def q(v,w=None):
                if w is None: return np.round(np.percentile(v,[2.5,16,50,84,97.5]),3).tolist()
                o_=np.argsort(v); c=np.cumsum(w[o_]); return np.round(np.interp([.025,.16,.5,.84,.975],c/c[-1],v[o_]),3).tolist()
            r=R[sg]; O[(n,dark)]=dict(R=R,sg=sg,C=C.astype('f4'),wt=wt.tolist(),q=dict(t0=q(C[:,0]-2450000),u0=q(C[:,1]),tE=q(np.exp(C[:,2])),piN=q(C[:,3]),piE=q(C[:,4]),pie=q(pie),th=q(C[:,5]),M=q(M),M_equal_vectors=q(M,wp**0)),B=E.B,T=E.T,sc=E.sc,t0p=E.t0p)
            z=O[(n,dark)]['q']; print(n,'dark' if dark else 'shining lens allowed','lnL',{s:round(R[s]['L'],1) for s in R},'signs',np.round(wt,2),'| t0',z['t0'],'tE',z['tE'],'u0',np.round(np.abs(r['x'][1]),3),'piN',z['piN'],'piE',z['piE'],'| positions',round(r['c0'],1),'->',round(r['c1'],1),'n',r['n'],'| thE',z['th'],'M',z['M'],'pi',z['pie'],{k:round(v[2],1) for k,v in r['P'].items()},round(time.time()-t),'s',flush=True)
            pickle.dump(O,open(out,'wb'))
