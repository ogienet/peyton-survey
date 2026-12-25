import numpy as np
def events(r,k=4.5,floor=.02):
    """runs of consecutive transits away from the quiet level: list of dicts, sign +1 = fainter"""
    t=r['g_obs_time']; f=r['g_flux'].astype('f8'); e=r['g_flux_error'].astype('f8'); o=np.isfinite(t)&np.isfinite(f)&(f>0); t=t[o]; f=f[o]; e=e[o]; bp=r['bp_flux'][o].astype('f8'); rp=r['rp_flux'][o].astype('f8')
    i=np.argsort(t); t,f,e,bp,rp=t[i],f[i],e[i],bp[i],rp[i]; m=-2.5*np.log10(f); m0=np.median(m)
    for _ in range(4):
        q=np.abs(m-m0)<max(3*1.4826*np.median(np.abs(m-m0)),floor); m0=np.median(m[q])
    s=max(1.4826*np.median(np.abs(m[q]-m0)),.003); d=m-m0; sg=np.sqrt(s**2+(1.0857*e/f)**2)
    out=np.where(d>np.maximum(k*sg,floor),1,np.where(d<-np.maximum(k*sg,floor),-1,0)); E=[]; j=0
    bp0,rp0=np.nanmedian(bp[q]),np.nanmedian(rp[q])
    while j<len(t):
        if out[j]==0: j+=1; continue
        a=j
        while j<len(t) and out[j]==out[a]: j+=1
        b=j-1; w=slice(a,b+1); p=a+int(np.argmax(np.abs(d[w]))); vis=1+int((np.diff(t[w])>1).sum()) if b>a else 1
        E.append(dict(sign=int(out[a]),n=b-a+1,vis=vis,t0=t[a],t1=t[b],lo=t[b]-t[a],hi=(t[b+1] if b+1<len(t) else np.inf)-(t[a-1] if a else -np.inf),depth=float(d[p]),tp=t[p],dbp=float(-2.5*np.log10(bp[p]/bp0)) if bp[p]>0 else np.nan,drp=float(-2.5*np.log10(rp[p]/rp0)) if rp[p]>0 else np.nan))
    with np.errstate(all='ignore'):
        return dict(m0=m0,s=s,nq=int(q.sum()),N=len(t),E=E,t=t,m=m,bp=-2.5*np.log10(np.where(bp>0,bp,np.nan)),rp=-2.5*np.log10(np.where(rp>0,rp,np.nan)),e=1.0857*e/f)
