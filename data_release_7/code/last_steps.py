"""Peyton Survey Data Release 7: the last steps, from the final list to the tables, pictures, figures and numbers of the paper.
They need what the notebook has in memory (the list T, the cutouts, the looks)."""

#%% table
SW={'s':'S shape','fan':'fan or shell'}; WW={'s':'S','z':'Z','fan':'fan or shell','':'not strange'}
shp=lambda s: SW.get(s,s); wrd=lambda s: WW.get(s,s)
NT={}
def note(p,txt): NT.setdefault(g_of[p],[]).append(txt)
o2n=lambda p: pmap[p]
note(o2n(2361),"The ring sits beside the central galaxy of the cluster WHL J134552.5+495021, which NED puts at a redshift of 0.27, and that galaxy's light may spoil the estimate")
note(o2n(2837),"graham_d noted it in the Galaxy Zoo forum on December 10, 2026, as a ringed, barred spiral, which is another shape than ours: "+GZL%int(sidof[g_of[o2n(2837)]]))
note(o2n(2542),"The point in the middle is as sharp as a star, so this is hardly a lens")
note(o2n(2980),"The bright point is a star of our galaxy, as a spectrum of DESI shows; a small bent galaxy stands behind it")
note(o2n(2725),"SDSS took the bright point for a star; in Roman's picture it is less sharp than one")
for g_,t_ in TRN.items(): NT.setdefault(g_,[]).append(t_)
rows=[]
for g,r in T.iterrows():
    n_=[]; rr=WD.get(g) or RAW[g]
    if r.star: n_.append('One star' if r.star==1 else f'{int(r.star)} stars'); n_[-1]+=' on or beside the shape left out of length and brightness'
    if r.hand: n_.append('Length set by hand; no brightness' if not np.isfinite(r.bright) else 'Length without two objects at the edge')
    if '+' not in r.bands: n_.append('Seen in one filter only')
    if r.znote: n_.append(r.znote)
    if np.isfinite(r.z) and not np.isfinite(r.kpc): n_.append('The estimate of the redshift is too rough for a length in kiloparsecs')
    n_+=NT.get(g,[])
    ned=[o for o in sorted(N7.get(g,[]),key=lambda o:o['sep']) if o['sep']<=4]; cr=r.cred or []
    zf='' if not np.isfinite(r.z) else ('colors' if r.zs.startswith('colors') else 'spectrum' if r.zs.startswith('spectrum') else 'NED')
    zsrc='' if not np.isfinite(r.z) else ('Legacy Surveys Data Release 9' if r.zs.startswith('colors') else 'DESI Data Release 1' if 'DESI' in r.zs else 'SDSS' if 'SDSS' in r.zs else r.zs)
    lk=[x[3] for x in cr if x[3]]
    rows.append({'number':f'Peyton-{int(r.P)}','name':r['name'],'constellation':r.con.replace('Pisces Austrinus','Piscis Austrinus'),'ra_deg':f'{r.ra:.6f}','dec_deg':f'{r.dec:.6f}','roman_program':r.prog,'sky_cell':r.cell,'roman_catalog_label':int(KI.label[g]),
      'filters':r.bands,'shape':shp(r['shape']),'third_look':r.look,'word_of_copy_a':wrd(r.a_v),'word_of_copy_b':wrd(r.b_v),'word_of_third_look':wrd(r.c_s),'runs_like':'' if r['shape']!='s' else (r.runs if r.runs in ('S','Z') else 'looks disagree'),
      'possible_lens':{0:'no',1:'one look',2:'two looks',3:'all three looks'}[int(r.nl)],'length_arcsec':f'{r.len:.1f}','length_without_necks_arcsec':'' if not np.isfinite(r.len1) else f'{r.len1:.1f}','outline_level':f'{r.lev:.1f}',
      'magnitude':'' if not np.isfinite(r.bright) else f'{r.bright:.2f}','magnitude_filter':'' if not np.isfinite(r.bright) else (r.bband or FM[g]['ref'].upper()),'second_filter':r.b2,'second_filter_sigma':'' if not r.b2 else f'{r.s2:.1f}','two_spots_arcsec':'' if not np.isfinite(r.sep2) else f'{r.sep2:.2f}',
      'redshift':'' if not np.isfinite(r.z) else f'{r.z:.3f}','redshift_error':'' if not np.isfinite(r.ze if r.ze is not None else np.nan) else f'{r.ze:.3f}','redshift_from':zf,'redshift_source':zsrc,'length_kpc':'' if not np.isfinite(r.kpc) else f'{r.kpc:.0f}',
      'name_in_ned':ned[0]['name'] if ned else '','listed_before':'; '.join(x[0] for x in cr) if len(set(x[0] for x in cr))>1 else (cr[0][0] if cr else ''),'listed_by':'; '.join(x[1] for x in cr),'listed_date':'; '.join(x[2] for x in cr),'listed_link':lk[0] if lk else '',
      'mirrored_in_the_file':'yes' if FLIPPED and g in FLIPPED or PAR.get(int(g))==1 else 'no','mosaics':' '.join(os.path.basename(k) for k in rr['keys']),'note':'. '.join(n_)})
S7=pd.DataFrame(rows); S7.to_csv(OUTD+'/tables/strange_galaxies.csv',index=False); print(S7.shape, os.path.getsize(OUTD+'/tables/strange_galaxies.csv'))
print(S7.mirrored_in_the_file.value_counts().to_dict(),S7.shape,S7['shape'].value_counts().to_dict(),S7.possible_lens.value_counts().to_dict(),S7.redshift_from.value_counts().to_dict(),(S7.name_in_ned!='').sum(),(S7.listed_by!='').sum(),(S7.note!='').sum())
print(type(FLIPPED),len(FLIPPED))

#%% looks
CTp=pd.read_pickle(D7+'/controls7.pkl').set_index('g'); kw=lambda s: {'s':'S or Z','z':'S or Z','fan':'fan or shell','':'not strange'}.get(s,s)
K3i=K3.set_index('g'); wh={'new':'chosen by the search','ordinary':'ordinary galaxy (control)','round1':'find of Data Release 1 (control)','lens':'published lens candidate (control)'}
Qi=Q.copy(); fin=set(T.index); rows=[]
REF={68816,674890,825488,773545,737557,192197}
print('third look joined',len(K3),K3.why.value_counts().to_dict(),K3.c_v.value_counts().to_dict()); print('both strange',int(Qi[Qi.kind=='new'].both.sum()),'finals',len(fin))
same={}  # entries of one system: which final find they belong to
lost=[g for g in Qi[(Qi.kind=='new')&Qi.both].index if g not in fin and g not in REF and g not in DROP]
xf=cKDTree(xyz(T.ra,T.dec)); 
for g in lost:
    s,i=xf.query(xyz([KI.ra[g]],[KI.dec[g]])); same[g]=(int(T.P.iloc[i[0]]),round(float(asec(s)[0]),1))
print(len(lost),same)
nb_=[g for g in T.index if not Qi.both.get(g,False)]; print('finals that both copies did not call strange:',[(int(T.P[g]),g,Qi.loc[g,'a_v'] if g in Qi.index else 'not in Q',Qi.loc[g,'b_v'] if g in Qi.index else '',Qi.loc[g,'kind'] if g in Qi.index else '') for g in nb_])
for g in (8036,899678,1010093,19654):
    print(g,Qi.loc[g,['a_v','b_v']].tolist(),K3i.loc[g,['c_v','c_s']].tolist() if g in K3i.index else None, 'cl' , Kd.set_index('g').cl.get(g), [ (h,int(T.P[h])) for h in T.index if Kd.set_index('g').cl.get(h)==Kd.set_index('g').cl.get(g)])
for v in ('ALIAS','ns','need2','GRP','SYS','sysof'): 
    if v in globals(): print(v,type(globals()[v]),str(globals()[v])[:300])
bn=[g for g in Qi[(Qi.kind=='new')&Qi.both].index]; k3=K3i[~K3i.index.duplicated()].reindex(bn); print('third look of the 1,334',k3.c_v.value_counts(dropna=False).to_dict()); no_=[g for g in bn if k3.c_v[g]=='no']; print('refused',no_, [g for g in no_ if g in fin])
print('REF not no',[ (g,k3.c_v.get(g)) for g in REF])
rest=[g for g in bn if g not in fin and g not in no_ and g not in DROP+DROP2]; print(len(rest),[g for g in rest]); 
ti=T0_.index; print('899678 in the earlier list?',899678 in ti, [g for g in (737557,192197) if g in Kd.set_index('g').index and g in bn])
for g in (737557,192197): print(g,Qi.loc[g,['a_v','b_v','both']].tolist(),K3i.loc[g].tolist() if g in K3i.index else None)
K3n=K3[K3.why.isin(['ordinary','none','one','round1'])]; print(pd.crosstab(K3n.why,K3n.c_v).to_dict('index'))

rows=[]
SYSP={}
for g in rest:
    if g in (899678,1010093): continue
    s,i=xf.query(xyz([KI.ra[g]],[KI.dec[g]])); SYSP[g]=int(T.P.iloc[i[0]])
SYSP[968097]=pmap[2733]; print({g:(p,T['name'][g_of[p]]) for g,p in SYSP.items()})
for g,q in Qi.iterrows():
    new=q.kind=='new'; src_=KI.loc[g] if new else CTp.loc[g]; k3=K3i.loc[g] if g in K3i.index else None
    if new:
        if g in fin: oc='kept'
        elif g in no_: oc='called strange twice, refused in the third look'
        elif g in SYSP: oc=f'belongs to Peyton-{SYSP[g]}'
        elif g==899678: oc='taken out: an ordinary galaxy on a trail of light'
        elif g==1010093: oc='taken out: the ring shows in one filter only'
        elif g in DROP2: oc='taken out: the light trail of a bright star makes the shape'
        elif g in DROP: oc='taken out: a star of our galaxy in front makes the shape'
        elif q.one or q.both: oc='called strange by one copy'
        else: oc='called strange by neither copy'
    else: oc='control'
    a=T.at[g,'a_v'] if g in fin else q.a_v; b=T.at[g,'b_v'] if g in fin else q.b_v
    rows.append({'what':wh[q.kind],'number':f"Peyton-{int(T.P[g])}" if g in fin else '','ra_deg':f'{src_.ra:.6f}','dec_deg':f'{src_.dec:.6f}','roman_program':src_['prog'],'sky_cell':src_['cell'],'word_of_copy_a':kw(a),'sure_a':'yes' if q.a_clear else 'no','lens_a':'yes' if q.a_lens else 'no','word_of_copy_b':kw(b),'sure_b':'yes' if q.b_clear else 'no','lens_b':'yes' if q.b_lens else 'no','third_look':'' if k3 is None else k3.c_v,'word_of_third_look':'' if k3 is None else ('' if k3.c_v=='no' else kw(k3.c_s)),'lens_third':'' if k3 is None else ('yes' if k3.c_lens else 'no'),'outcome':oc})
LK7=pd.DataFrame(rows); LK7['o_']=LK7.what.map({w:i for i,w in enumerate(['chosen by the search','find of Data Release 1 (control)','published lens candidate (control)','ordinary galaxy (control)'])}); LK7=LK7.sort_values(['o_','ra_deg'],key=lambda s:s.astype(float)).drop(columns='o_'); LK7.to_csv(OUTD+'/tables/looks.csv',index=False)
print(LK7.shape,LK7.outcome.str.replace(r'Peyton-\d+','P',regex=True).value_counts().to_dict(),LK7.third_look.value_counts().to_dict())
# fields with finds
FF=FA[FA.field.isin(FL.field.unique())].copy(); 
fd={}  # field of each find, by the nearest field centre of the same program
XF=cKDTree(xyz(FA.ra,FA.dec)); s_,i_=XF.query(xyz(T.ra,T.dec)); T['fieldrow']=i_; cn=Counter(i_); FF=[]
for k,n in sorted(cn.items(),key=lambda kv:FA.ra.iloc[kv[0]]):
    f=FA.iloc[k]; FF.append({'constellation':f.con.replace('Pisces Austrinus','Piscis Austrinus'),'ra_deg':f'{f.ra:.1f}','dec_deg':f'{f.dec:.1f}','roman_programs':'/'.join(sorted(set(T[T.fieldrow==k]['prog']))),'area_square_degrees':f'{f.area:.2f}','finds':n})
F7_=pd.DataFrame(FF); F7_.to_csv(OUTD+'/tables/fields.csv',index=False); print(len(F7_),F7_.finds.sum(),F7_.area_square_degrees.astype(float).sum())
Yn=Y[Y.n>1].copy(); Yn['Pn']=Yn.P.map(pmap); Yn=Yn[Yn.Pn.notna()]; print(len(Yn))

#%% pieces
rng=np.random.default_rng(7); real=[];rand=[];rows=[]
for g,r in T.iterrows():
    if not (T0_.zs[g] or '').startswith('colors'): continue
    x=xyz([r.ra],[r.dec])[0]; q_=PTo.query_ball_point(x,2*np.sin(np.radians(max(.5*r.len+.3,1.6)/3600)/2)); s_=asec(np.linalg.norm(xyz(PZo.ra.values[q_],PZo.dec.values[q_])-x,axis=1)); o_=np.argsort(s_)
    if len(o_)<2: continue
    a,b=q_[o_[0]],q_[o_[1]]; z0,e0,z1,e1=PZo.z[a],PZo.e[a],PZo.z[b],PZo.e[b]; ok_=agree(z0,e0,z1,e1); real.append(ok_)
    sep=float(asec(np.linalg.norm(xyz([PZo.ra[a]],[PZo.dec[a]])-xyz([PZo.ra[b]],[PZo.dec[b]])))); rows.append({'number':f'Peyton-{int(r.P)}','redshift_1':f'{z0:.3f}','error_1':f'{e0:.3f}','redshift_2':f'{z1:.3f}','error_2':f'{e1:.3f}','apart_arcsec':f'{sep:.1f}','agree':'yes' if ok_ else 'no'})
    ring=np.array([k for k in PTo.query_ball_point(x,2*np.sin(np.radians(240/3600)/2)) if k not in q_]); w=np.exp(-.5*((PZo.e.values[ring]-e1)/.03)**2)+1e-9; pick=rng.choice(ring,size=60,p=w/w.sum()); rand.append(np.mean([agree(z0,e0,PZo.z[k],PZo.e[k]) for k in pick]))
real=np.array(real); rand=np.array(rand); f_=(real.mean()-rand.mean())/(1-rand.mean()); bt=[np.mean(rng.choice(real-rand,len(real)))/(1-rand.mean()) for _ in range(4000)]
TWO_=dict(n=len(real),agree=int(real.sum()),pa=round(100*real.mean()),pr=round(100*rand.mean()),true=round(100*f_),lo=round(100*np.percentile(bt,2.5)),hi=round(100*np.percentile(bt,97.5))); print(TWO_)
pd.DataFrame(rows).to_csv(OUTD+'/tables/pieces_with_redshifts.csv',index=False)
S7b=S7.copy()

#%% pictures
import glob as _g, shutil
def bar(im,w,sec=2.0,frac=None,th=None):
    d=ImageDraw.Draw(im); S=im.size[0]; L_=sec/w*S; h=max(3,int(S*.012)) if th is None else th; x1=S-int(S*.045); y1=S-int(S*.04); d.rectangle((x1-L_-1,y1-h-1,x1+1,y1+1),fill=(0,0,0)); d.rectangle((x1-L_,y1-h,x1,y1),fill=(255,255,255)); return im
for f in _g.glob(OUTD+'/pictures/*.jpg'): os.remove(f)
t0=time.time(); WPX={}
for g,r in T.iterrows():
    im,w=pic(g,420); WPX[g]=w; bar(Image.fromarray(im),w).save(f"{OUTD}/pictures/Peyton-{int(r.P)}.jpg",quality=86)
sz=[os.path.getsize(f) for f in _g.glob(OUTD+'/pictures/*.jpg')]; print(len(sz),round(sum(sz)/1e6,1),'MB',round(time.time()-t0),'s'); print(pd.Series(WPX).describe(percentiles=[.05,.5,.95]).round(1).to_dict())

#%% examples
import os
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
apply_figure_style(sizes=(9,8,7)); EXS=OUTD+'/figures/'
CH=json.load(open(P7+'/chosen_g.json')); EX=[(k,[int(T.P[g]) for g in v]) for k,v in CH['ex']]
print([[ (p,T['shape'][g_of[p]],T.look[g_of[p]],int(T.nv[g_of[p]])) for p in v if T.look[g_of[p]]!='clear' or T['shape'][g_of[p]] not in ({'Hook':['hook'],'S or Z':['s'],'Corner':['corner'],'Tail':['tail'],'Bow':['bow'],'Chain':['chain'],'Loop, ring':['loop','ring'],'Fan, shell':['fan']}[k])] for k,v in EX])
def picax(A_,p,px=300,w=None,label=True,fs=7.5,sec=2.):
    g=g_of[p]; im,w_=pic(g,px,w); A_.imshow(im,interpolation='lanczos'); A_.set_xticks([]); A_.set_yticks([]); [s_.set_visible(False) for s_ in A_.spines.values()]
    if label: A_.text(.04,.955,str(p),transform=A_.transAxes,color='w',va='top',ha='left',fontsize=fs,fontweight='bold',path_effects=[pe.withStroke(linewidth=1.5,foreground='k')])
    L_=sec/w_; A_.plot([.95-L_,.95],[.055,.055],transform=A_.transAxes,color='w',lw=1.4,solid_capstyle='butt',path_effects=[pe.withStroke(linewidth=2.4,foreground='k')])
# Shows: shape_examples.jpg: Sixty-four strangely shaped galaxies from Roman: color pictures in eight rows of eight, one row for each kind: hooks, S and Z shapes, corners, tails, bows, chains, loops and rings, fans and shells.
# Methods: shape_examples.jpg
# 1. Cut each galaxy out of the public Roman mosaics in up to three filters, and turn the cells that are stored mirrored, so that east is left everywhere.
# 2. Make a color picture with the longest wavelength as red and the shortest as blue; pictures with one filter are gray.
# 3. Set the scale of each picture by the light of the shape itself, on a scale that brings out faint outer light.
# 4. Pick eight examples by eye for each kind from the finds that passed all three looks.
fig,ax=plt.subplots(8,8,figsize=(7.0,6.72)); fig.subplots_adjust(left=.04,right=1,top=1,bottom=0,wspace=.025,hspace=.025)
for r_,(k_,v) in enumerate(EX):
    for c_,p in enumerate(v): picax(ax[r_,c_],p)
    ax[r_,0].set_ylabel(k_,fontsize=8,labelpad=3)
fig.savefig(EXS+'shape_examples.jpg',dpi=300,pil_kwargs=dict(quality=88)); check_figure(fig,EXS+'shape_examples.jpg',final_width_in=7.0,min_pt=7,pictures=False); plt.close(fig)

#%% closer
CLO=[int(T.P[g]) for g in CH['clo'][:12]+CH['extra']+CH['clo'][12:]]
# Shows: closer_look.jpg: Twenty finds described in the text: color pictures in four rows of five, among them a complete ring beside a cluster's central galaxy, a galaxy with a second one on its tail, a bridge between two galaxies, a shell and a thin arc.
# Methods: closer_look.jpg
# 1. Cut each galaxy out of the public Roman mosaics in up to three filters, and turn the cells that are stored mirrored, so that east is left everywhere.
# 2. Make a color picture with the longest wavelength as red and the shortest as blue; pictures with one filter are gray.
# 3. Set the scale of each picture by the light of the shape itself, on a scale that brings out faint outer light.
fig,ax=plt.subplots(4,5,figsize=(7.0,5.6)); fig.subplots_adjust(left=0,right=1,top=1,bottom=0,wspace=.02,hspace=.02)
for A_,p in zip(ax.ravel(),CLO): picax(A_,p,px=440,fs=8.5,w=8. if g_of[p]==CH['extra'][1] else None)   # the anchor needs a wider view
fig.savefig(EXS+'closer_look.jpg',dpi=300,pil_kwargs=dict(quality=88)); check_figure(fig,EXS+'closer_look.jpg',final_width_in=7.0,min_pt=7,pictures=False); plt.close(fig)
for p in CLO+[int(T.P[g]) for g in T[T.kpc>=95].index if int(T.P[g]) not in CLO]+[pmap[o] for o in (2419,2733,2414)]:
    g=g_of[p]; r=T.loc[g]; print(p,'old',int(r.Pold),r['shape'],r.look,'len',r.len,r.len1,'z',r.z,r.ze,r.zs[:26] if r.zs else '','kpc',r.kpc,r.kpc1,'mag',r.bright,r.con,round(r.ra,4),round(r.dec,4),'NED',[(o['name'],o['typ'],o['z'],o['sep']) for o in sorted(N7.get(g,[]),key=lambda o:o['sep'])[:2]],r.znote[:60],r.bands)

#%% numbers
N={}; f1=lambda v: f'{v:.1f}'; q_=lambda s,p: s.dropna().quantile(p)
N['n']=len(T); N['first'],N['last']=N0,N1_; N['clear']=int((T.look=='clear').sum()); N['doubt']=N['n']-N['clear']
Qn=Q[Q.kind=='new']; N.update(looked=len(Qn),A=int((Qn.a_v!='').sum()),B=int((Qn.b_v!='').sum()),both=int(Qn.both.sum()),one=int(Qn.one.sum()))
kk=lambda s: 's' if s in('s','z') else s
bb_=Qn[Qn.both]; N['same_word']=round(100*np.mean([kk(a)==kk(b) for a,b in zip(bb_.a_v,bb_.b_v)])); N['same_words']=round(100*np.mean([a==b for a,b in zip(bb_.a_v,bb_.b_v)])); print('same word',N['same_word'],N['same_words'])
N['refused']=len(no_); N['third_yes']=int((k3.c_v=='yes').sum()) if hasattr(k3,'c_v') and hasattr(k3.c_v,'sum') else None
CTR=[]
for kd,nm in (('ordinary','Ordinary galaxies'),('round1','Odd galaxies of Data Release 1'),('lens','Published lens candidates')):
    x=Q[Q.kind==kd]; CTR.append((nm,len(x),int((x.a_v!='').sum()),int((x.b_v!='').sum()),int(x.both.sum()),int(x.one.sum()),int(x.a_lens.sum()),int(x.b_lens.sum())))
print(CTR); th3={k:{v:int(n) for v,n in d.items()} for k,d in pd.crosstab(K3n.why,K3n.c_v).to_dict('index').items()}; print(th3)
votes=T.nv.value_counts().to_dict(); N.update(v3=votes[3],v2=votes[2],v1=votes[1])
N['len_med']=f1(T.len.median()); N['len_iq']=[f1(q_(T.len,p)) for p in (.25,.75)]; N['len95']=[f1(q_(T.len,p)) for p in (.05,.95)]; N['len_max']=f1(T.len.max()); N['len_max_n']='Peyton-%d'%T.P[T.len.idxmax()]
N['z_n']=int(T.z.notna().sum()); N['z_none']=N['n']-N['z_n']; N['z_med']=f'{T.z.median():.2f}'; N['z95']=[f'{q_(T.z,p):.2f}' for p in (.05,.95)]; N['z_col']=int(T.zs.fillna('').str.startswith('colors').sum()); N['z_desi']=int((T.zs=='spectrum (DESI)').sum()); N['z_sdss']=int((T.zs=='spectrum (SDSS)').sum()); N['z_ned']=int(T.zs.fillna('').str.startswith('NED').sum())
N['kpc_n']=int(T.kpc.notna().sum()); N['kpc_med']=f'{T.kpc.median():.0f}'; N['kpc_iq']=[f'{q_(T.kpc,p):.0f}' for p in (.25,.75)]; N['kpc95']=[f'{q_(T.kpc,p):.0f}' for p in (.05,.95)]; N['over100']=int((T.kpc>=100).sum()); N['over100b']=int(((T.kpc>=100)&(T.kpc1>=100)).sum())
N['mag_med']=f1(T.bright.median()); N['mag95']=[f1(q_(T.bright,p)) for p in (.05,.95)]; N['mag_n']=int(T.bright.notna().sum())
N['lookback']=f'{tlook(float(T.z.median())):.1f}'; N['two']=TWO_; N['f2n'],N['f2ok']=int((T.b2!='').sum()),int((T.s2>=5).sum()); N['onef']=int((~T.bands.str.contains(r"\+")).sum()); N['threef']=int((T.bands.str.count(r'\+')==2).sum()); N['twof']=int((T.bands.str.count(r'\+')==1).sum())
N['lev25']=int((T.lev==25).sum()); N['hand']=int(T.hand.sum()); N['stars']=int((T.star>0).sum()); N['spots']=int(T.sep2.notna().sum()); N['spots_med']=f1(T.sep2.median())
N['second']=int(T.znote.str.startswith('A second').sum()); N['twoest']=int(T.znote.str.startswith('Two').sum()); N['known']=int(T.cred.notna().sum()); N['area']=f'{F7_.area_square_degrees.astype(float).sum():.1f}'; N['fields']=len(F7_)
z0_=T0_.zs.reindex(T.index); nz=T[T.z.isna()&(T.znote.str.startswith('Two')==False)]; N['noentry']=int(sum(Z2[int(g)][2]=='' for g in nz.index)); N['unc']=int(sum(Z2[int(g)][2]=='colors too uncertain' for g in nz.index)); 
N['S'],N['Z']=int((T.runs=='S').sum()),int((T.runs=='Z').sum()); N['mirr']=int((S7.mirrored_in_the_file=='yes').sum()); N['cells']=int(T.cell.nunique()); N['cellsm']=int(T[[PAR.get(int(g))==1 for g in T.index]].cell.nunique())
print(json.dumps(N)); 
KT=[]
for k_,lab,desc in (('hook','Hook','One long bent arm or tail with a free end'),('corner','Corner','Straight arms that meet at an angle, like a V, L, T or X'),('s','S or Z','Long arms or tails at two opposite ends'),('tail','Tail','A head with one straight or nearly straight tail'),('bow','Bow','The whole galaxy is bent, both ends to the same side'),('chain','Chain','Three or more bright knots or galaxies in a row that touch'),('loop','Loop','A band of light round a dark gap that stays open'),('ring','Ring','A closed, or nearly closed, band of light'),('fan','Fan or shell','A wide plume, or sharp shells around a galaxy'),('other','Other','Strange in some other way')):
    x=T[T['shape']==k_]; KT.append([lab,desc,len(x),int((x.look=='clear').sum()),f1(x.len.median()),f'{x.kpc.median():.0f}',f'{x.z.median():.2f}'])
print(KT)
PT_=T.groupby('prog').agg(n=('P','size'),b=('bands',lambda s:Counter('+'.join(s).split('+')).most_common(8))).to_dict('index'); print(PT_)

#%% numfig
PR=pd.read_csv(OUTD+'/tables/pieces_with_redshifts.csv'); apply_figure_style(sizes=(9,8,7)); col='#2F6DB5'; ora='#C2571A'
fig,ax=plt.subplots(2,2,figsize=(6.6,5.3)); fig.subplots_adjust(left=.125,right=.985,top=.955,bottom=.085,wspace=.3,hspace=.36)
a=ax[0,0]; a.hist(T.len,bins=np.geomspace(1.9,60,24),color='#8FB3DB',edgecolor='white',lw=.6); a.set_xscale('log'); a.set_xticks([2,5,10,20,50]); a.set_xticklabels(['2','5','10','20','50']); a.minorticks_off(); m_=T.len.median(); a.axvline(m_,color='#333333',lw=1.,ls='--'); a.set_ylim(0,215); a.set_xlabel('Longest extent on the sky (arcsec)'); a.set_ylabel('Number of finds'); a.annotate(f'median {m_:.1f}″',(m_,209),xytext=(5,0),textcoords='offset points',fontsize=8,va='top',color='#333333'); a.set_xlim(1.8,65); panel_letter(a,'a')
b=ax[0,1]; q=T[T.kpc.notna()]; sp=~q.zs.str.startswith('colors'); b.scatter(q[~sp].z,q[~sp].kpc,s=8,color=col,alpha=.4,lw=0,label='from colors'); b.scatter(q[sp].z,q[sp].kpc,s=16,marker='^',color=ora,lw=0,label='from a spectrum or NED'); zz_=np.linspace(.03,1.45,200)
for e_ in (3,10): b.plot(zz_,[e_*kpc_as(x) for x in zz_],color='#777777',lw=.9,ls=(0,(4,3))); b.text(1.45,e_*kpc_as(1.45)+2,f'{e_}″',fontsize=8,color='#555555',ha='right',va='bottom')
b.set_xlim(0,1.46); b.set_ylim(0,168); b.set_xlabel('Redshift'); b.set_ylabel('Longest extent (kpc)'); b.legend(loc='upper left',handletextpad=.2,borderaxespad=.1); panel_letter(b,'b'); print('in b',len(q),'z above 1.46',int((q.z>1.46).sum()),'spectra or NED',int(sp.sum()))
c=ax[1,0]; K_=[(r[0],r[3],r[2]-r[3]) for r in KT][::-1]; y=np.arange(len(K_)); c.barh(y,[r[1] for r in K_],color=col,height=.68,label='passed all three looks'); c.barh(y,[r[2] for r in K_],left=[r[1] for r in K_],color='#BFD3EA',height=.68,label='doubtful'); c.set_yticks(y); c.set_yticklabels([r[0] for r in K_]); c.set_xlabel('Number of finds'); c.set_xlim(0,330); c.legend(loc='lower right',handlelength=1.,handletextpad=.4,borderaxespad=.2); c.set_ylim(-.6,len(y)-.4); panel_letter(c,'c')
d=ax[1,1]; ok_=PR.agree=='yes'; d.plot([0,1.6],[0,1.6],color='#777777',lw=.9,ls=(0,(4,3))); d.scatter(PR[ok_].redshift_1,PR[ok_].redshift_2,s=9,color=col,alpha=.5,lw=0,label=f'agree ({int(ok_.sum())})'); d.scatter(PR[~ok_].redshift_1,PR[~ok_].redshift_2,s=14,marker='x',color=ora,lw=.9,label=f'disagree ({int((~ok_).sum())})'); d.set_xlim(0,1.6); d.set_ylim(0,1.6); d.set_xlabel('Redshift of the first piece'); d.set_ylabel('Redshift of the second piece'); d.legend(loc='lower right',handletextpad=.2,borderaxespad=.1); panel_letter(d,'d'); print('outside d',int(((PR.redshift_1>1.6)|(PR.redshift_2>1.6)).sum()))
# Shows: shape_numbers.png: Four charts. Extent on the sky: histogram, median 5.4 arcseconds. Extent against redshift: scatter. Number of finds of each shape, clear and doubtful: 298 corners to 15 others. Redshifts of two pieces of one shape: 197 agree, 51 disagree.
# Methods: shape_numbers.png
# 1. Outline each shape where its smoothed light falls to 25.0 magnitudes per square arcsecond, or at a brighter level where noise, a star or a neighbor asks for it, leave out stars, and take the longest distance across it.
# 2. Turn it into kiloparsecs with a redshift from DESI, SDSS or NED, otherwise with the estimate from colors of the Legacy Surveys; leave out estimates that contradict each other or are too rough.
# 3. Call a find clear if the third look said yes, and doubtful if it said maybe.
# 4. For shapes that the Legacy Surveys catalog cuts into pieces, take the two pieces nearest to the middle; they agree if their estimates differ by less than twice the joint error or by less than 0.1(1 + z).
fig.savefig(EXS+'shape_numbers.png',dpi=300); check_figure(fig,EXS+'shape_numbers.png',final_width_in=6.7,min_pt=7,pictures=False); plt.close(fig)

fig,ax=plt.subplots(2,2,figsize=(6.6,5.4)); fig.subplots_adjust(left=.125,right=.965,top=.945,bottom=.085,wspace=.32,hspace=.42)
a=ax[0,0]; a.hist(T.len,bins=np.geomspace(1.9,60,24),color='#8FB3DB',edgecolor='white',lw=.6); a.set_xscale('log'); a.set_xticks([2,5,10,20,50]); a.set_xticklabels(['2','5','10','20','50']); a.minorticks_off(); a.axvline(m_,color='#333333',lw=1.,ls='--'); a.set_ylim(0,215); a.set_xlabel('Longest extent on the sky (arcsec)'); a.set_ylabel('Number of finds'); a.annotate(f'median {m_:.1f}″',(m_,209),xytext=(5,0),textcoords='offset points',fontsize=8,va='top',color='#333333'); a.set_xlim(1.8,65); panel_letter(a,'a')
b=ax[0,1]; b.scatter(q[~sp].z,q[~sp].kpc,s=8,color=col,alpha=.4,lw=0,label='from colors'); b.scatter(q[sp].z,q[sp].kpc,s=16,marker='^',color=ora,lw=0,label='from a spectrum or NED')
for e_ in (3,10): b.plot(zz_,[e_*kpc_as(x) for x in zz_],color='#777777',lw=.9,ls=(0,(4,3))); b.text(1.475,e_*kpc_as(1.45),f'{e_}″',fontsize=8,color='#555555',ha='left',va='center',clip_on=False)
b.set_xlim(0,1.46); b.set_ylim(0,160); b.set_xlabel('Redshift'); b.set_ylabel('Longest extent (kpc)'); b.legend(loc='lower left',bbox_to_anchor=(-.02,.985),ncols=2,handletextpad=.1,columnspacing=.8,borderaxespad=0.); panel_letter(b,'b')
c=ax[1,0]; c.barh(y,[r[1] for r in K_],color=col,height=.68,label='passed all three looks'); c.barh(y,[r[2] for r in K_],left=[r[1] for r in K_],color='#BFD3EA',height=.68,label='doubtful'); c.set_yticks(y); c.set_yticklabels([r[0] for r in K_]); c.set_xlabel('Number of finds'); c.set_xlim(0,330); c.legend(loc='lower right',handlelength=1.,handletextpad=.4,borderaxespad=.2); c.set_ylim(-.6,len(y)-.4); panel_letter(c,'c')
d=ax[1,1]; d.plot([0,1.6],[0,1.6],color='#777777',lw=.9,ls=(0,(4,3))); d.scatter(PR[ok_].redshift_1,PR[ok_].redshift_2,s=9,color=col,alpha=.5,lw=0,label=f'agree ({int(ok_.sum())})'); d.scatter(PR[~ok_].redshift_1,PR[~ok_].redshift_2,s=14,marker='x',color=ora,lw=.9,label=f'disagree ({int((~ok_).sum())})'); d.set_xlim(0,1.6); d.set_ylim(0,1.6); d.set_xlabel('Redshift of the first piece'); d.set_ylabel('Redshift of the second piece'); d.legend(loc='lower left',bbox_to_anchor=(-.02,.985),ncols=2,handletextpad=.1,columnspacing=.8,borderaxespad=0.); panel_letter(d,'d')
# Shows: shape_numbers.png: Four charts. Extent on the sky: histogram, median 5.4 arcseconds. Extent against redshift: scatter. Number of finds of each shape, clear and doubtful: 298 corners to 15 others. Redshifts of two pieces of one shape: 197 agree, 51 disagree.
# Changed: The legends of the two scatter plots stand above the plots.
# Methods: shape_numbers.png
# 1. Outline each shape where its smoothed light falls to 25.0 magnitudes per square arcsecond, or at a brighter level where noise, a star or a neighbor asks for it, leave out stars, and take the longest distance across it.
# 2. Turn it into kiloparsecs with a redshift from DESI, SDSS or NED, otherwise with the estimate from colors of the Legacy Surveys; leave out estimates that contradict each other or are too rough.
# 3. Call a find clear if the third look said yes, and doubtful if it said maybe.
# 4. For shapes that the Legacy Surveys catalog cuts into pieces, take the two pieces nearest to the middle; they agree if their estimates differ by less than twice the joint error or by less than 0.1(1 + z).
fig.savefig(EXS+'shape_numbers.png',dpi=300); check_figure(fig,EXS+'shape_numbers.png',final_width_in=6.7,min_pt=7,pictures=False); plt.close(fig)

#%% atlas
# Shows: shape_atlas_1.jpg: The first 120 of the 1,302 finds in order of right ascension: color pictures in rows of ten, each with the number of the find and a bar two arcseconds long. shape_atlas_2.jpg to shape_atlas_11.jpg: the finds that follow, in the same way.
# Methods: shape_atlas_1.jpg
# 1. Cut each galaxy out of the public Roman mosaics in up to three filters, and turn the cells that are stored mirrored, so that east is left everywhere.
# 2. Make a color picture with the longest wavelength as red and the shortest as blue; pictures with one filter are gray.
# 3. Set the scale of each picture by the light of the shape itself, on a scale that brings out faint outer light.
# 4. Sort by right ascension, 120 finds to a plate.
fA=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf',29); C_=210; gp=4; PLT=[list(range(N0+k,min(N0+k+120,N1_+1))) for k in range(0,len(T),120)]; print(len(PLT),[len(p) for p in PLT]); t0=time.time(); szs=[]
for k,ps in enumerate(PLT):
    nr=-(-len(ps)//10); A=Image.new('RGB',(10*C_,nr*C_),(255,255,255)); DR=ImageDraw.Draw(A)
    for a,p in enumerate(ps):
        g=g_of[p]; im,w=pic(g,C_-gp); x0,y0=(a%10)*C_+gp//2,(a//10)*C_+gp//2; A.paste(bar(Image.fromarray(im),w,2.0,th=5),(x0,y0)); DR.text((x0+7,y0+3),str(p),font=fA,fill=(255,255,255),stroke_width=3,stroke_fill=(0,0,0))
    f=EXS+f'shape_atlas_{k+1}.jpg'; A.save(f,quality=84,dpi=(300,300)); szs.append(round(os.path.getsize(f)/1e6,2))
print(szs,round(time.time()-t0),'s')

#%% mix
PR['g']=[g_of[int(s[7:])] for s in PR.number]; PR['shape']=[T['shape'][g] for g in PR.g]; PR['look']=[T.look[g] for g in PR.g]; PR['ok']=(PR.agree=='yes'); PR['rnd']=rand
def mix(x): 
    a,r=x.ok.mean(),x.rnd.mean(); return len(x),int(x.ok.sum()),round(100*a),round(100*r),round(100*(a-r)/(1-r))
print({k:mix(v) for k,v in PR.groupby('shape')}); print({k:mix(v) for k,v in PR.groupby('look')})
bent=PR[PR['shape'].isin(['hook','s','tail','bow','loop','ring','fan'])]; crn=PR[PR['shape'].isin(['corner','chain'])]; print('bent',mix(bent),'corner+chain',mix(crn))
def bo(x): return [round(100*np.percentile([ (lambda q:(q.ok.mean()-q.rnd.mean())/(1-q.rnd.mean()))(x.sample(len(x),replace=True,random_state=i)) for i in range(1500)],p)) for p in (2.5,97.5)]
print('95%',bo(bent),bo(crn))
from scipy.stats import binomtest; print('S or Z',binomtest(102,200).pvalue)
print('S/Z by mirrored cells',pd.crosstab(T[T['shape']=='s'].runs,[PAR.get(int(g))==1 for g in T[T['shape']=='s'].index]).to_dict())
print('median length by look',T.groupby('look').len.median().to_dict(),'mag',T.groupby('look').bright.median().to_dict())
e_=[(o['typ']) for g in T.index for o in N7.get(g,[])[:0]]; print('NED within 4 arcsec',int((S7.name_in_ned!='').sum()),'none',int((S7.name_in_ned=='').sum()))
print('len by hand etc', (T.len>10).sum(), (T.len>20).sum(), 'kpc under 20',(T.kpc<20).sum())
q=T[T['shape'].isin(['hook','tail'])]; print('hooks and tails kpc',q.kpc.quantile([.25,.5,.75]).round(0).tolist())
print('longest on the sky',[(int(r.P),r.len,r.kpc) for g,r in T.sort_values('len',ascending=False).head(6).iterrows()])
print('largest redshift',T.sort_values('z',ascending=False)[['P','z','ze','shape']].head(3).values.tolist())

#%% paper
# numbers and tables for paper VII
P7='/home/claude/work/kit/paper7'; os.makedirs(P7+'/figs',exist_ok=True)
lk_=KI.loc[Q[Q.kind=='new'].index].prog; grp={'1009':['1009','1093'],'1012, 1015, 1042':['1012','1015','1042'],'1020':['1020'],'1023':['1023'],'1055':['1055'],'1062':['1062'],'1083':['1083'],'1084':['1084'],'1089':['1089']}
FT_=['F062','F087','F106','F129','F146','F158','F184']; PRG=[]
for nm,ps in grp.items():
    q=T[T.prog.isin(ps)]; k=sorted(set(q.fieldrow)); ar=float(sum(FA.area.iloc[i] for i in k)); cons=[]; 
    for i in k:
        c_=FA.con.iloc[i].replace('Pisces Austrinus','Piscis Austrinus'); cons.append(c_)
    cc=Counter(cons); bs=[f for f in FT_ if q.bands.str.contains(f).any()]; PRG.append([nm if nm!='1009' else '1009, 1093',len(k),f'{ar:.2f}',', '.join(f'{c} ({n})' if n>1 else c for c,n in cc.items()),', '.join(bs),int(lk_.isin(ps).sum()),len(q)])
print(PRG, sum(r[1] for r in PRG),sum(float(r[2]) for r in PRG),sum(r[5] for r in PRG),sum(r[6] for r in PRG))
th=th3; TST=[['Ordinary galaxies',115,2,2,1,f"0 / {th['ordinary']['maybe']} / {th['ordinary']['no']}"],['Odd galaxies of Data Release 1',30,22,22,20,f"{th['round1']['yes']} / {th['round1']['maybe']} / {th['round1']['no']}"],['Published lens candidates',20,7,6,5,'–'],['Chosen galaxies that one copy had called strange','','','','',f"{th['one']['yes']} / {th['one']['maybe']} / {th['one']['no']}"],['Chosen galaxies that neither copy had called strange','','','','',f"{th['none']['yes']} / {th['none']['maybe']} / {th['none']['no']}"]]
CRG=json.load(open('/home/claude/work/rev7/p_map.json'))
KNO=[]
for g,r in T[T.cred.notna()].iterrows():
    KNO.append([f"{int(r.P)}",r['shape'],[[x[0],x[1],x[2],x[3]] for x in r.cred]])
sh={'s':None,'fan':'fan'}
ALL=[]
for g,r in T.iterrows():
    w=(r.runs if r.runs in('S','Z') else 'S/Z') if r['shape']=='s' else r['shape']; w+='' if r.look=='clear' else '?'
    z='' if not np.isfinite(r.z) else f'{r.z:.2f}'+('s' if r.zs.startswith('spectrum') else 'n' if r.zs.startswith('NED') else '')
    m=('K' if r.cred else '')+('L' if r.nl>=2 else '')+('P' if r.znote.startswith(('A second','Two')) else ''); ALL.append([str(int(r.P)),f'{r.ra:.4f}',f'{r.dec:+.4f}'.replace('-','−'),w,f1(r.len),z or '–',m])
N.update(bent=dict(zip(('n','ok','pa','pr','true'),mix(bent))),crn=dict(zip(('n','ok','pa','pr','true'),mix(crn))),bent_ci=bo(bent),crn_ci=bo(crn),clr=dict(zip(('n','ok','pa','pr','true'),mix(PR[PR.look=='clear']))),dbt=dict(zip(('n','ok','pa','pr','true'),mix(PR[PR.look=='doubtful']))),plates=[[p[0],p[-1]] for p in PLT],ned=int((S7.name_in_ned!='').sum()),over10=int((T.len>10).sum()),programs=len(grp),lensall=int((T.nl==3).sum()),lenstwo=int((T.nl==2).sum()),lens_known=int(sum(1 for g in T.index if T.nl[g]>=2 and any('lens' in x[0].lower() for x in (CRg.get(g) or [])))))
LSH=lambda k: [int(p) for p in T[T.nl==k].P]
N.update(trails=6,starfront=4,onefilter=1,second_entries=15,third=dict(yes=976,maybe=352,no=6),lens3=LSH(3),lens2=LSH(2),lens1=len(LSH(1)))
N['p']=dict(zip('ring bead bridge zwicky arms s697 s434 hook pair loop fan shell nucleus anchor two wave ring2 polar star lens'.split(),CLO)); N['big']=[[int(r.P),f'{r.kpc:.0f}',f'{r.kpc1:.0f}',f'{r.z:.2f}'] for g,r in T[T.kpc>=100].sort_values('kpc',ascending=False).iterrows()]; N['over10']=int((T.len>10).sum()); N['over20']=int((T.len>20).sum()); N['necks']=int((T.len1<.9*T.len).sum()); N['necks_n']=int(T.len1.notna().sum())
Fd=F7_.copy(); Fd['d']=Fd.finds.astype(int)/Fd.area_square_degrees.astype(float); Fd=Fd.sort_values('d'); ag3=[x for x,y in zip(PR.number,PR.agree) if y=='yes' and T.znote[g_of[int(x[7:])]].startswith('A second')]
N.update(big2=[int(r.P) for g,r in T[(T.kpc>=100)&T.znote.str.startswith('A second')].iterrows()],agree3=len(ag3),ringed=int(pmap[2837]),dens=[[f'{r.d:.0f}',r.constellation,r.roman_programs] for r in (Fd.iloc[0],Fd.iloc[-1])],near100=[[int(r.P),f'{r.kpc:.1f}'] for g,r in T[(T.kpc>=99.5)&(T.kpc<100)].iterrows()])
json.dump(N,open(P7+'/numbers.json','w'),ensure_ascii=False,indent=1); json.dump(dict(programs=PRG,tests=TST,kinds=KT,known=KNO,all=ALL),open(P7+'/tables.json','w'),ensure_ascii=False)
for f in os.listdir(EXS): shutil.copy(EXS+f,P7+'/figs/'+f)
print(len(ALL),len(KNO),N['lensall'],N['lenstwo'],N['lens_known'],sorted(os.listdir(P7+'/figs')))
