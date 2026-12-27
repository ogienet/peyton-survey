"""Tables 2 to 5 of the paper and the tables of the data package, all from .cache/r6/final6.json."""
import os,sys,json,csv; sys.path[:0]=[os.getcwd(),'peyton6']
import numpy as np
F=json.load(open('.cache/r6/final6.json')); N=6; ROMAN='VI'; ORD='sixth'
mi=lambda s:str(s).replace('-','\u2212')
def pos(p): return f"{p[0]:.3f} {p[1]:+.3f}".replace('-','\u2212')
XRAY={111:'17.7\u03c3',173:'0.3\u03c3',25:'1.8\u03c3',306:'3.3\u03c3',360:'8.6\u03c3'}
STEEP={111:[dict(part='all',S=550,g=(197,44),w=None,r=(15.6,4.3),n=(6.0,4.0),al='\u22121.96 \u00b1 0.15')],173:[dict(part='all',S=844,g=(505,48),w=None,r=(32.5,4.5),n=(13.2,4.6),al='\u22121.79 \u00b1 0.08')]}      # one fit for the whole source
PART={25:('two galaxies','band'),306:('patch','arm'),360:('double','arc'),315:('jets','tails')}                      # bright part and rest fitted at once by arms6.py
for n_,nm_ in PART.items():
    z_={x['survey']:x for x in json.load(open('.cache/r6/arms.json')) if x['n']==n_}; q_=[]
    for k_,m_ in zip(('bright','rest'),nm_):
        v_={a:((z_[b][k_]['S'],z_[b][k_]['e']) if b in z_ else None) for a,b in (('w','WENSS'),('r','RACS'),('n','NVSS'))}; e_=z_['NVSS'][k_]
        q_.append(dict(part=m_,S=e_['S144'],g=None,**v_,al=(f"{e_['slope']:.2f} \u00b1 {e_['slope_err']:.2f}" if k_=='bright' else f"< {min(z_[b][k_]['steeper_than'] for b in z_):.1f}").replace('-','\u2212')))
    STEEP[n_]=q_
def c_(v): return '' if v is None else f"{v[0]:.0f} \u00b1 {v[1]:.0f}" if v[0]>=100 else f"{v[0]:.1f} \u00b1 {v[1]:.1f}"
def size(f): return f"{f['size']:.1f}"
def zt(z): return f"{z:.4f}".rstrip('0') if z!=.02 else '0.0200'
def kpc(f): return f"{int(f['mpc']*100+.5+1e-9)*10:,d}" if f['mpc'] else ''
def t2():
    o=["| Find | Likely home galaxy | Redshift | Middle | Glow | Whole | Size | Length | Other telescopes | Evidence |","|:---|:----------------------|:--------|:--------|-----:|--------:|-----:|-------:|:----------------------|:--------|"]
    for f in F:
        if f['kind']!='wide radio glow': continue
        k=f['n']; a,b=sorted((f['S'],f['second']['S'])); wh=f"{a:.0f}\u2013{b:.0f}" if round(a)!=round(b) else f"{a:.0f}"; star='*' if 'colors' in f['zs'] else ''; tel=', '.join(mi(f"{o_['s']} {o_['sig']:.1f}\u03c3") for o_ in f['tel']); obj=f['obj'] if k!=361 else '(a group beside it)'; z=zt(f['z'])+star if f['z'] else '(0.092)'; ln=f"{int(f['mpc']*100+.5+1e-9)/100:.2f}" if f['mpc'] else '(1.41)'
        o.append(f"| {f['no'][7:]} | {obj} | {z} | {pos(f['mid'])} | {f['glow']:.0f} | {wh} | {size(f)} | {ln} | {tel} | {f['ev']} |")
    o+=["","Table: **Table 2.** The 20 wide glows. An asterisk marks redshifts that others estimated from colors. The middle is that of the light, right ascension and declination in degrees. Glow and whole are the light at 144 MHz in millijanskys, without and with the core and the jets of the home galaxy. For the whole the two numbers are our value and that of the second check, the smaller one first. The size is in arcminutes and the length in megaparsecs. For Peyton-R38 light and middle are those of the far lobe, and size and length include the inner double. For Peyton-R52 redshift and length are those that hold if it belongs to the group beside it, and for Peyton-R53 the size covers both glows."]
    return '\n'.join(o)
SHORT={409:'Thin double in a stretched S',490:'Straight jet, two wide lobes',269:'One bright end, one dim cloud',180:'Two dim arms on one side',548:'Two curved lobes in an open V',450:'Two unequal jets in an arch',166:'Long, thin tail',111:'Ragged patch in Abell 1809',173:'Two lobes with side wings',25:'Band past two galaxies',306:'Curved cloud around UGC 10853',360:'Arc beside an old double',315:'Two long tails from IC 257',347:'Two lobes that form a ring',257:'Streaked tail with a thin arm',97:'Jet that folds back',28:'IC 5180, jets in a long S',145:'Sharp bend with a winding tail',243:'Straight, thin band',124:'Haze around the blazar I Zw 187'}
def odd(f):
    n=f['n']
    if n==111: return '< 14','< \u22121.56'
    if n==173: return '13.2 \u00b1 4.6','\u22121.79 \u00b1 0.08'
    return f"{f['S14']:,.1f} \u00b1 {f['e14']:.1f}",mi(f"{f['alpha']:.2f} \u00b1 {f['ealpha']:.2f}")
def t3():
    o=["| Find | What it looks like | R.A. | Dec. | 144 MHz | 1.4 GHz | Spectral index | Size | Redshift | Length |","|:----|:------------------------------|:--------|:--------|---------:|--------------:|--------------:|-----:|---------:|--------:|"]
    for f in F:
        if f['kind']=='wide radio glow': continue
        r,d=pos(f['pos']).split(); s,a=odd(f); star='*' if 'colors' in f['zs'] else ''; z=zt(f['z'])+star if f['z'] else ''; o.append(f"| {f['no'][7:]} | {SHORT[f['n']]} | {r} | {d} | {f['S']:,.0f} | {s} | {a} | {size(f)} | {z} | {kpc(f)} |")
    o+=["","Table: **Table 3.** The 20 odd shapes and steep clouds. Positions are in degrees, those of the likely home galaxy or, for Peyton-R65, of the middle of the light. The light at 144 MHz and 1.4 GHz is in millijanskys. The size is the longest extent on the sky in arcminutes, and the length is in kiloparsecs, rounded to ten. An asterisk marks redshifts that others estimated from colors. The spectral index is the slope between 144 MHz and 1.4 GHz. \"<\" marks a limit from the measured value plus twice its error. For Peyton-R66 the light at 1.4 GHz and the index come from the fits of Table 4, because a bright source lies on it. The evidence is strong for all 20. Names of the home galaxies and more notes are in the catalog of the data package."]
    return '\n'.join(o)
def t4():
    o=["| Find | Part | 144 MHz | 200 MHz | 325 MHz | 888 MHz | 1.4 GHz | Slope | X-rays |","|:-----|:-------------|--------:|--------:|--------:|--------:|--------:|:-------------|:-----------|"]
    for f in F:
        if f['n'] in STEEP and f['n'] in XRAY:
            for i,s in enumerate(STEEP[f['n']]): o.append(f"| {f['no'][7:] if not i else ''} | {s['part']} | {s['S']:.0f} | {c_(s['g'])} | {c_(s['w'])} | {c_(s['r'])} | {c_(s['n'])} | {s['al']} | {XRAY[f['n']] if not i else ''} |")
    o+=["","Table: **Table 4.** Light of the five steep clouds in millijanskys, from fits of LOFAR's picture to GLEAM (200 MHz), WENSS (325 MHz), RACS (888 MHz) and NVSS (1.4 GHz). For Peyton-R67, R68 and R69 the bright part and the rest were fitted at once. For Peyton-R65 and R66 the light at 144 MHz was measured like that of the wide glows, out to a fainter outline, and is 11 and 8 percent higher than in Table 3. The errors are the scatter of copies laid on other places. The slope runs from 144 MHz to 888 MHz for Peyton-R65, through all points for R66 and to 1.4 GHz for the bright parts of the others. \"<\" marks a limit from the value plus twice its error, at 888 MHz for the band and at 1.4 GHz for the arm and the arc. X-rays are ROSAT's signal at the place of the whole source, in units of the scatter of 300 circles of the same size beside it. For Peyton-R68 11 of these circles are as high, for R69 5 and for R65 none."]
    return '\n'.join(o)
KNOWN=[("WHL J002056.4+221752, around NGC 80","Radio light in a group of galaxies","Hoang et al. 2022","5.29","22.34"),("Patch west of Abell 1889","Relic of a galaxy cluster","Hoang et al. 2022","214.05","30.82"),("UGC 10097","Wide, faint lobes of a galaxy","Capetti et al. 2022","238.91","47.855"),("Patch near 269.46 +41.74","Southwestern lobe of the giant J175841.29+415638.0","Oei et al. 2023","269.461","41.737"),("WISEA J070037.59+222941.6","Bent radio galaxy","Proctor 2016","105.157","22.495"),("WISEA J084433.41+260615.2","Bent radio galaxy","Lao et al. 2025, and older lists","131.139","26.104"),("2MASX J14401795+0556341","Bent radio galaxy","Proctor 2016; Miraghaei & Best 2017","220.075","5.943"),("B2 1350+33","Bent radio galaxy","Proctor 2016; Miraghaei & Best 2017; Horton et al. 2025","208.259","33.091"),("MCG +08-22-064a and WISEA J120455.03+483257.3","Two radio galaxies that overlap","Proctor 2011; Missaglia et al. 2019; Horton et al. 2025","181.197","48.570"),("WISEA J153209.70+585418.4","Bent radio galaxy","Horton et al. 2025; Lao et al. 2025","233.040","58.905"),("MRC 0425+116","Bent radio galaxy","Proctor 2016","67.114","11.775")]
def t5():
    o=["| Object | What it is | First report |","|:------------------------------------------|:-----------------------------------|:------------------------------------------|"]+[f"| {a} | {b} | {c} |" for a,b,c,_,_ in KNOWN]+["","Table: **Table 5.** Known objects that the search found again."]; return '\n'.join(o)
def paper(out):
    t=open('peyton6/paper/text6.md',encoding='utf-8').read()
    for k,v in (('@T2@',t2()),('@T3@',t3()),('@T4@',t4()),('@T5@',t5()),('@N@',str(N)),('@PAPERS@',open('peyton6/papers6.txt').read().strip()),('@ORD@',ORD)): assert k in t,k; t=t.replace(k,v)
    open(out,'w',encoding='utf-8').write(t); return len(t)
if __name__=='__main__':
    os.makedirs('peyton6/paper/source',exist_ok=True); print(paper('peyton6/paper/source/paper.md')); print(t2()); print(t3()); print(t4())
