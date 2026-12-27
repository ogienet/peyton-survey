"""Peyton Survey VIII (field in Reticulum, Roman F146 with Euclid VIS): everything that a fresh kernel needs.
Use: import round8 as E; D = E.load()   (D.R8 list of places, D.P8 the chosen ones with their place in the ranking, D.RW cutouts by number, D.mir mirrored or not)
A cutout has bands ['f146','vis'] (or ['f146'] alone); 'vis' is Euclid's picture on Roman's pixel grid. All pictures are turned north up, east left by mirror=True for mirrored cells."""
import os, glob, json, pickle, types, numpy as np, pandas as pd, cv2
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from PIL import Image, ImageDraw
import measure as RR
from measure import xyz, asec, disk, main, hull, outline, light, mag, peaks, rstar, PXA, ZP_SB, ZP_PIX, FN, E8
RMB = 'cache'; WK = 'cache'
WL = {'vis': .71, 'f062': .62, 'f087': .87, 'f106': 1.06, 'f129': 1.29, 'f146': 1.46, 'f158': 1.58, 'f184': 1.84, 'f213': 2.13}
W3 = {'vis': 2.4, 'f062': 2.3, 'f087': 1.6, 'f106': 1.3, 'f129': 1.12, 'f146': 1.15, 'f158': 1.0, 'f184': .95, 'f213': .95}
KINDS = ('ring', 'loop', 'hook', 's', 'z', 'tail', 'corner', 'bow', 'fan', 'chain', 'other')


def join(r, v):
    """Roman's cutout and Euclid's in one"""
    if v is None or v['bad'] > .35: return r
    return dict(r, bands=['f146', 'vis'], raw=[r['raw'][0], v['raw']], noise=[r['noise'][0], v['noise']], keys=[r['keys'][0], v['key']])


def empty(r):
    a = r['raw'][0]; h = r['h']; return np.isnan(a[h-20:h+20, h-20:h+20]).mean() > .3


def stack(r):
    """bands from red to blue, white-balanced; missing pixels become zero"""
    o = sorted(range(len(r['bands'])), key=lambda j: -WL[r['bands'][j]]); I = [np.nan_to_num(r['raw'][j])*W3[r['bands'][j]] for j in o]; n = [r['noise'][j]*W3[r['bands'][j]] for j in o]; return I, n, [r['bands'][j] for j in o]


def color(r, S=152, frac=.72, Q=8., k=9., div=20., hue=1.1, black=.9, sm=.7, cs=1.6, peak_q=92, mirror=False, w=None):
    """color picture, north up, east left (mirror=True for a mirrored cell): brightness from all bands (noisier bands count less), hue from smoothed ones; w: width in arcseconds"""
    I, n, b = stack(r); H = r['h']; h = int(max(40, round(H*frac))) if w is None else int(min(H, round(w/2/PXA))); I = [a[H-h:H+h, H-h:H+h] for a in I]
    ip = cv2.INTER_AREA if 2*h > S else cv2.INTER_CUBIC; g = 2*h/S; C = []
    for a in I:
        if g < 1.6: a = cv2.GaussianBlur(a, (0, 0), sm+.25/max(g, .4))
        C.append(cv2.resize(a, (S, S), interpolation=ip))
    w_ = np.array([1/x for x in n]); w_ /= w_.sum()
    H3 = [C[0]]*3 if len(C) == 1 else [C[0], (C[0]+C[1])/2, C[1]] if len(C) == 2 else C[:3]; hue = 0 if len(C) == 1 else hue
    L = sum(c*x for c, x in zip(C, w_)); z = np.r_[L[:6].ravel(), L[-6:].ravel(), L[:, :6].ravel(), L[:, -6:].ravel()]; md = np.median(z); m = 1.4826*np.median(np.abs(z-md))+1e-9; m = min(m, float(np.sqrt(np.sum((w_*np.array(n))**2)))*1.5)
    c = S//2; q = max(6, S//12); pk = np.percentile(L[c-q:c+q, c-q:c+q], peak_q); st = max(k*m, pk/div); v = np.arcsinh(Q*np.maximum(L-black*m, 0)/st)/np.arcsinh(Q*max(pk, 2.5*st)/st)
    T = np.stack([cv2.GaussianBlur(x, (0, 0), cs) for x in H3], -1); hm = T.mean(-1); t = np.clip(T/np.maximum(hm, 3*m)[..., None], 0, 2.4); wt = np.clip((hm-2.*m)/(6*m), 0, 1)[..., None]; t = 1+(t-1)*hue*wt
    X = v[..., None]*t*.93+.02; mx = X.max(-1, keepdims=True); X = np.where(mx > 1, X/mx+(1-1/mx)*.3, X); X = np.flipud(np.clip(X, 0, 1)); X = X[:, ::-1] if mirror else X; return (X*255).astype('u1')


def csheet(rs, labels, name, cols=8, S=191, frac=.80, flips=None, q=87, **k):
    A = np.zeros((-(-len(rs)//cols)*S, cols*S, 3), 'u1')
    for a, r in enumerate(rs):
        i = color(r, S-2, frac, mirror=bool(flips is not None and flips[a]), **k); y, x = (a//cols)*S, (a % cols)*S; A[y:y+S-2, x:x+S-2] = i
    A = Image.fromarray(A); D_ = ImageDraw.Draw(A)
    for a, l in enumerate(labels): D_.text(((a % cols)*S+3, (a//cols)*S+2), str(l), font=FN, fill=(255, 255, 255), stroke_width=2, stroke_fill=(0, 0, 0))
    A.save(name, quality=q)


def load():
    D = types.SimpleNamespace(); D.R8 = pd.read_pickle(RMB+'/ret_list.pkl'); D.KEY8, D.K8, D.P8 = pickle.load(open(WK+'/look8_key.pkl', 'rb')); D.ORD8, D.ctl7 = pickle.load(open(RMB+'/ctl8.pkl', 'rb'))
    J = {v['g']: np.array(v['J']) for v in pickle.load(open(RMB+'/v8.pkl', 'rb'))}; D.J = J; D.mir = {g: bool(np.linalg.det(j) > 0) for g, j in J.items()}
    R1 = {r['g']: r for f in glob.glob(RMB+'/cand8/*.pkl') for r in pickle.load(open(f, 'rb')) if len(r['raw'])}; V1 = pickle.load(open(RMB+'/vis8.pkl', 'rb')); D.RW = {g: join(r, V1.get(g)) for g, r in R1.items()}
    return D


def readlook(files, key):
    """answers of one look: number g -> word; the words of pictures that were shown mirrored are turned back (s and z)"""
    r = {}; done = set()
    for f in files:
        for s, v in json.load(open(f)).items():
            done.add(int(s.split('_')[1]))
            for k in KINDS:
                for n in v.get(k, []): r[int(n)] = k
    K = key.copy(); K['w'] = [r.get(int(n)) for n in K.n]; K['w'] = [({'s': 'z', 'z': 's'}.get(w, w) if m else w) for w, m in zip(K.w, K.shown_mirrored)]; return K, done
