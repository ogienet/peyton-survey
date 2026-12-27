
"""second_check_wide.py -- second, independent check of 22 places with wide faint radio light (LoTSS DR3, 144 MHz).
Written from scratch; reads only .cache/check6/places_wide.csv and the public servers."""
import os, sys, json, time, io, re, warnings
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings('ignore')
OUT = '.cache/check6/wide/'
PLACES = '.cache/check6/places_wide.csv'
S = requests.Session()
S.headers['User-Agent'] = 'python-requests (sky image check)'

def places():
    return pd.read_csv(PLACES)

def get(url, path, tries=3, timeout=180, check=None):
    """fetch url to path (kept if there already); returns (ok, note)"""
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return True, 'cached'
    note = ''
    for t in range(tries):
        try:
            r = S.get(url, timeout=timeout)
            if r.status_code == 200 and (check is None or check(r.content)):
                with open(path, 'wb') as f:
                    f.write(r.content)
                return True, '%d bytes' % len(r.content)
            note = 'HTTP %d, %d bytes: %r' % (r.status_code, len(r.content), r.content[:120])
            if r.status_code in (401, 403, 404):
                break
        except Exception as e:
            note = type(e).__name__ + ': ' + str(e)[:160]
        time.sleep(3 * (t + 1))
    return False, note

def isfits(b):
    return b[:6] == b'SIMPLE'

def lofar_url(kind, ra, dec, size):
    f = {'low': 'dr3-low-cutout.fits', 'high': 'dr3-cutout.fits'}[kind]
    return 'https://lofar-surveys.org/%s?pos=%.5f%%20%+.5f&size=%.1f' % (f, ra, dec, size)

def pix_beam(h):
    """pixel size (arcsec), beam major, minor (arcsec), beam area in pixels"""
    dx = abs(h.get('CDELT1', h.get('CD1_1', 0))) * 3600
    dy = abs(h.get('CDELT2', h.get('CD2_2', 0))) * 3600
    bmaj, bmin = h['BMAJ'] * 3600, h['BMIN'] * 3600
    return dx, bmaj, bmin, np.pi * bmaj * bmin / (4 * np.log(2)) / (dx * dy)


# ---------------------------------------------------------------- SkyView (one request at a time, patient)
def skyview(survey, ra, dec, size_deg, pixels, path, tries=12):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return True, 'cached'
    url = ('https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl?Position=%.5f,%.5f&Survey=%s&Return=FITS&Pixels=%d&Size=%.3f'
           % (ra, dec, survey, pixels, size_deg))
    note = ''
    for t in range(tries):
        try:
            r = S.get(url, timeout=240)
            if r.content[:6] == b'SIMPLE':
                with open(path, 'wb') as f:
                    f.write(r.content)
                return True, '%d bytes' % len(r.content)
            note = 'HTTP %d %r' % (r.status_code, re.sub(rb'<[^>]+>', b' ', r.content[:500])[:200])
            if r.status_code in (401, 403, 404):
                break
        except Exception as e:
            note = type(e).__name__ + ': ' + str(e)[:160]
        time.sleep(15)
    return False, note


# ---------------------------------------------------------------- maps
from scipy import ndimage as ndi
FW = 2 * np.sqrt(2 * np.log(2))

class Map:
    """a radio map with sky offsets (arcmin, x to the east, y to the north) from the place"""
    def __init__(self, path, ra0, dec0, bmaj=None):
        with fits.open(path) as hd:
            self.h = hd[0].header.copy(); d = np.squeeze(hd[0].data).astype(float)
        bad = ~np.isfinite(d)
        if bad.any() and bad.mean() < 0.3:
            ind = ndi.distance_transform_edt(bad, return_distances=False, return_indices=True); d = d[tuple(ind)]
        self.d = d; self.w = WCS(self.h).celestial
        self.dx = abs(self.h['CDELT1']) * 3600
        b = self.h['BMAJ'] * 3600 if bmaj is None else bmaj
        self.b = b
        self.ba = np.pi * b * b / (4 * np.log(2)) / self.dx ** 2
        self.ra0, self.dec0 = ra0, dec0
        self.x0, self.y0 = [float(v) for v in self.w.wcs_world2pix(ra0, dec0, 0)]
        ny, nx = d.shape
        self.X = -(np.arange(nx) - self.x0) * self.dx / 60.     # east offset, arcmin
        self.Y = (np.arange(ny) - self.y0) * self.dx / 60.
        self.XX, self.YY = np.meshgrid(self.X, self.Y)
        self.rms = robust(d)
    def sky(self, x, y):
        """offsets (arcmin) -> ra, dec"""
        px = self.x0 - np.asarray(x) * 60 / self.dx; py = self.y0 + np.asarray(y) * 60 / self.dx
        return self.w.wcs_pix2world(px, py, 0)
    def off(self, ra, dec):
        px, py = self.w.wcs_world2pix(ra, dec, 0)
        return -(px - self.x0) * self.dx / 60., (py - self.y0) * self.dx / 60.
    def pix(self, ra, dec):
        return self.w.wcs_world2pix(ra, dec, 0)

def robust(d, n=6):
    """width of the noise from the values around the middle (clipped)"""
    v = d[np.isfinite(d)].ravel(); m = np.median(v); s = 1.4826 * np.median(np.abs(v - m))
    for _ in range(n):
        k = np.abs(v - m) < 3 * s
        m = np.median(v[k]); s = np.std(v[k]) * 1.0135
    return s

def smooth(d, dx, b0, b1):
    """from beam b0 to beam b1 (arcsec), Jy/beam kept as Jy per new beam"""
    sig = np.sqrt(b1 ** 2 - b0 ** 2) / FW / dx
    return ndi.gaussian_filter(d, sig, mode='nearest') * (b1 / b0) ** 2


# ---------------------------------------------------------------- Pan-STARRS colour pictures
def ps1jpg(ra, dec, size_arcmin, path, out=900):
    """Pan-STARRS g,r,i colour picture; 0.25 arcsec pixels, scaled to out pixels"""
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return True, 'cached'
    try:
        t = S.get('https://ps1images.stsci.edu/cgi-bin/ps1filenames.py', params=dict(ra=ra, dec=dec, filters='gri'), timeout=120).text
        T = pd.read_csv(io.StringIO(t), sep=r'\s+')
        f = {r['filter']: r.filename for _, r in T.iterrows()}
        px = int(size_arcmin * 60 / 0.25)
        r = S.get('https://ps1images.stsci.edu/cgi-bin/fitscut.cgi', params=dict(red=f['i'], green=f['r'], blue=f['g'], ra=ra, dec=dec, size=px,
                  output_size=out, format='jpg', autoscale='99.5', asinh='True'), timeout=300)
        if r.content[:2] == b'\xff\xd8':
            with open(path, 'wb') as g:
                g.write(r.content)
            return True, '%d bytes' % len(r.content)
        return False, 'HTTP %d %r' % (r.status_code, r.content[:200])
    except Exception as e:
        return False, type(e).__name__ + ': ' + str(e)[:200]


# ---------------------------------------------------------------- catalogues
def viewer_cat(kind, ra, dec, half_arcmin, path):
    """spectra (DESI DR1, SDSS) or photometric redshifts from the Legacy Survey viewer; box of +-half_arcmin"""
    base = {'desi': 'desi-spec-dr1', 'sdss': 'spec', 'photoz': 'photoz-dr9'}[kind]
    dr = half_arcmin / 60. / np.cos(np.radians(dec)); dd = half_arcmin / 60.
    u = 'https://www.legacysurvey.org/viewer/%s/1/cat.json?ralo=%.5f&rahi=%.5f&declo=%.5f&dechi=%.5f' % (base, ra - dr, ra + dr, dec - dd, dec + dd)
    return get(u, path, tries=5, check=lambda b: b[:1] in (b'{', b'['))

def ned(ra, dec, rad_deg, path):
    q = ("SELECT prefname,prefphytype,ra,dec,z,zunc,zflag,n_crosref FROM NEDTAP.objdir WHERE "
         "CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',%.5f,%.5f,%.4f))=1" % (ra, dec, rad_deg))
    u = 'https://ned.ipac.caltech.edu/tap/sync?QUERY=' + requests.utils.quote(q) + '&LANG=ADQL&REQUEST=doQuery&FORMAT=csv'
    return get(u, path, tries=3, timeout=240, check=lambda b: b[:40].lower().find(b'prefname') >= 0)


# ---------------------------------------------------------------- compact sources in the sharp map
def local_rms(d, box):
    """clipped noise in boxes, interpolated to every pixel"""
    ny, nx = d.shape; gy = max(3, int(round(ny / box))); gx = max(3, int(round(nx / box)))
    ye = np.linspace(0, ny, gy + 1).astype(int); xe = np.linspace(0, nx, gx + 1).astype(int)
    g = np.array([[robust(d[ye[i]:ye[i + 1], xe[j]:xe[j + 1]]) for j in range(gx)] for i in range(gy)])
    yy = (np.arange(ny) + 0.5) / ny * gy - 0.5; xx = (np.arange(nx) + 0.5) / nx * gx - 0.5
    return ndi.map_coordinates(g, np.meshgrid(yy, xx, indexing='ij'), order=1, mode='nearest')

def compact(hi, snr=5.0, edge=3.0, med_arcsec=48.):
    """islands of sharp light in the 6" (9") map: values over a running median (which keeps the wide light);
    returns table, label image, map of the light in the islands"""
    n = int(round(med_arcsec / hi.dx)) | 1
    wide = ndi.median_filter(hi.d[::2, ::2], size=(n // 2) | 1, mode='nearest')
    wide = ndi.zoom(wide, (hi.d.shape[0] / wide.shape[0], hi.d.shape[1] / wide.shape[1]), order=1, mode='nearest', grid_mode=True)
    res = hi.d - wide
    rms = local_rms(res, 150. / hi.dx)
    lab, k = ndi.label(res > edge * rms, structure=np.ones((3, 3)))
    if k == 0:
        return pd.DataFrame(), lab, res * 0, rms, wide
    idx = np.arange(1, k + 1)
    pk = ndi.maximum(res / rms, lab, idx)
    good = idx[pk >= snr]
    keep = np.isin(lab, good)
    lab2, k2 = ndi.label(keep, structure=np.ones((3, 3)))
    grow = int(round(0.6 * hi.b / hi.dx))
    di, ind = ndi.distance_transform_edt(lab2 == 0, return_indices=True)
    lab3 = np.where(di <= grow, lab2[ind[0], ind[1]], 0)
    rows = []
    for i, sl in enumerate(ndi.find_objects(lab3), 1):
        if sl is None:
            continue
        m = lab3[sl] == i; v = res[sl] * m
        j = np.unravel_index(np.argmax(np.where(m, v, -1)), v.shape)
        py, px = sl[0].start + j[0], sl[1].start + j[1]
        S_ = v.sum() / hi.ba
        w = np.clip(v, 0, None); t = w.sum()
        yy, xx = np.mgrid[sl]
        cy, cx = (w * yy).sum() / t, (w * xx).sum() / t
        cxx = (w * (xx - cx) ** 2).sum() / t; cyy = (w * (yy - cy) ** 2).sum() / t; cxy = (w * (xx - cx) * (yy - cy)).sum() / t
        ev = np.linalg.eigvalsh([[cxx, cxy], [cxy, cyy]])
        ra, dec = hi.w.wcs_pix2world(cx, cy, 0)
        rows.append(dict(n=i, ra=float(ra), dec=float(dec), x=-(cx - hi.x0) * hi.dx / 60, y=(cy - hi.y0) * hi.dx / 60,
                         peak_mJy=res[py, px] * 1e3, flux_mJy=S_ * 1e3, snr=res[py, px] / rms[py, px],
                         major=np.sqrt(max(ev[1], 0)) * FW * hi.dx, minor=np.sqrt(max(ev[0], 0)) * FW * hi.dx,
                         xp=-(px - hi.x0) * hi.dx / 60, yp=(py - hi.y0) * hi.dx / 60))
    return pd.DataFrame(rows), lab3, res * (lab3 > 0), rms, wide


# ---------------------------------------------------------------- taking the compact sources out of the 20" map
def templates(lo, hi, lab, cm, ids):
    """each island of the sharp map, blurred to the 20" beam and put on the pixels of the 20" map"""
    sig = np.sqrt(lo.b ** 2 - hi.b ** 2) / FW / hi.dx
    pad = int(4 * sig) + 3
    objs = ndi.find_objects(lab); out = {}
    ny, nx = lo.d.shape
    for i in ids:
        sl = objs[i - 1]
        if sl is None:
            continue
        y0, y1, x0, x1 = sl[0].start - pad, sl[0].stop + pad, sl[1].start - pad, sl[1].stop + pad
        box = np.zeros((y1 - y0, x1 - x0))
        box[pad:-pad, pad:-pad] = np.where(lab[sl] == i, cm[sl], 0)
        box = ndi.gaussian_filter(box, sig, mode='constant') * (lo.b / hi.b) ** 2
        # corners in the low map
        ra, dec = hi.w.wcs_pix2world([x0, x1 - 1], [y0, y1 - 1], 0)
        lx, ly = lo.pix(ra, dec)
        X0, X1 = max(0, int(np.ceil(lx[0]))), min(nx - 1, int(np.floor(lx[1])))
        Y0, Y1 = max(0, int(np.ceil(ly[0]))), min(ny - 1, int(np.floor(ly[1])))
        if X1 <= X0 or Y1 <= Y0:
            continue
        gx, gy = np.arange(X0, X1 + 1), np.arange(Y0, Y1 + 1)
        hx = np.interp(gx, lx, [0, x1 - 1 - x0]); hy = np.interp(gy, ly, [0, y1 - 1 - y0])
        t = ndi.map_coordinates(box, np.meshgrid(hy, hx, indexing='ij'), order=1)
        out[i] = (Y0, X0, t)
    return out

def subtract(lo, hi, lab, cm, T, keep=(), rounds=3):
    """20" map without the compact sources (the islands in keep stay in); strengths fitted in the 20" map for the bright ones"""
    ids = [int(i) for i in T.n if int(i) not in set(keep)]
    tm = templates(lo, hi, lab, cm, ids)
    amp = {i: 1.0 for i in tm}; res = lo.d.copy()
    for i, (y, x, t) in tm.items():
        res[y:y + t.shape[0], x:x + t.shape[1]] -= t
    for _ in range(rounds):
        for i, (y, x, t) in tm.items():
            if t.max() < 10 * lo.rms:
                continue
            sl = (slice(y, y + t.shape[0]), slice(x, x + t.shape[1]))
            data = res[sl] + amp[i] * t
            w = t > 0.03 * t.max(); w = ndi.binary_dilation(w, iterations=2)
            A = np.column_stack([t[w], np.ones(w.sum())])
            a = np.linalg.lstsq(A, data[w], rcond=None)[0][0]
            a = float(np.clip(a, 0.6, 1.6))
            res[sl] = data - a * t; amp[i] = a
    model = lo.d - res
    return res, model, amp


# ---------------------------------------------------------------- one list of galaxies with spectra
def spectra(p, ra0, dec0):
    """galaxies with a spectrum: DESI DR1, SDSS, then NED (spectroscopic flags); one line per galaxy (3 arcsec)"""
    rows = []
    for src in ('desi', 'sdss'):
        f = OUT + p + '_cat_%s.json' % src
        if not os.path.exists(f):
            continue
        j = json.load(open(f))
        for (ra, dec), nm in zip(j.get('rd', []), j.get('name', [])):
            m = re.search(r'z\s*=\s*(-?[\d.]+)', nm)
            if m is None:
                m = re.search(r'\((-?\d\.\d+)\)', nm)
            z = float(m.group(1)) if m else np.nan
            rows.append(dict(src=src.upper(), ra=ra, dec=dec, z=z, name=nm.replace('\n', ' ')[:60]))
    N = pd.read_csv(OUT + p + '_ned.csv'); N.columns = [a.strip().lower() for a in N.columns]
    k = N.z.notna() & N.zflag.astype(str).str.strip().str.startswith('S') & (N.prefphytype.astype(str).str.strip() == 'G')
    for t in N[k].itertuples():
        rows.append(dict(src='NED', ra=t.ra, dec=t.dec, z=t.z, name=t.prefname.strip()))
    T = pd.DataFrame(rows)
    if len(T) == 0:
        return T
    cd = np.cos(np.radians(dec0))
    T['x'] = (T.ra - ra0) * cd * 60; T['y'] = (T.dec - dec0) * 60
    keep = []; used = np.zeros(len(T), bool)
    for i in range(len(T)):
        if used[i]:
            continue
        d = np.hypot(T.x - T.x[i], T.y - T.y[i]) * 60
        used |= (d < 3).values
        keep.append(i)
    return T.loc[keep].reset_index(drop=True)


# ---------------------------------------------------------------- my decisions after looking at the pictures
# islands of the sharp map that belong to the home galaxy itself (core, inner jets): they stay in the light
KEEP = {'W2': [72], 'W3': [98], 'W4': [208], 'W6': [116], 'W7': [87], 'W9': [49], 'W10': [76], 'W11': [108], 'W13': [277],
        'W14': [54], 'W17': [68], 'W19': [92, 98], 'W20': [212], 'W22': [68]}

def cleaned(p, r):
    """20" map without the unrelated compact sources; map, table, strengths"""
    lo = Map(OUT + p + '_low.fits', r.ra_deg, r.dec_deg); hi = Map(OUT + p + '_high.fits', r.ra_deg, r.dec_deg)
    T = pd.read_csv(OUT + p + '_compact.csv'); z = np.load(OUT + p + '_compact.npz')
    res, model, amp = subtract(lo, hi, z['lab'], z['cm'].astype(float), T, keep=KEEP.get(p, []))
    return lo, hi, T, res, model, amp


# ---------------------------------------------------------------- regions drawn by hand (offsets in arcmin, east and north positive)
# the wide light is looked for only inside these corners; they keep neighbours out
REG = {
 'W1': [(2.9,2.9),(0.9,3.1),(-0.6,2.9),(-1.0,1.9),(-3.0,0.6),(-3.5,-1.3),(-2.6,-2.8),(-0.7,-2.3),(0.15,-1.3),(0.15,0.15),(0.4,0.42),(2.2,0.42),(2.9,0.9)],
 'W2': [(4.3,2.0),(2.6,3.2),(1.6,3.2),(0.9,2.0),(-0.9,2.6),(-4.9,1.9),(-4.9,0.2),(-3.4,-2.4),(-1.9,-2.6),(-0.9,-1.0),(0.6,-0.9),(1.0,-2.6),(3.2,-2.6),(3.9,-1.2),(4.3,0)],
 'W3': [(-2.8,9.2),(-4.0,9.0),(-5.5,6.0),(-4.9,3.8),(-3.2,2.2),(-2.2,1.35),(-0.7,1.25),(-0.45,0.4),(-0.9,-1.0),(-2.2,-1.6),(-1.8,-3.0),(-0.4,-4.2),(1.2,-5.2),(2.6,-6.3),(5.9,-6.3),(7.3,-4.4),(6.6,-2.9),(4.3,-3.2),(3.3,-2.6),(3.7,-0.8),(4.15,0.6),(4.0,3.1),(1.6,3.7),(0.2,3.4),(-1.2,5.0),(-1.8,7.0)],
 'W4': [(2.6,2.2),(1.9,3.1),(0.9,4.3),(-0.1,4.9),(-1.9,4.9),(-2.6,4.3),(-4.6,4.3),(-4.9,3.4),(-4.2,1.6),(-2.4,0.2),(-1.2,-0.4),(-1.1,-2.4),(-0.9,-4.4),(-0.1,-5.3),(2.0,-6.9),(4.6,-7.4),(6.2,-6.4),(5.9,-2.3),(4.6,-1.0),(2.4,-0.9),(2.7,1.2)],
 'W5': [(-4.6,3.2),(-3.3,3.9),(-1.9,4.3),(-0.6,3.6),(0.2,2.9),(0.9,2.6),(2.0,2.4),(3.0,1.2),(3.2,-1.5),(3.5,-3.2),(4.6,-5.2),(4.4,-6.4),(3.2,-6.7),(2.0,-5.2),(0.2,-4.4),(0.1,-2.2),(-1.9,-0.9),(-4.4,1.4)],
 'W6': [(7.1,-1.9),(6.5,1.3),(4.6,2.4),(2.0,3.0),(0.4,2.4),(-0.4,1.5),(-1.6,2.4),(-2.5,2.9),(-3.9,1.6),(-5.6,0.4),(-5.7,-1.7),(-4.0,-3.4),(-2.2,-4.7),(-1.3,-5.1),(-0.6,-3.7),(0.2,-2.9),(2.0,-2.9),(3.1,-3.2),(4.0,-2.0),(5.3,-1.6)],
 'W7': [(2.0,5.2),(0.6,5.5),(-0.6,4.8),(-1.6,3.7),(-3.1,3.0),(-3.2,-0.3),(-4.3,-2.2),(-4.3,-4.1),(-3.4,-4.6),(-3.0,-5.3),(-2.5,-5.9),(-1.6,-6.2),(-1.0,-5.2),(0.9,-4.6),(2.0,-2.4),(3.3,-1.8),(3.4,0.6),(2.9,3.6)],
 'W8': [(2.6,4.9),(1.4,4.6),(0.6,3.9),(-1.3,3.5),(-1.9,3.0),(-2.9,1.4),(-4.1,0.6),(-2.9,-2.6),(-2.2,-4.9),(-0.9,-5.6),(1.2,-6.5),(3.8,-6.9),(5.2,-5.0),(5.3,-2.0),(4.6,0.3),(3.1,1.3),(2.9,3.5)],
 'W9': [(1.1,4.9),(-1.4,4.9),(-3.1,4.2),(-3.4,2.2),(-4.4,1.9),(-5.8,1.1),(-5.4,0.0),(-4.0,-0.5),(-1.3,-0.9),(-0.4,-1.6),(0.1,-3.0),(-0.1,-4.2),(1.0,-5.1),(3.6,-4.9),(5.7,-3.5),(5.5,-2.0),(4.1,-0.3),(1.9,0.4),(0.9,1.6)],
 'W10': [(4.9,2.4),(3.0,2.6),(2.6,3.9),(1.2,3.9),(0.3,3.0),(-1.2,4.4),(-2.5,4.0),(-2.4,2.0),(-2.75,1.2),(-2.75,0.3),(-3.3,-0.6),(-3.3,-2.6),(-2.5,-3.6),(-0.5,-4.2),(2.2,-4.1),(4.1,-2.3),(4.5,-1.4),(5.0,0.5)],
 'W11': [(5.2,2.0),(3.0,2.3),(1.4,2.9),(-0.9,3.1),(-2.2,2.3),(-3.4,1.6),(-4.8,0.6),(-4.8,-1.0),(-3.9,-2.9),(-2.0,-3.9),(-0.6,-3.8),(0.3,-2.6),(1.2,-2.3),(3.2,-2.3),(4.5,-2.3),(5.2,-1.0)],
 'W12': [(3.2,4.4),(1.7,5.0),(0.4,5.2),(-0.2,4.6),(-1.0,3.5),(-2.0,3.0),(-2.2,1.8),(-3.2,0.4),(-3.3,-1.6),(-2.0,-3.2),(-0.6,-4.2),(0.9,-3.9),(2.2,-2.0),(2.4,0.4),(2.7,2.0)],
 'W13': [(13.0,0.2),(10.5,1.4),(9.3,2.0),(6.0,2.0),(2.2,-0.2),(0.2,0.0),(-2.0,1.2),(-5.0,2.2),(-9.2,1.4),(-10.8,0.0),(-10.0,-2.6),(-6.0,-3.2),(-2.5,-3.0),(-0.9,-2.9),(0.6,-2.8),(1.9,-3.3),(3.0,-4.0),(5.5,-3.5),(6.6,-3.8),(8.2,-3.2),(13.0,-3.3),(13.0,-1.6)],
 'W14': [(4.9,-3.9),(5.1,-2.0),(3.3,-0.8),(1.3,0.6),(0.0,2.3),(-1.0,3.5),(-2.7,3.5),(-3.4,2.3),(-4.3,1.5),(-4.8,-0.7),(-3.3,-1.0),(-1.9,-1.7),(-0.9,-2.0),(0.5,-3.0),(1.8,-3.2),(3.0,-3.8)],
 'W15': [(3.2,2.3),(2.4,3.3),(0.0,3.2),(-1.9,3.2),(-2.5,2.0),(-3.6,1.0),(-3.3,-1.0),(-4.3,-2.4),(-3.7,-3.3),(-1.3,-3.6),(0.6,-2.7),(1.5,-1.7),(2.5,-1.2),(3.2,-0.5)],
 'W16': [(4.1,3.1),(2.4,3.3),(0.7,4.4),(-0.8,4.1),(-2.6,2.3),(-3.2,0.5),(-4.7,0.3),(-4.6,-1.0),(-3.6,-2.9),(-1.9,-3.7),(0.6,-3.5),(2.4,-4.1),(3.0,-3.4),(2.3,-2.2),(2.0,-0.4),(3.0,0.6),(3.4,1.9)],
 'W17': [(5.0,3.3),(3.0,3.5),(2.2,1.6),(0.1,1.4),(0.3,5.6),(-0.4,6.3),(-2.4,5.7),(-3.6,6.9),(-5.2,6.9),(-6.7,6.0),(-6.0,3.6),(-4.0,2.3),(-1.9,0.4),(-1.2,-1.2),(-1.2,-3.3),(-0.3,-4.4),(2.8,-4.2),(4.0,-3.9),(5.1,-2.9),(5.1,0.0)],
 'W18': [(3.9,3.9),(2.0,4.2),(0.3,3.8),(-0.15,2.3),(0.2,1.0),(0.9,0.2),(0.5,-0.5),(-1.6,-0.4),(-3.1,-1.2),(-3.3,-2.6),(-2.7,-4.4),(-1.2,-4.6),(-0.2,-3.3),(0.9,-1.9),(1.2,-0.4),(1.5,0.3),(3.1,0.8),(3.8,2.4)],
 'W19': [(4.7,2.6),(3.4,3.7),(1.8,3.7),(1.0,2.6),(-1.5,2.0),(-3.2,0.6),(-4.4,-1.2),(-4.3,-2.9),(-3.2,-3.8),(-1.5,-3.2),(0.5,-1.8),(2.3,-1.3),(3.9,-0.2),(4.6,1.0)],
 'W20': [(6.3,7.7),(4.0,8.1),(2.7,6.7),(2.6,4.0),(2.9,1.6),(1.6,1.3),(0.3,0.9),(-1.6,1.5),(-2.1,0.2),(-2.5,-1.2),(-4.9,-1.4),(-5.0,-4.0),(-6.2,-6.3),(-5.2,-8.4),(-3.4,-8.4),(-0.8,-6.3),(0.0,-3.7),(1.2,-2.4),(3.0,-2.0),(3.9,-0.6),(5.2,-0.5),(7.3,0.6),(6.9,1.9),(6.6,4.0)],
 'W21': [(4.5,1.2),(3.3,3.4),(2.0,3.9),(0.3,3.5),(-0.4,3.0),(-1.6,2.6),(-2.6,1.0),(-3.5,0.4),(-4.2,0.7),(-5.5,-0.4),(-5.0,-1.4),(-3.0,-1.8),(-0.8,-1.8),(-0.4,-3.6),(0.6,-3.8),(1.1,-2.8),(2.0,-1.4),(3.9,-0.9),(4.5,0.1)],
 'W22': [(4.9,0.8),(4.0,1.9),(2.6,2.0),(1.6,1.3),(1.0,2.4),(2.6,3.0),(2.9,4.4),(1.9,5.4),(2.1,7.0),(1.4,7.3),(-0.2,6.7),(-1.1,6.7),(-2.3,5.2),(-1.2,4.0),(-1.9,3.0),(-2.3,2.0),(-3.6,1.4),(-3.3,0.6),(-2.0,0.2),(-0.9,-1.5),(-0.2,-2.6),(1.3,-3.3),(2.4,-3.3),(3.8,-2.4),(4.3,-1.0)]}
# spots where a strong unrelated source leaves rests: cut out (x, y, radius) and filled from around when inside the outline
CUT = {'W1': [(1.11,-0.55,0.95),(2.71,0.74,0.45)], 'W3': [(-1.9,0.0,1.0)], 'W4': [(-0.24,3.60,1.05),(-1.07,5.97,1.0),(-4.0,5.0,0.9),(-3.0,5.1,0.8)],
       'W5': [(-1.05,-0.27,0.5)], 'W7': [(-4.0,-6.05,1.3)], 'W8': [(-0.08,-1.8,0.6)], 'W11': [(-0.45,1.95,0.65)], 'W12': [(-1.03,-2.79,0.4)],
       'W13': [(11.47,-2.25,0.6)], 'W14': [(0.0,-1.29,0.35)], 'W15': [(3.7,-2.1,1.2)], 'W16': [(1.53,-1.58,0.75),(2.78,-2.45,0.5)], 'W17': [(5.99,-0.38,0.9),(2.36,-2.23,0.4)],
       'W18': [(-0.99,2.75,0.9),(1.88,3.56,0.4),(-4.2,-1.5,0.9)], 'W20': [(-4.6,-7.2,0.6)], 'W22': [(0.52,3.93,0.3)]}

from matplotlib.path import Path as _P
def inside(m, poly):
    q = _P(np.array(poly)).contains_points(np.column_stack([m.XX.ravel(), m.YY.ravel()]))
    return q.reshape(m.XX.shape)

def fill(d, bad, dx, sig=22.):
    """values under a mask from the light around it (weighted by distance)"""
    out = d.copy(); w = (~bad).astype(float); s = sig / dx
    todo = bad.copy()
    for k in range(6):
        a = ndi.gaussian_filter(np.where(bad, 0, d), s); b = ndi.gaussian_filter(w, s)
        ok = todo & (b > 0.02)
        out[ok] = a[ok] / b[ok]; todo &= ~ok
        if not todo.any():
            break
        s *= 1.7
    return out

def beams(reg, m):
    return reg.sum() / m.ba

def longest(reg, m):
    """largest distance between two points of a region (arcmin) and its position angle (north to east)"""
    from scipy.spatial import ConvexHull
    y, x = np.where(reg); pts = np.column_stack([m.X[x], m.Y[y]])
    h = pts[ConvexHull(pts).vertices]
    D = np.hypot(h[:, None, 0] - h[None, :, 0], h[:, None, 1] - h[None, :, 1]); i, j = np.unravel_index(D.argmax(), D.shape)
    dxy = h[i] - h[j]; pa = np.degrees(np.arctan2(dxy[0], dxy[1])) % 180
    return D[i, j] + m.dx / 60, pa, h[i], h[j]


# ---------------------------------------------------------------- the measurement at 144 MHz
def parts(reg, m, min_beams60=0.6):
    """drops specks smaller than a part of the 60" beam"""
    lab, k = ndi.label(reg)
    if k == 0:
        return reg
    a = ndi.sum(reg, lab, np.arange(1, k + 1)); b60 = np.pi * 60 ** 2 / (4 * np.log(2)) / m.dx ** 2
    return np.isin(lab, 1 + np.where(a > min_beams60 * b60)[0])

def clipmean(v, n=2.5):
    for _ in range(8):
        a, b = np.mean(v), np.std(v); k = np.abs(v - a) < n * b
        if k.all():
            break
        v = v[k]
    return np.mean(v), np.std(v) / np.sqrt(len(v))

def measure(p, r, seed=1, nrand=200):
    lo, hi, T, sub, model, amp = cleaned(p, r)
    reg = inside(lo, REG[p])
    cut = np.zeros_like(reg)
    for (x, y, rad) in CUT.get(p, []):
        cut |= np.hypot(lo.XX - x, lo.YY - y) < rad
    A = fill(sub, cut, lo.dx)                                   # way A: subtraction, strong rests filled
    strong = ndi.binary_dilation(model > 1.0 * lo.rms, iterations=1) | cut
    B = fill(lo.d, strong, lo.dx)                               # way B: every unrelated compact source masked and filled
    s60 = smooth(A, lo.dx, lo.b, 60.)
    R = np.hypot(lo.XX, lo.YY)
    near = R < max(1.3 * r.field_arcmin, 18)
    q = s60[near]; m0 = np.median(q); s0 = robust(q)
    det = ndi.binary_dilation(s60 - m0 > 3 * s0, iterations=int(40 / lo.dx))
    s0 = robust(s60[near & ~det]); m0 = np.median(s60[near & ~det])
    det = ndi.binary_dilation(s60 - m0 > 3 * s0, iterations=int(40 / lo.dx))
    dist = ndi.distance_transform_edt(~reg) * lo.dx / 60
    ring = (dist > 0.75) & (dist < 6.0) & ~det & ~cut
    b1, eb1 = clipmean(A[ring])
    ringB = ring & ~strong
    bB, _ = clipmean(B[ringB])
    G = np.column_stack([np.ones(ring.sum()), lo.XX[ring], lo.YY[ring]]); v = A[ring]; g = np.abs(v - b1) < 3 * np.std(v)
    pl = np.linalg.lstsq(G[g], v[g], rcond=None)[0]
    plane = pl[0] + pl[1] * lo.XX + pl[2] * lo.YY
    far = (dist > 5) & (dist < 12) & ~det & ~cut; bf, _ = clipmean(A[far])
    out = {}
    b60 = b1 * (60. / lo.b) ** 2
    for k in (1.5, 2.0, 3.0):
        out[k] = parts(reg & (s60 - b60 > k * s0), lo)
    val = {}
    for k in out:
        o = out[k]
        val[(k, 'A', 'ring')] = (A[o] - b1).sum() / lo.ba * 1e3
        val[(k, 'A', 'plane')] = (A[o] - plane[o]).sum() / lo.ba * 1e3
        val[(k, 'A', 'far')] = (A[o] - bf).sum() / lo.ba * 1e3
        val[(k, 'A', 'zero')] = A[o].sum() / lo.ba * 1e3
        val[(k, 'B', 'ring')] = (B[o] - bB).sum() / lo.ba * 1e3
    # noise of the whole outline: the same outline at random empty places of the map
    o = out[2.0]; ys, xs = np.where(o); rng = np.random.default_rng(seed); ny, nx = o.shape; got = []; tries = 0
    bad = det | cut
    while len(got) < nrand and tries < 60000:
        tries += 1
        dy, dx_ = rng.integers(-ny, ny), rng.integers(-nx, nx)
        Y, X = ys + dy, xs + dx_
        if Y.min() < 5 or X.min() < 5 or Y.max() > ny - 6 or X.max() > nx - 6:
            continue
        w = bad[Y, X]
        if w.mean() > 0.12:
            continue
        vv = A[Y, X][~w]
        got.append((vv.mean() - b1) * len(ys) / lo.ba * 1e3)
    err = robust(np.array(got)) if len(got) > 20 else np.nan
    res = dict(place=p, flux=val[(2.0, 'A', 'ring')], lo_=min(val.values()), hi_=max(val.values()), err=err, nrand=len(got), rms20=robust(A[near & ~det]) * 1e3, rms60=s0 * 1e3,
               bkg_uJy=b1 * 1e6, area=out[2.0].sum() * (lo.dx / 60) ** 2, beams=beams(out[2.0], lo), val=val, out=out, removed=float(model[out[2.0]].sum() / lo.ba * 1e3),
               size3=longest(out[3.0], lo) if out[3.0].any() else None, size2=longest(out[2.0], lo) if out[2.0].any() else None, A=A, lo=lo, s60=s60 - b60, sig60=s0, cut=cut, amp=amp, T=T, det=det)
    return res


# ---------------------------------------------------------------- true sky offsets
# (the LOFAR maps are cut from larger mosaics whose "up" is not exactly north at the place; X, Y above are offsets along the
#  map's own pixel axes, the functions here give true east and north offsets; everything from catalogues goes through them)
def east_north(ra, dec, ra0, dec0):
    ra, dec, a0, d0 = np.radians(ra), np.radians(dec), np.radians(ra0), np.radians(dec0)
    x = np.cos(dec) * np.sin(ra - a0); y = np.sin(dec) * np.cos(d0) - np.cos(dec) * np.sin(d0) * np.cos(ra - a0)
    k = np.degrees(1) * 60
    return x * k, y * k

def from_east_north(x, y, ra0, dec0):
    """true offsets (arcmin) -> ra, dec"""
    k = np.degrees(1) * 60; x = np.asarray(x) / k; y = np.asarray(y) / k; d0 = np.radians(dec0)
    z = np.sqrt(1 - x ** 2 - y ** 2)
    dec = np.arcsin(z * np.sin(d0) + y * np.cos(d0)); ra = np.radians(ra0) + np.arctan2(x, z * np.cos(d0) - y * np.sin(d0))
    return np.degrees(ra) % 360, np.degrees(dec)

def turn(m):
    """angle (degrees) by which the map's up points east of true north at the place, and the offset scale"""
    ra, dec = m.w.wcs_pix2world([m.x0, m.x0], [m.y0 - 50, m.y0 + 50], 0)
    x, y = east_north(ra, dec, m.ra0, m.dec0)
    return np.degrees(np.arctan2(x[1] - x[0], y[1] - y[0]))

def true_grid(m):
    ny, nx = m.d.shape; yy, xx = np.mgrid[0:ny, 0:nx]
    ra, dec = m.w.wcs_pix2world(xx.ravel(), yy.ravel(), 0)
    x, y = east_north(ra, dec, m.ra0, m.dec0)
    return x.reshape(ny, nx), y.reshape(ny, nx)


# ---------------------------------------------------------------- the same area in another survey (NVSS 1400 MHz, WENSS 325 MHz)
SURV = {'nvss': (1400., 45., 45.), 'wenss': (325., 54., None)}

def regrid(m, img, n, order=1):
    """image on the pixels of map m -> pixels of map n (through the sky)"""
    ny, nx = n.d.shape; yy, xx = np.mgrid[0:ny, 0:nx]
    ra, dec = n.w.wcs_pix2world(xx.ravel(), yy.ravel(), 0); px, py = m.w.wcs_world2pix(ra, dec, 0)
    return ndi.map_coordinates(img.astype(float), [py, px], order=order, mode='constant', cval=0.).reshape(ny, nx)

def other(p, r, surv, seed=2, want=150):
    nu, b0, b1 = SURV[surv]
    path = OUT + p + '_%s.fits' % surv
    if not os.path.exists(path):
        return None
    bx = b0; by = b0 if b1 else b0 / np.sin(np.radians(r.dec_deg))
    n = Map(path, r.ra_deg, r.dec_deg, bmaj=np.sqrt(bx * by))
    blank = (n.d == 0) & (ndi.uniform_filter((n.d == 0).astype(float), 5) > 0.9)
    lo = Map(OUT + p + '_low.fits', r.ra_deg, r.dec_deg)
    z = np.load(OUT + p + '_outline.npz'); T = pd.read_csv(OUT + p + '_compact.csv')
    reg = regrid(lo, z['o2'].astype(float), n) > 0.5
    if reg.sum() == 0 or blank[reg].mean() > 0.2:
        return dict(place=p, survey=surv, S=np.nan, err=np.nan, note='no data')
    s0 = robust(n.d[~blank])
    # diffuse light of the LOFAR map at this beam (Jy per beam of this survey), for the shape test
    A = z['A'].astype(float); bkg = float(np.median(A[(~z['o15']) & (np.hypot(lo.XX, lo.YY) < 1.3 * r.field_arcmin)]))
    out15 = ndi.binary_dilation(z['o15'], iterations=6)
    tmpl = smooth(np.where(out15, A - bkg, 0), lo.dx, lo.b, n.b)
    tmpl = regrid(lo, tmpl, n)
    # compact sources not belonging to the home, inside the outline or within 75 arcsec of it
    near = ndi.binary_dilation(reg, iterations=int(np.ceil(75 / n.dx)))
    wide = ndi.binary_dilation(reg, iterations=int(np.ceil(150 / n.dx)))
    keep = set(KEEP.get(p, [])); src = []
    for t in T.itertuples():
        if int(t.n) in keep or t.flux_mJy < 0.4:
            continue
        px, py = n.pix(t.ra, t.dec); ix, iy = int(round(float(px))), int(round(float(py)))
        if 0 <= iy < n.d.shape[0] and 0 <= ix < n.d.shape[1] and wide[iy, ix]:
            src.append((int(t.n), float(px), float(py), t.flux_mJy))
    yy, xx = np.mgrid[0:n.d.shape[0], 0:n.d.shape[1]]
    sx, sy = bx / FW / n.dx, by / FW / n.dx
    def psf(px, py):
        return np.exp(-0.5 * (((xx - px) / sx) ** 2 + ((yy - py) / sy) ** 2))
    # strengths: strong ones fitted together with the wide light and a constant; weak ones from 144 MHz with index -0.7
    k = (nu / 144.) ** -0.7
    # (a weak one at 144 MHz that stands out here as a point, above 4 times the noise over its surroundings, is fitted too: flat spectrum)
    def stands(q):
        ix, iy = int(round(q[1])), int(round(q[2])); y0, x0 = max(iy - 8, 0), max(ix - 8, 0)
        box = n.d[y0:iy + 9, x0:ix + 9]; yb, xb = np.mgrid[y0:y0 + box.shape[0], x0:x0 + box.shape[1]]; rb = np.hypot(xb - q[1], yb - q[2]) * n.dx
        return box[rb < 16].max() - np.median(box[(rb > 60) & (rb < 115)]) > 4 * s0
    flat = {q[0] for q in src if q[3] * k * 1e-3 <= 1.0 * s0 and stands(q)}
    fit = [q for q in src if q[3] * k * 1e-3 > 1.0 * s0 or q[0] in flat]
    weak = [q for q in src if not (q[3] * k * 1e-3 > 1.0 * s0 or q[0] in flat)]
    base = np.zeros_like(n.d)
    for q in weak:
        base += q[3] * 1e-3 * k * psf(q[1], q[2])
    w = ndi.binary_dilation(wide, iterations=8)
    # sources seen in this survey but not in the LOFAR list are not touched
    cols = [np.ones(w.sum()), tmpl[w]] + [psf(q[1], q[2])[w] for q in fit]
    M = np.column_stack(cols)
    # limits: wide light not negative; a compact source between index -1.6 and 0 as seen from 144 MHz
    from scipy.optimize import lsq_linear
    lob = [-np.inf, 0.] + [q[3] * 1e-3 * (nu / 144.) ** -1.6 for q in fit]; upb = [np.inf, np.inf] + [q[3] * 1e-3 * (6. if q[0] in flat else 1.05) for q in fit]
    a = lsq_linear(M / s0, (n.d - base)[w] / s0, bounds=(lob, upb)).x
    # the map's pixels are 15 (20) arcsec wide and taken from the nearest original pixel: let bright points move a little and fit again
    moved = []
    for q, amp in zip(fit, a[2:]):
        if amp > 8 * s0:
            m0 = a[0] + a[1] * tmpl + base + sum(aa * psf(qq[1], qq[2]) for qq, aa in zip(fit, a[2:]) if qq[0] != q[0])
            loc = np.hypot(xx - q[1], yy - q[2]) * n.dx < 55; best = None
            for ddx in np.arange(-0.8, 0.81, 0.1):
                for ddy in np.arange(-0.8, 0.81, 0.1):
                    g_ = psf(q[1] + ddx, q[2] + ddy)[loc]; e_ = (n.d - m0)[loc]; aa = (g_ * e_).sum() / (g_ * g_).sum(); c2 = ((e_ - aa * g_) ** 2).sum()
                    if best is None or c2 < best[0]:
                        best = (c2, ddx, ddy)
            moved.append((q[0], q[1] + best[1], q[2] + best[2], q[3]))
        else:
            moved.append(q)
    fit = moved
    M = np.column_stack([np.ones(w.sum()), tmpl[w]] + [psf(q[1], q[2])[w] for q in fit])
    a = lsq_linear(M / s0, (n.d - base)[w] / s0, bounds=(lob, upb)).x
    comp = base.copy(); lst = []
    for q, amp in zip(fit, a[2:]):
        use = float(amp) if amp > 0 else 0.0
        comp += use * psf(q[1], q[2]); lst.append((q[0], round(q[3], 1), round(use * 1e3, 1)))
    d = n.d - comp
    rr = np.hypot(n.XX, n.YY); bright = ndi.binary_dilation(np.abs(n.d) > 4 * s0, iterations=3) | blank
    ring = (~near) & (rr < max(1.2 * r.field_arcmin, 16)) & ~bright
    b, _ = clipmean(d[ring], 3)
    S = (d[reg] - b).sum() / n.ba * 1e3
    raw = (n.d[reg] - b).sum() / n.ba * 1e3
    # the same outline at empty places of the map
    ys, xs = np.where(reg); rng = np.random.default_rng(seed); got = []; got_t = []; tries = 0; ny, nx = n.d.shape
    tt = tmpl[ys, xs] - tmpl[ys, xs].mean()
    while len(got) < want and tries < 80000:
        tries += 1
        dy, dx = rng.integers(-ny, ny), rng.integers(-nx, nx); Y, X = ys + dy, xs + dx
        if Y.min() < 2 or X.min() < 2 or Y.max() > ny - 3 or X.max() > nx - 3 or near[Y, X].any():
            continue
        q = bright[Y, X]
        if q.mean() > 0.10:
            continue
        v = n.d[Y, X][~q]; got.append((v.mean() - b) * len(ys) / n.ba * 1e3)
    err = robust(np.array(got)) if len(got) >= 30 else np.nan
    off = np.median(got) if len(got) >= 30 else np.nan
    S144 = float((A[z['o2']] - bkg).sum() / lo.ba * 1e3)
    return dict(place=p, survey=surv, nu=nu, S=S, err=err, raw=raw, n_empty=len(got), empty_median=off, beams=reg.sum() / n.ba, rms=s0 * 1e3, tmpl=float(a[1]) * S144, compact=lst, weak=len(weak), S144=S144, resid=d, reg=reg, n=n, comp=comp, tmap=tmpl)

def alpha(s1, e1, s2, e2, nu1=144., nu2=1400., cal1=0.10, cal2=0.03):
    """index a in S ~ nu^a, with its error (noise and scale errors), or an upper limit from s2 + 2 e2"""
    L = np.log(nu2 / nu1)
    if s2 > 3 * e2:
        a = np.log(s2 / s1) / L
        return a, np.sqrt((e1 / s1) ** 2 + (e2 / s2) ** 2 + cal1 ** 2 + cal2 ** 2) / L, False
    return np.log((max(s2, 0) + 2 * e2) / s1) / L, np.nan, True


# ---------------------------------------------------------------- the homes as I read them (position from the Legacy Survey or NED)
# name, ra, dec, z, where the z comes from, confidence
HOME = {
 'W1': ('WISEA J181125.52+492449.9', 272.85615, 49.41416, 0.0530, 'DESI DR1 spectrum (NED 0.0528)', 'sure'),
 'W2': ('CGCG 411-006', 18.18493, 8.72089, 0.0363, 'DESI and SDSS spectra', 'sure'),
 'W3': ('WISEA J102855.54+734913.1', 157.23144, 73.82034, 0.0512, 'DESI spectrum 0.051, NED spectroscopic 0.0512', 'likely'),
 'W4': ('WISEA J083704.22+730243.7', 129.26750, 73.04545, 0.116, 'DESI DR1 spectrum', 'sure'),
 'W5': ('group or cluster of galaxies at z = 0.092', 287.2605, 71.2518, 0.092, 'DESI DR1 spectra of its members', 'unclear'),
 'W6': ('NGC 2303', 104.07297, 45.49272, 0.0197, 'NED spectroscopic', 'sure'),
 'W7': ('UGC 02506', 45.88010, 27.68669, 0.0365, 'NED spectroscopic', 'likely'),
 'W8': ('UGC 01142', 24.08823, 47.38934, 0.0338, 'NED spectroscopic', 'likely'),
 'W9': ('WISEA J073137.59+050557.5', 112.90667, 5.09933, 0.075, 'NED photometric', 'sure'),
 'W10': ('WISEA J175750.61+414414.6', 269.46089, 41.73743, 0.112, 'DESI DR1 spectrum', 'likely'),
 'W11': ('WISEA J023052.55+413059.7', 37.71898, 41.51660, 0.074, 'NED photometric', 'likely'),
 'W12': ('B2 1736+37B = 2MASX J17382091+3733336', 264.58713, 37.55936, 0.1562, 'NED spectroscopic', 'likely'),
 'W13': ('WISEA J051620.03+673421.3', 79.08346, 67.57261, 0.072, 'NED photometric', 'likely'),
 'W14': ('WISEA J100113.74+115012.7', 150.30728, 11.83660, 0.0777, 'SDSS spectrum', 'sure'),
 'W15': ('WISEA J111615.15+325527.6', 169.06315, 32.92431, 0.0344, 'SDSS spectrum', 'likely'),
 'W16': ('WISEA J132440.06+323347.5 (brightest of the group V1CG 206)', 201.16691, 32.56318, 0.0394, 'SDSS spectrum', 'likely'),
 'W17': ('CGCG 150-007', 129.34163, 28.21510, 0.0512, 'SDSS spectrum', 'likely'),
 'W18': ('', np.nan, np.nan, np.nan, '', 'unclear'),
 'W19': ('WISEA J073306.38+235628.6', 113.27658, 23.94127, 0.0989, 'DESI and SDSS spectra', 'sure'),
 'W20': ('WISEA J233734.58+193209.6', 354.39410, 19.53638, 0.0538, 'DESI DR1 spectrum (NED lists 0.0342)', 'sure'),
 'W21': ('WISEA J183851.39+653809.5', 279.71429, 65.63598, 0.077, 'NED photometric (Legacy Survey photometric 0.069 +- 0.007)', 'likely'),
 'W22': ('2MASS J10261354+1926305', 156.55647, 19.44183, 0.042, 'SDSS spectra of its two companions (0.0414, 0.0422); no spectrum of its own', 'likely')}

def near_home(T, ra, dec, z, dv=1000., rad=6.):
    """galaxies with spectra within dv km/s and rad arcmin of a position (the home itself counted if it has a spectrum)"""
    g = T[(T.z > 0.003) & ~T.name.astype(str).str.contains(r'^\s*STAR|QSO', regex=True)]
    x, y = east_north(g.ra.values, g.dec.values, ra, dec)
    v = np.abs(g.z.values - z) * 299792.458 / (1 + z)
    k = (v < dv) & (np.hypot(x, y) < rad)
    return g[k]


# wider outlines for the upper end of the range, where faint light goes on beyond the main outline
REG_WIDE = {
 'W2': [(4.3,2.0),(2.6,3.2),(1.6,3.2),(0.9,2.0),(-0.9,2.6),(-4.9,1.9),(-4.9,0.2),(-3.4,-2.6),(-1.2,-4.6),(1.2,-4.6),(2.75,-4.4),(2.75,-2.9),(3.4,-2.4),(4.3,0)],
 'W5': [(-4.6,3.2),(-3.3,3.9),(-1.9,4.6),(-2.3,6.5),(-0.4,6.6),(1.2,6.0),(1.5,3.0),(2.0,2.4),(3.0,1.2),(3.2,-1.5),(3.5,-3.2),(4.6,-5.2),(4.4,-6.4),(3.2,-6.7),(2.0,-5.2),(0.2,-4.4),(0.1,-2.2),(-1.9,-0.9),(-4.4,1.4)],
 'W17': [(7.4,3.6),(5.0,3.6),(3.0,3.5),(2.2,1.6),(0.1,1.4),(0.3,5.6),(-0.4,6.3),(-2.4,5.7),(-3.6,6.9),(-5.2,6.9),(-6.7,6.0),(-6.0,3.6),(-4.0,2.3),(-1.9,0.4),(-3.2,0.5),(-3.0,-0.8),(-1.6,-1.7),(-1.2,-3.3),(-0.3,-4.4),(2.8,-4.2),(4.0,-3.9),(5.1,-2.9),(7.0,-3.9),(7.7,-2.6),(7.6,0.5)],
 'W4': [(2.6,2.2),(3.2,3.2),(0.9,5.0),(-0.1,4.9),(-1.9,4.9),(-2.6,5.6),(-5.6,5.6),(-5.6,3.6),(-4.4,1.4),(-2.4,0.0),(-0.9,-0.6),(-1.0,-2.4),(-0.8,-4.6),(0.1,-5.5),(2.0,-6.9),(4.6,-7.4),(6.4,-6.4),(6.2,-2.3),(5.6,-0.2),(2.8,-0.6),(2.7,1.2)]}
CUT_WIDE = {'W5': [(0.65,3.6,0.55),(-1.05,-0.27,0.5)], 'W4': [(-0.24,3.60,1.05),(-1.07,5.97,1.0)]}

REG_NARROW = {'W17': REG['W17']}
REG['W17'] = REG_WIDE.pop('W17')


# ---------------------------------------------------------------- what I saw, in words
SHAPE = {
 'W1': 'two round patches north-east and south-west of a bright lens-shaped galaxy that stands between them',
 'W2': 'bright core with two short jets that widen into two plumes, both bent to the south; very faint light goes on south of it',
 'W3': 'S-shaped ribbon; its brightest ridge starts beside a giant elliptical galaxy, one arm goes north-west, the longer one east and south',
 'W4': 'two large faint lobes, north-west and south-east, set like an S, with a small core source in the middle',
 'W5': 'one broad band from north-west to south-east, about 3 arcmin wide, sharp on its eastern side, thin tail at the south-east end; no core in it',
 'W6': 'two bent lobes on both sides of a bright elliptical galaxy, together like a Z; core in the middle',
 'W7': 'long faint cloud, brightest in the north and in the middle; the galaxy sits on its west side',
 'W8': 'very faint egg-shaped glow without edges or structure around two elliptical galaxies',
 'W9': 'two lobes, north-west and south-east, with side wings on opposite sides, and a small source between them',
 'W10': 'faint round mottled patch, brighter along its rim, with a core source inside',
 'W11': 'two faint wings, east and west of a core source, like an S or butterfly',
 'W12': 'one bright oval patch, long axis north-south, no core and no jet in it',
 'W13': 'two long lobes on one east-west line with a gap between them; the western one is brighter',
 'W14': 'core with two jets that widen into lobes, north-west and south-east',
 'W15': 'round to four-sided patch around an elliptical galaxy, no core, no jets',
 'W16': 'round patch over a group of disturbed galaxies, no core, no jets',
 'W17': 'large irregular patch and a second one to the north-west, joined by faint light',
 'W18': 'two separate patches, 5.6 arcmin apart: an arc in the north and an irregular patch in the south',
 'W19': 'one long band, the south-western half brighter; core with short jets',
 'W20': 'two long lobes, north-east and south-west, with a bright core and short bent jets between them',
 'W21': 'bright irregular patch with arms to the east, north, west and south; no clear core',
 'W22': 'V-shaped patch around an elliptical galaxy beside a bright star, and a fainter cloud joined to it in the north'}
FLAGS = {
 'W1': 'real, not an artefact; strong unrelated point source (168 mJy) about 2 arcmin from the middle of both lobes cut out',
 'W2': 'none',
 'W3': 'none; UGC 05689 (z = 0.009) 8 arcmin away is not part of it',
 'W4': 'source of 0.92 Jy with weak spokes on the north lobe, cut out and filled',
 'W5': 'home galaxy not found; could be old plasma or a relic in the group at z = 0.092 (no cluster listed by NED)',
 'W6': 'known bright nearby galaxy NGC 2303 (group HDCE 0418)',
 'W7': 'south end touches a source of 0.36 Jy with spokes',
 'W8': 'very faint: the value hangs on the background',
 'W9': 'redshift only photometric',
 'W10': 'none',
 'W11': 'redshift only photometric; unrelated double source at the north edge taken out',
 'W12': 'PART OF SOMETHING BIGGER: probably the old southern lobe of the radio galaxy B2 1736+37B, whose core is 11 arcmin north, outside the 12 arcmin field',
 'W13': 'redshift only photometric; three unrelated point sources (34, 15, 11 mJy) in the lobes taken out',
 'W14': 'none',
 'W15': 'no radio core on the galaxy',
 'W16': 'known galaxy group (NED: V1CG 206, ROSE 12, MSPM 00487); spiral KUG 1322+328 (45 mJy of its own) taken out; strong source with spokes 9 arcmin south-east',
 'W17': 'known group (NED: MSPM 03637); double source of 48 mJy at the east end cut out and filled',
 'W18': 'may be two unrelated sources; home not found; between strong sources with spokes (one of 2.3 Jy)',
 'W19': 'none',
 'W20': 'redshift in NED (0.0342) is wrong or of another object: DESI gives 0.0538 without warning; galaxy at z = 0.206 on the south-west lobe taken out',
 'W21': 'redshift only photometric',
 'W22': 'known group (NED: MSPM 01390); home hidden by a bright star, no spectrum; source with spokes 5 arcmin south-west'}

def final():
    """the whole measurement once more from the saved maps, and the table"""
    from astropy.cosmology import FlatLambdaCDM
    cosmo = FlatLambdaCDM(H0=70, Om0=0.3)
    P = places().set_index('place'); rows = []
    for p, r in P.iterrows():
        m = measure(p, r)
        np.savez_compressed(OUT + p + '_outline.npz', o15=m['out'][1.5], o2=m['out'][2.0], o3=m['out'][3.0], A=m['A'].astype(np.float32), s60=m['s60'].astype(np.float32), sig60=m['sig60'], cut=m['cut'])
        low, high = m['lo_'], m['hi_']
        for more in (REG_WIDE, REG_NARROW):                      # wider or narrower outline where one was drawn
            if p in more:
                keep, kc = REG[p], CUT.get(p, []); REG[p] = more[p]
                if more is REG_WIDE and p in CUT_WIDE:
                    CUT[p] = CUT_WIDE[p]
                q = measure(p, r, nrand=0); REG[p] = keep; CUT[p] = kc
                if more is REG_WIDE:
                    high = max(high, q['hi_'])
                else:
                    low = min(low, q['lo_'])
        T = m['T']; core = float(T[T.n.isin(KEEP.get(p, []))].flux_mJy.sum())
        o5 = parts(inside(m['lo'], REG[p]) & (m['s60'] > 5 * m['sig60']), m['lo']); size5 = longest(o5, m['lo'])[0] if o5.any() else np.nan
        nv = other(p, r, 'nvss'); we = other(p, r, 'wenss')
        a, ea, lim = alpha(m['flux'], m['err'], nv['S'], nv['err'])
        name, hra, hdec, hz, hsrc, conf = HOME[p]
        n6 = ''
        if np.isfinite(hz):
            S_ = spectra('W12N' if p == 'W12' else p, hra, hdec)
            if len(S_):
                n6 = len(near_home(S_, hra, hdec, 0.083 if p == 'W21' else hz))
            if p in ('W9', 'W11', 'W13'):
                n6 = ''                                            # no survey of spectra covers the place
        rem = ['noise of the sum +-%.0f mJy' % m['err']]
        if core > 0:
            rem.append('%.1f mJy of it in the core and inner jets' % core)
        rem.append('size at 5 sigma %.1f arcmin' % size5)
        if np.isfinite(hz):
            size = m['size3'][0]; rem.append('%.0f kpc at z = %.4g' % (size * cosmo.kpc_proper_per_arcmin(hz).value, hz))
        if we is not None and np.isfinite(we.get('S', np.nan)):
            bad = {'W3': ', map striped', 'W4': ', beside a strong source', 'W8': ', uneven background', 'W18': ', dark rings of strong neighbours'}.get(p, '')
            rem.append('WENSS 325 MHz %.0f +- %.0f mJy%s' % (we['S'], we['err'], bad))
        if lim:
            rem.append('NVSS below 3 errors: index is an upper limit from %.1f mJy' % (max(nv['S'], 0) + 2 * nv['err']))
        extra = {'W5': 'number of group members counted around the middle of the band; nearest bright group galaxy with a radio source of its own is WISEA J190910.24+711841.6, 3.6 arcmin north',
                 'W12': 'values are for the patch only; a fainter patch (46 +- 7 mJy) lies 18 arcmin north of the galaxy on the same line, from end to end about 38 arcmin; a galaxy of the same redshift stands inside the patch without a radio core (WISEA J173828.47+372430.9, z = 0.157); 11 galaxies counted around B2 1736+37B',
                 'W16': 'which galaxy of the group made it is open', 'W21': 'two spectra within 6 arcmin at z = 0.083, none at 0.077',
                 'W18': 'north patch 45 mJy, south patch 39 mJy; possible faint core WISEA J014955.04+354313.5 (1.1 mJy), no redshift',
                 'W3': 'galaxy is not in the middle of the S', 'W22': 'weak core 0.7 mJy/beam', 'W1': 'weak core 0.5 mJy/beam', 'W8': 'no sure core (0.28 mJy/beam, 2.5 sigma)'}.get(p)
        if extra:
            rem.append(extra)
        rows.append(dict(place=p, wide_light='yes', shape=SHAPE[p], flux144_mJy=round(m['flux'], 1), flux144_low=round(low, 1), flux144_high=round(high, 1), noise_mJy_beam_20arcsec=round(m['rms20'], 3),
                         size_arcmin=round(m['size3'][0], 1), size_level='3 sigma in the map smoothed to 60 arcsec (%.2f mJy/beam)' % (3 * m['rms60']),
                         home_name=name, home_ra='' if p in ('W5', 'W18') else round(hra, 5), home_dec='' if p in ('W5', 'W18') else round(hdec, 5), home_z='' if not np.isfinite(hz) else hz, home_z_source=hsrc, home_confidence=conf, group_count=n6,
                         nvss_mJy=round(nv['S'], 1), nvss_err=round(nv['err'], 1), alpha_144_1400=('<%.2f' % a) if lim else '%.2f' % a, alpha_err_or_limit='upper limit' if lim else '%.2f' % ea, flags=FLAGS[p], remark='; '.join(rem)))
        R = rows[-1]; print(p, R['flux144_mJy'], R['flux144_low'], R['flux144_high'], 'err %.1f' % m['err'], R['noise_mJy_beam_20arcsec'], 'size', R['size_arcmin'], 'PA %.0f' % m['size3'][1], '(5s %.1f, 2s %.1f)' % (size5, m['size2'][0]), '|', name[:32], hz, conf, n6, '|', R['nvss_mJy'], R['nvss_err'], R['alpha_144_1400'], R['alpha_err_or_limit'], '|', R['remark'], flush=True)
    D = pd.DataFrame(rows); D.to_csv(OUT + 'result.csv', index=False)
    return D


# ---------------------------------------------------------------- everything from the start, and a test of the light scale
def prepare():
    """fetches all maps and lists (what is there already is kept) and finds the compact sources"""
    P = places().set_index('place')
    def job(a):
        k, p, ra, dec, size = a
        return p, k, get(lofar_url(k, ra, dec, size), OUT + '%s_%s.fits' % (p, k), check=isfits)
    J = [('low', p, r.ra_deg, r.dec_deg, max(60., 2.5 * r.field_arcmin)) for p, r in P.iterrows()] + [('high', p, r.ra_deg, r.dec_deg, max(30., 1.6 * r.field_arcmin)) for p, r in P.iterrows()]
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(job, J))
    get(lofar_url('low', 264.587, 37.60, 100.), OUT + 'W12N_low.fits', check=isfits)
    for p, r in P.iterrows():
        skyview('NVSS', r.ra_deg, r.dec_deg, 2.0, 480, OUT + p + '_nvss.fits')
        if r.dec_deg > 28:
            skyview('WENSS', r.ra_deg, r.dec_deg, 2.0, 360, OUT + p + '_wenss.fits')
        half = min(max(12., r.field_arcmin * 0.5), 15.)
        for k in ('desi', 'sdss', 'photoz'):
            viewer_cat(k, r.ra_deg, r.dec_deg, half, OUT + p + '_cat_%s.json' % k); time.sleep(0.7)
        ned(r.ra_deg, r.dec_deg, max(12., r.field_arcmin * 0.6) / 60., OUT + p + '_ned.csv')
        if not os.path.exists(OUT + p + '_compact.npz'):
            hi = Map(OUT + p + '_high.fits', r.ra_deg, r.dec_deg); T, lab, cm, rms, wide = compact(hi)
            T.to_csv(OUT + p + '_compact.csv', index=False, float_format='%.5f')
            np.savez_compressed(OUT + p + '_compact.npz', lab=lab.astype(np.int32), cm=cm.astype(np.float32), rms=rms.astype(np.float32))
    ra, dec = HOME['W12'][1:3]
    for k in ('desi', 'sdss'):
        viewer_cat(k, ra, dec, 8., OUT + 'W12N_cat_%s.json' % k)
    ned(ra, dec, 8 / 60., OUT + 'W12N_ned.csv')

def light_scale(snr=(5, 7), seed=5):
    """does light that was never cleaned keep its sum?  faint point sources stacked in the 20" and in the sharp map, minus empty places
    chosen by the same rules; returns the sum inside 0.5 arcmin over the peak (1 = as after cleaning).
    Result on Dec 25-26, 2026 (269 sources, 5 to 7 times the noise): 20" map 1.06, sharp 6" map 2.44; with the outermost per cent of the
    values cut in every pixel 1.00 +- 0.04 and 2.29 +- 0.14"""
    P = places().set_index('place'); rng = np.random.default_rng(seed); src = {'low': [], 'high': []}; ctl = {'low': [], 'high': []}
    def cutout(m, ra, dec, half):
        px, py = [float(v) for v in m.pix(ra, dec)]; n = int(round(half * 60 / m.dx)); ix, iy = int(round(px)), int(round(py))
        if iy - n - 1 < 0 or ix - n - 1 < 0 or iy + n + 2 > m.d.shape[0] or ix + n + 2 > m.d.shape[1]:
            return None
        return ndi.shift(m.d[iy - n - 1:iy + n + 2, ix - n - 1:ix + n + 2], (iy - py, ix - px), order=1, mode='nearest')[1:-1, 1:-1]
    for p, r in P.iterrows():
        if r.dec_deg < 16:
            continue
        lo = Map(OUT + p + '_low.fits', r.ra_deg, r.dec_deg); hi = Map(OUT + p + '_high.fits', r.ra_deg, r.dec_deg); T = pd.read_csv(OUT + p + '_compact.csv')
        dist = ndi.distance_transform_edt(~np.load(OUT + p + '_outline.npz')['o15']) * lo.dx / 60; X, Y, F = T.x.values, T.y.values, T.flux_mJy.values
        lim = min(abs(hi.X[0]), abs(hi.X[-1])) - 3.3
        def ok(x, y, f, own):
            d = np.hypot(X - x, Y - y); w = (d > 0.02) if own else np.ones(len(d), bool)
            if (w & (d < 0.75) & (F > 0.25 * f)).any() or (w & (d < 2) & (F > 4 * f)).any() or (w & (d < 5) & (F > 60)).any() or abs(x) > lim or abs(y) > lim:
                return False
            return dist[int(round(lo.y0 + y * 60 / lo.dx)), int(round(lo.x0 - x * 60 / lo.dx))] > 2.0
        for t in T[(T.snr >= snr[0]) & (T.snr < snr[1]) & (T.major < 9)].itertuples():
            if not ok(t.x, t.y, t.flux_mJy, True):
                continue
            src['high'].append(cutout(hi, t.ra, t.dec, 1.2)); src['low'].append(cutout(lo, t.ra, t.dec, 1.2)); k = 0; tr = 0
            while k < 4 and tr < 400:
                tr += 1; x, y = rng.uniform(-lim, lim, 2)
                if ok(x, y, t.flux_mJy, False):
                    ra, dec = [float(v) for v in hi.sky(x, y)]; ctl['high'].append(cutout(hi, ra, dec, 1.2)); ctl['low'].append(cutout(lo, ra, dec, 1.2)); k += 1
    res = {}
    for k, dx, beam in (('low', 4.5, 20.), ('high', 1.5, 6.)):
        m = np.mean(src[k], 0) - np.mean(ctl[k], 0); n = m.shape[0] // 2; yy, xx = np.mgrid[-n:n + 1, -n:n + 1]; R = np.hypot(xx, yy) * dx / 60
        res[k] = m[R < 0.5].sum() / (np.pi * beam ** 2 / (4 * np.log(2)) / dx ** 2) / m[n - 1:n + 2, n - 1:n + 2].max()
    return len(src['low']), res

if __name__ == '__main__':
    prepare()
    final()
