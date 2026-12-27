# second_check_shape.py -- independent second check of 30 odd-shaped radio places (LoTSS DR3, 144 MHz)
# Written from scratch by the second checker; uses only places_shape.csv and public servers.
import os, sys, csv, time, json, io, threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np, requests
D = '.cache/check6/shape/'
DATA = D + 'data/'
os.makedirs(DATA, exist_ok=True)
UA = {'User-Agent': 'python-requests (radio map cutouts, low rate)'}

def places():
    out = []
    for r in csv.DictReader(open('.cache/check6/places_shape.csv')):
        out.append((r['place'], float(r['ra_deg']), float(r['dec_deg']), float(r['field_arcmin'])))
    return out

def get(url, tries=3, timeout=180, **kw):
    last = None
    for k in range(tries):
        try:
            r = requests.get(url, headers=UA, timeout=timeout, **kw)
            if r.status_code == 200:
                return r
            last = 'HTTP %d %s' % (r.status_code, r.text[:120].replace('\n', ' '))
            if r.status_code in (400, 401, 403, 404):
                break
        except Exception as e:
            last = repr(e)[:200]
        time.sleep(3 + 5 * k)
    raise RuntimeError(last)

def lofar_url(ra, dec, size, kind):
    base = {'low': 'https://lofar-surveys.org/dr3-low-cutout.fits', 'high': 'https://lofar-surveys.org/dr3-cutout.fits'}[kind]
    return '%s?pos=%.5f%%20%+.5f&size=%.1f' % (base, ra, dec, size)

def fetch_lofar(p, size, kind):
    name, ra, dec, fld = p
    fn = DATA + '%s_%s.fits' % (name, kind)
    if os.path.exists(fn) and os.path.getsize(fn) > 5000:
        return name, kind, 'have', os.path.getsize(fn)
    try:
        t = time.time()
        r = get(lofar_url(ra, dec, size, kind))
        if r.content[:6] != b'SIMPLE':
            return name, kind, 'notfits ' + r.content[:150].decode('latin1').replace('\n', ' '), len(r.content)
        open(fn, 'wb').write(r.content)
        return name, kind, 'ok %.0fs' % (time.time() - t), len(r.content)
    except Exception as e:
        return name, kind, 'FAIL ' + str(e), 0


# ---------- other public data ----------
def fetch_nvss(p):
    name, ra, dec, fld = p
    fn = DATA + '%s_nvss.fits' % name
    if os.path.exists(fn) and os.path.getsize(fn) > 5000:
        return name, 'nvss', 'have', os.path.getsize(fn)
    try:
        r = get('https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl?Position=%.5f,%.5f&Survey=NVSS&Return=FITS&Pixels=480&Size=0.8' % (ra, dec))
        if r.content[:6] != b'SIMPLE':
            return name, 'nvss', 'notfits ' + r.content[:150].decode('latin1').replace('\n', ' '), len(r.content)
        open(fn, 'wb').write(r.content)
        return name, 'nvss', 'ok', len(r.content)
    except Exception as e:
        return name, 'nvss', 'FAIL ' + str(e), 0

def fetch_cat(p, which):
    """DESI DR1, SDSS spectra, photometric redshifts in a box round the place."""
    name, ra, dec, fld = p
    fn = DATA + '%s_%s.json' % (name, which)
    if os.path.exists(fn):
        return name, which, 'have', os.path.getsize(fn)
    half = min(max(fld, 12.) * 0.75 / 60., 0.24)
    dra = half / np.cos(np.radians(dec))
    layer = {'desi': 'desi-spec-dr1/1', 'sdss': 'spec/1', 'photoz': 'photoz-dr9/1'}[which]
    url = 'https://www.legacysurvey.org/viewer/%s/cat.json?ralo=%.5f&rahi=%.5f&declo=%.5f&dechi=%.5f' % (layer, ra - dra, ra + dra, dec - half, dec + half)
    try:
        r = get(url)
        json.loads(r.text)
        open(fn, 'w').write(r.text)
        return name, which, 'ok', len(r.text)
    except Exception as e:
        return name, which, 'FAIL ' + str(e), 0

def fetch_ned(p):
    name, ra, dec, fld = p
    fn = DATA + '%s_ned.csv' % name
    if os.path.exists(fn):
        return name, 'ned', 'have', os.path.getsize(fn)
    rad = max(fld, 12.) * 0.7 / 60.
    q = "SELECT prefname,prefphytype,ra,dec,z,zflag,n_crosref FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',%.5f,%.5f,%.4f))=1" % (ra, dec, rad)
    try:
        r = get('https://ned.ipac.caltech.edu/tap/sync', params={'QUERY': q, 'LANG': 'ADQL', 'REQUEST': 'doQuery', 'FORMAT': 'csv'})
        open(fn, 'w').write(r.text)
        return name, 'ned', 'ok', len(r.text)
    except Exception as e:
        return name, 'ned', 'FAIL ' + str(e), 0

def fetch_vis(p, layer='ls-dr10', size_arcmin=None, tag='vis'):
    """Visible light picture on the same centre; pixel scale set so that the picture covers the field."""
    name, ra, dec, fld = p
    fn = DATA + '%s_%s_%s.jpg' % (name, tag, layer)
    if os.path.exists(fn):
        return name, layer, 'have', os.path.getsize(fn)
    w = (size_arcmin or fld) * 60.
    n = 800
    try:
        r = get('https://www.legacysurvey.org/viewer/cutout.jpg?ra=%.5f&dec=%.5f&layer=%s&pixscale=%.4f&size=%d' % (ra, dec, layer, w / n, n))
        open(fn, 'wb').write(r.content)
        return name, layer, 'ok', len(r.content)
    except Exception as e:
        return name, layer, 'FAIL ' + str(e), 0


def fetch_ps1(p, size_arcmin=None, tag='ps1', n=800, filters='gri'):
    """Pan-STARRS colour picture (i,r,g as red, green, blue) on the same centre and scale."""
    name, ra, dec, fld = p
    fn = DATA + '%s_%s.jpg' % (name, tag)
    if os.path.exists(fn):
        return name, tag, 'have', os.path.getsize(fn)
    try:
        t = get('https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=%.5f&dec=%.5f&filters=%s' % (ra, dec, filters)).text.strip().split('\n')
        head = t[0].split()
        rows = {r.split()[head.index('filter')]: r.split()[head.index('filename')] for r in t[1:]}
        w = (size_arcmin or fld) * 60. / 0.25
        r = get('https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra=%.5f&dec=%.5f&size=%d&output_size=%d&format=jpg&autoscale=99.5&red=%s&green=%s&blue=%s' % (ra, dec, int(round(w)), n, rows['i'], rows['r'], rows['g']))
        open(fn, 'wb').write(r.content)
        return name, tag, 'ok', len(r.content)
    except Exception as e:
        return name, tag, 'FAIL ' + str(e), 0


# ---------- reading and regridding maps ----------
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi

def load(name, kind):
    h = fits.open(DATA + '%s_%s.fits' % (name, kind))[0]
    d = np.squeeze(h.data).astype(float)
    w = WCS(h.header).celestial
    pix = abs(h.header['CDELT2']) * 3600.
    bmaj, bmin = h.header.get('BMAJ', 45. / 3600) * 3600., h.header.get('BMIN', 45. / 3600) * 3600.
    beam_pix = np.pi * bmaj * bmin / (4 * np.log(2)) / pix ** 2
    return d, w, pix, (bmaj, bmin), beam_pix

def off2sky(x, y, ra0, dec0):
    """tangent-plane offsets (arcmin, x east, y north) to sky (deg)"""
    x = np.radians(np.asarray(x, float) / 60.); y = np.radians(np.asarray(y, float) / 60.)
    d0 = np.radians(dec0)
    den = np.cos(d0) - y * np.sin(d0)
    ra = ra0 + np.degrees(np.arctan2(x, den))
    dec = np.degrees(np.arctan2(np.sin(d0) + y * np.cos(d0), np.hypot(x, den)))
    return ra % 360., dec

def sky2off(ra, dec, ra0, dec0):
    r = np.radians(np.asarray(ra, float) - ra0); d = np.radians(np.asarray(dec, float)); d0 = np.radians(dec0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r)
    x = np.cos(d) * np.sin(r) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r)) / c
    return np.degrees(x) * 60., np.degrees(y) * 60.

def regrid(name, kind, ra0, dec0, size, n, order=1, x0=0., y0=0.):
    """map on a north-up tangent grid: size arcmin, n pixels, row 0 at the south, column 0 at the east"""
    d, w, pix, bm, bp = load(name, kind)
    g = (np.arange(n) + 0.5) / n * size - size / 2.
    X, Y = np.meshgrid(x0 - g, y0 + g)
    ra, dec = off2sky(X, Y, ra0, dec0)
    px, py = w.all_world2pix(ra, dec, 0)
    bad = ~np.isfinite(d)
    dd = np.where(bad, 0, d)
    out = ndi.map_coordinates(dd, [py, px], order=order, cval=np.nan)
    if bad.any():
        b = ndi.map_coordinates(bad.astype(float), [py, px], order=1, cval=1.)
        out[b > 0.3] = np.nan
    return out, bm

def rms(d):
    """robust noise: clipped spread of the pixels about their median"""
    v = d[np.isfinite(d)].ravel()
    for _ in range(12):
        m = np.median(v); s = 1.4826 * np.median(abs(v - m))
        k = v[abs(v - m) < 3 * s]
        if len(k) == len(v): break
        v = k
    return float(np.std(v)) * 1.015, float(np.median(v))

# ---------- picture sheets ----------
def vis_image(name):
    from PIL import Image
    for f, lab in ((DATA + name + '_ps1.jpg', 'Pan-STARRS'), (DATA + name + '_vis_ls-dr10.jpg', 'Legacy')):
        if lab == 'Legacy' and os.path.exists(f) and os.path.getsize(f) < 20000: continue
        if lab == 'Pan-STARRS' and os.path.exists(DATA + name + '_vis_ls-dr10.jpg') and os.path.getsize(DATA + name + '_vis_ls-dr10.jpg') > 20000: continue
        if os.path.exists(f):
            return np.asarray(Image.open(f).convert('RGB')), lab
    return None, 'none'

def sheet(names, out, dpi=100):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import AsinhNorm
    P = {p[0]: p for p in places()}
    fig, ax = plt.subplots(len(names), 3, figsize=(15.6, 5.3 * len(names)), dpi=dpi)
    ax = np.atleast_2d(ax)
    for i, nm in enumerate(names):
        _, ra, dec, fld = P[nm]
        hi, bh = regrid(nm, 'high', ra, dec, fld, 700)
        lo, bl = regrid(nm, 'low', ra, dec, fld, 350)
        slo, _ = rms(load(nm, 'low')[0]); shi, _ = rms(load(nm, 'high')[0])
        ext = [fld / 2, -fld / 2, -fld / 2, fld / 2]
        a = ax[i, 0]
        vm = np.clip(np.nanpercentile(hi, 99.9), 12 * shi, 400 * shi)
        a.imshow(hi, origin='lower', extent=ext, cmap='inferno', norm=AsinhNorm(linear_width=4 * shi, vmin=-1.5 * shi, vmax=vm), interpolation='nearest')
        a.set_title('%s  sharp %.0f"  noise %.0f uJy/b  max %.1f mJy/b' % (nm, bh[0], shi * 1e6, np.nanmax(hi) * 1e3), fontsize=9)
        a = ax[i, 1]
        vm = np.clip(np.nanpercentile(lo, 99.8), 15 * slo, 400 * slo)
        a.imshow(lo, origin='lower', extent=ext, cmap='inferno', norm=AsinhNorm(linear_width=4 * slo, vmin=-1.5 * slo, vmax=vm), interpolation='bilinear')
        g = (np.arange(350) + 0.5) / 350 * fld - fld / 2
        a.contour(-g, g, lo, levels=slo * np.array([3, 6, 12, 24, 48, 96, 192, 384, 768, 1536]), colors=['cyan'] + ['w'] * 9, linewidths=[0.9] + [0.45] * 9)
        a.contour(-g, g, lo, levels=[-3 * slo], colors='lime', linewidths=0.6, linestyles='--')
        a.set_title('20" map  noise %.0f uJy/b  max %.1f mJy/b' % (slo * 1e6, np.nanmax(lo) * 1e3), fontsize=9)
        a = ax[i, 2]
        im, lab = vis_image(nm)
        if im is not None:
            a.imshow(im[::-1], origin='lower', extent=ext, interpolation='bilinear')
        a.contour(-g, g, lo, levels=slo * np.array([3]), colors='cyan', linewidths=0.8)
        g2 = (np.arange(700) + 0.5) / 700 * fld - fld / 2
        a.contour(-g2, g2, hi, levels=shi * np.array([4, 10, 25, 60, 150, 400, 1000]), colors='magenta', linewidths=0.5)
        a.set_title('visible light (%s)  cyan 20" 3 sigma, pink sharp map' % lab, fontsize=9)
        for a in ax[i]:
            a.set_xlim(fld / 2, -fld / 2); a.set_ylim(-fld / 2, fld / 2)
            st = 1 if fld <= 14 else 2
            t = np.arange(-int(fld / 2 // st) * st, fld / 2 + 0.01, st)
            a.set_xticks(t); a.set_yticks(t); a.tick_params(labelsize=7)
            a.grid(color='w', alpha=0.16, lw=0.4)
    fig.subplots_adjust(left=0.025, right=0.995, top=0.975, bottom=0.02, wspace=0.07, hspace=0.12)
    fig.savefig(out, pil_kwargs={'quality': 88})
    plt.close(fig)


# ---------- close views of the likely home galaxies ----------
CORE = {  # first guess of the core, arcmin offsets (east, north) from the place's centre, read off the sheets by eye
 'S1': [(-0.8, 2.1)], 'S2': [(-1.8, -0.85), (0.65, 0.3)], 'S3': [(-0.4, -0.3)], 'S4': [(0.7, -1.3)], 'S5': [(0.1, -0.3)],
 'S6': [(-0.5, 0.65)], 'S7': [(-2.65, 1.6)], 'S8': [(3.6, -0.2), (-0.6, 1.3)], 'S9': [(0.2, 2.1)], 'S10': [(-0.4, 0.3)],
 'S11': [(-2.0, -0.1)], 'S12': [(1.9, -0.9)], 'S13': [(0.8, -1.4)], 'S14': [(-0.4, -0.8)], 'S15': [(0.0, -1.3)],
 'S16': [(-0.2, -0.4)], 'S17': [(-2.8, 1.5)], 'S18': [(-0.1, -1.9)], 'S19': [(2.2, -2.1)], 'S20': [(-1.4, 2.5), (-2.6, -1.3)],
 'S21': [(-1.8, 2.2)], 'S22': [(1.3, 0.7), (-0.5, -1.3)], 'S23': [(-1.3, -0.4)], 'S24': [(0.3, 2.6)], 'S25': [(3.7, -0.5)],
 'S26': [(2.6, -0.1)], 'S27': [(1.0, -0.4)], 'S28': [(0.6, 0.2)], 'S29': [(-2.2, 0.5)], 'S30': [(-1.5, 0.0)]}
NO_LEGACY = ('S4', 'S7', 'S8', 'S14', 'S15', 'S16', 'S19', 'S21', 'S25', 'S29')

def fetch_core(nm, k, size=3.0):
    P = {p[0]: p for p in places()}
    _, ra, dec, fld = P[nm]
    x, y = CORE[nm][k]
    r, d = off2sky(x, y, ra, dec)
    q = ('%s_core%d' % (nm, k), float(r), float(d), size)
    if nm in NO_LEGACY or nm in ('S5', 'S11', 'S20'):
        return fetch_ps1(q, size, tag='zoom')
    return fetch_vis(q, 'ls-dr10', size, tag='zoom')

def near_spec(nm, x, y, rad):
    """galaxies with a measured or photometric redshift within rad arcmin of an offset position"""
    P = {p[0]: p for p in places()}
    _, ra, dec, fld = P[nm]
    out = []
    for w in ('desi', 'sdss', 'photoz'):
        fn = DATA + '%s_%s.json' % (nm, w)
        if not os.path.exists(fn): continue
        j = json.loads(open(fn).read())
        rd = j.get('rd') or []
        if not rd: continue
        rd = np.array(rd, float)
        X, Y = sky2off(rd[:, 0], rd[:, 1], ra, dec)
        k = np.where(np.hypot(X - x, Y - y) < rad)[0]
        for i in k:
            if w == 'photoz':
                out.append((w, round(float(X[i]), 2), round(float(Y[i]), 2), 'z=%.3f+-%.3f' % (j['phot_z_mean'][i], j['phot_z_std'][i])))
            else:
                nmx = j.get('name', [''] * len(rd))[i]
                out.append((w, round(float(X[i]), 2), round(float(Y[i]), 2), str(nmx)))
    return out

def core_sheet(items, out, size=3.0, ncol=3, lev=(4, 10, 25, 60, 150, 400, 1000)):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from PIL import Image
    P = {p[0]: p for p in places()}
    nrow = int(np.ceil(len(items) / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 5.35 * nrow), dpi=100)
    ax = np.atleast_2d(ax)
    for a in ax.ravel(): a.axis('off')
    for a, (nm, k) in zip(ax.ravel(), items):
        a.axis('on')
        _, ra, dec, fld = P[nm]
        x, y = CORE[nm][k]
        r, d = off2sky(x, y, ra, dec)
        ps = DATA + '%s_core%d_zoom.jpg' % (nm, k); lg = DATA + '%s_core%d_zoom_ls-dr10.jpg' % (nm, k)
        f = ps if os.path.exists(ps) else lg
        ext = [x + size / 2, x - size / 2, y - size / 2, y + size / 2]
        if os.path.exists(f): a.imshow(np.asarray(Image.open(f).convert('RGB'))[::-1], origin='lower', extent=ext)
        hi, bh = regrid(nm, 'high', float(r), float(d), size, 300)
        shi, _ = rms(load(nm, 'high')[0])
        g = (np.arange(300) + 0.5) / 300 * size - size / 2
        a.contour(x - g, y + g, hi, levels=shi * np.array(lev), colors='magenta', linewidths=0.7)
        a.set_xlim(ext[0], ext[1]); a.set_ylim(ext[2], ext[3])
        a.set_title('%s core%d  %.4f %+.4f  %s  peak %.1f mJy/b' % (nm, k, r, d, 'PS1' if f == ps else 'Legacy', np.nanmax(hi) * 1e3), fontsize=9)
        a.tick_params(labelsize=7); a.grid(color='w', alpha=0.15, lw=0.4)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs={'quality': 88}); plt.close(fig)


# ---------- islands of the 20 arcsecond map and compact sources of the sharp map ----------
def grid20(nm):
    """native 20 arcsec map with offsets (arcmin) of every pixel"""
    P = {p[0]: p for p in places()}
    _, ra, dec, fld = P[nm]
    d, w, pix, bm, bp = load(nm, 'low')
    yy, xx = np.indices(d.shape)
    r, dc = w.all_pix2world(xx, yy, 0)
    X, Y = sky2off(r, dc, ra, dec)
    s, m = rms(d)
    return d, X, Y, pix, bp, s, fld

def islands(nm, nsig=3., minpix=12):
    d, X, Y, pix, bp, s, fld = grid20(nm)
    lab, n = ndi.label(np.nan_to_num(d) > nsig * s, structure=np.ones((3, 3)))
    out = []
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        m = lab[sl] == i
        if m.sum() < minpix: continue
        v = d[sl][m]; x = X[sl][m]; y = Y[sl][m]
        k = np.argmax(v)
        out.append(dict(id=i, flux=v.sum() / bp * 1e3, peak=v.max() * 1e3, px=x[k], py=y[k], npix=int(m.sum()),
                        x0=x.min(), x1=x.max(), y0=y.min(), y1=y.max(), sn=v.max() / s))
    return lab, out, (d, X, Y, pix, bp, s, fld)

def compact(nm, nsig=6.):
    """compact sources on the sharp map: peaks left after a small opening (local background) is taken off"""
    P = {p[0]: p for p in places()}
    _, ra, dec, fld = P[nm]
    d, w, pix, bm, bp = load(nm, 'high')
    s, m = rms(d)
    dd = np.nan_to_num(d)
    nb = int(round(2.6 * bm[0] / pix)) | 1
    bg = ndi.median_filter(dd, size=nb)
    t = dd - bg
    mx = ndi.maximum_filter(t, size=int(round(1.2 * bm[0] / pix)) | 1)
    # local noise (artefacts near bright sources)
    loc = 1.4826 * ndi.median_filter(abs(t), size=61)
    loc = np.maximum(loc, s)
    py, px = np.where((t == mx) & (t > nsig * loc))
    out = []
    for y, x in zip(py, px):
        r, dc = w.all_pix2world(x, y, 0)
        X, Y = sky2off(r, dc, ra, dec)
        if max(abs(X), abs(Y)) > fld * 0.62: continue
        h = nb // 2
        y0, x0 = max(0, y - h), max(0, x - h)
        cut = t[y0:y + h + 1, x0:x + h + 1]
        # flux over peak in a small box: about 1 for a point
        q = cut[cut > 0.2 * t[y, x]].sum() / bp / t[y, x] if t[y, x] > 0 else np.nan
        out.append((round(float(X), 2), round(float(Y), 2), t[y, x] * 1e3, d[y, x] * 1e3, q))
    return sorted(out, key=lambda a: -a[2]), s

def label_sheet(names, out, half=None):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import AsinhNorm
    fig, ax = plt.subplots(2, 2, figsize=(15.6, 15.9), dpi=100)
    txt = []
    for a, nm in zip(ax.ravel(), names):
        lab, isl, (d, X, Y, pix, bp, s, fld) = islands(nm)
        h = (half or {}).get(nm, fld * 0.62)
        P = {p[0]: p for p in places()}
        _, ra, dec, _ = P[nm]
        im, _b = regrid(nm, 'low', ra, dec, 2 * h, 500)
        vm = np.clip(np.nanpercentile(im, 99.7), 15 * s, 300 * s)
        g = (np.arange(500) + 0.5) / 500 * 2 * h - h
        a.imshow(im, origin='lower', extent=[h, -h, -h, h], cmap='inferno', norm=AsinhNorm(linear_width=4 * s, vmin=-1.5 * s, vmax=vm))
        a.contour(-g, g, im, levels=[3 * s], colors='cyan', linewidths=0.8)
        a.contour(-g, g, im, levels=[-3 * s], colors='lime', linewidths=0.5)
        a.contour(-g, g, im, levels=s * np.array([6, 12, 24, 48, 96, 192, 384, 768]), colors='w', linewidths=0.35)
        txt.append('### %s noise %.0f uJy/b' % (nm, s * 1e6))
        for q in sorted(isl, key=lambda q: -q['flux']):
            if min(abs(q['x0']), abs(q['x1']), abs(q['px'])) > h or min(abs(q['y0']), abs(q['y1']), abs(q['py'])) > h: continue
            if q['flux'] > 1.2 or q['npix'] > 60:
                a.text(np.clip(q['x1'], -h, h), np.clip(q['y1'], -h, h), str(q['id']), color='yellow', fontsize=9)
                if q['flux'] > 3: txt.append('isl %d S=%.1f pk=%.1f at (%.2f,%.2f) x %.1f..%.1f y %.1f..%.1f' % (q['id'], q['flux'], q['peak'], q['px'], q['py'], q['x0'], q['x1'], q['y0'], q['y1']))
        cs, sh = compact(nm)
        for k, c in enumerate(cs[:40]):
            if max(abs(c[0]), abs(c[1])) > h: continue
            a.plot([c[0]], [c[1]], 'o', mfc='none', mec='lime', ms=9, mew=0.8)
            a.text(c[0] - 0.012 * 2 * h, c[1], 'c%d' % k, color='lime', fontsize=8)
            txt.append('  c%d (%.2f,%.2f) pk %.2f (map %.2f) q=%.1f' % (k, c[0], c[1], c[2], c[3], c[4]))
        a.set_title('%s  20" map, islands (yellow), compact sources of the sharp map (green)' % nm, fontsize=10)
        a.set_xlim(h, -h); a.set_ylim(-h, h)
        st = 1 if h <= 8 else 2
        t = np.arange(-int(h // st) * st, h + 0.01, st); a.set_xticks(t); a.set_yticks(t); a.tick_params(labelsize=8)
        a.grid(color='w', alpha=0.15, lw=0.4)
    fig.tight_layout(); fig.savefig(out, pil_kwargs={'quality': 88}); plt.close(fig)
    return '\n'.join(txt)


# ---------- wide view: is the source part of something bigger? ----------
def smooth_jy(d, pix, b0, b1):
    """convolve a Jy/beam map from round beam b0 to b1 (arcsec); result in Jy per new beam"""
    sg = np.sqrt(b1 ** 2 - b0 ** 2) / 2.3548 / pix
    bad = ~np.isfinite(d)
    return ndi.gaussian_filter(np.where(bad, 0, d), sg) * (b1 / b0) ** 2

def wide_sheet(names, out, b1=60., ncol=4):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import AsinhNorm
    nrow = int(np.ceil(len(names) / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(3.9 * ncol, 4.05 * nrow), dpi=100)
    P = {p[0]: p for p in places()}
    for a in np.atleast_2d(ax).ravel(): a.axis('off')
    for a, nm in zip(np.atleast_2d(ax).ravel(), names):
        a.axis('on')
        d, X, Y, pix, bp, s, fld = grid20(nm)
        m = smooth_jy(d, pix, 20., b1)
        s1, md = rms(m[20:-20, 20:-20])
        h = 24.
        g = np.linspace(-h, h, 400)
        # nearest native pixel for each display pixel (small tilt of the grid is kept)
        _, ra, dec, _ = P[nm]
        w = load(nm, 'low')[1]
        GX, GY = np.meshgrid(-g, g)
        r, dc = off2sky(GX, GY, ra, dec)
        px, py = w.all_world2pix(r, dc, 0)
        im = ndi.map_coordinates(m, [py, px], order=1, cval=np.nan)
        a.imshow(im, origin='lower', extent=[h, -h, -h, h], cmap='inferno', norm=AsinhNorm(linear_width=5 * s1, vmin=-2 * s1, vmax=150 * s1))
        a.contour(-g, g, im, levels=[3 * s1], colors='cyan', linewidths=0.6)
        a.contour(-g, g, im, levels=[-3 * s1], colors='lime', linewidths=0.4)
        f = fld / 2
        a.plot([f, -f, -f, f, f], [-f, -f, f, f, -f], color='w', lw=0.7)
        a.set_title('%s  %.0f" beam, 3 sigma=%.1f mJy/b' % (nm, b1, 3e3 * s1), fontsize=9)
        a.set_xticks(range(-20, 21, 10)); a.set_yticks(range(-20, 21, 10)); a.tick_params(labelsize=7)
        a.set_xlim(h, -h); a.set_ylim(-h, h)
    fig.tight_layout(); fig.savefig(out, pil_kwargs={'quality': 88}); plt.close(fig)


# ---------- large view of one area: sharp map beside visible light ----------
def fetch_big(nm, x, y, size, tag, n=1000):
    P = {p[0]: p for p in places()}
    _, ra, dec, fld = P[nm]
    r, d = off2sky(x, y, ra, dec)
    q = ('%s_%s' % (nm, tag), float(r), float(d), size)
    if nm in NO_LEGACY or nm in ('S5', 'S11', 'S20'):
        fn = DATA + '%s_%s_big.jpg' % (nm, tag)
        res = fetch_ps1(q, size, tag='big', n=n)
        return fn, res
    fn = DATA + '%s_%s_big_ls-dr10.jpg' % (nm, tag)
    if not os.path.exists(fn):
        for k in range(4):
            try:
                rr = get('https://www.legacysurvey.org/viewer/cutout.jpg?ra=%.5f&dec=%.5f&layer=ls-dr10&pixscale=%.4f&size=%d' % (r, d, size * 60. / n, n))
                open(fn, 'wb').write(rr.content); return fn, 'ok'
            except Exception as e:
                time.sleep(6)
        return fn, 'FAIL'
    return fn, 'have'

def big_view(items, out, marks=None, lev=(3, 6, 12, 24, 48, 96, 192, 384, 768)):
    """items: (place, x0, y0, size, tag)"""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import AsinhNorm
    from PIL import Image
    P = {p[0]: p for p in places()}
    fig, ax = plt.subplots(len(items), 2, figsize=(15.6, 7.95 * len(items)), dpi=100)
    ax = np.atleast_2d(ax)
    for i, (nm, x0, y0, size, tag) in enumerate(items):
        _, ra, dec, fld = P[nm]
        fn, res = fetch_big(nm, x0, y0, size, tag)
        n = 700
        g = (np.arange(n) + 0.5) / n * size - size / 2
        r, d = off2sky(x0, y0, ra, dec)
        hi, bh = regrid(nm, 'high', float(r), float(d), size, n)
        lo, bl = regrid(nm, 'low', float(r), float(d), size, n)
        sh, _ = rms(load(nm, 'high')[0]); sl, _ = rms(load(nm, 'low')[0])
        ext = [x0 + size / 2, x0 - size / 2, y0 - size / 2, y0 + size / 2]
        a = ax[i, 0]
        vm = np.clip(np.nanpercentile(hi, 99.7), 12 * sh, 250 * sh)
        a.imshow(hi, origin='lower', extent=ext, cmap='inferno', norm=AsinhNorm(linear_width=5 * sh, vmin=-1.5 * sh, vmax=vm))
        a.contour(x0 - g, y0 + g, lo, levels=[3 * sl], colors='cyan', linewidths=0.6)
        a.set_title('%s sharp map (%.0f"), cyan 20" 3 sigma' % (nm, bh[0]), fontsize=10)
        b = ax[i, 1]
        if os.path.exists(fn):
            b.imshow(np.asarray(Image.open(fn).convert('RGB'))[::-1], origin='lower', extent=ext)
        b.contour(x0 - g, y0 + g, ndi.gaussian_filter(np.nan_to_num(hi), 1.0), levels=sh * np.array(lev), colors='magenta', linewidths=0.55)
        b.contour(x0 - g, y0 + g, lo, levels=[3 * sl], colors='cyan', linewidths=0.7)
        b.set_title('%s visible light, pink sharp map from 3 sigma' % nm, fontsize=10)
        for q in (a, b):
            q.set_xlim(ext[0], ext[1]); q.set_ylim(ext[2], ext[3])
            st = 0.5 if size <= 7 else 1
            q.set_xticks(np.arange(np.ceil(ext[1] / st) * st, ext[0] + 1e-6, st)); q.set_yticks(np.arange(np.ceil(ext[2] / st) * st, ext[3] + 1e-6, st))
            q.tick_params(labelsize=7); q.grid(color='w', alpha=0.13, lw=0.4)
            for (mx, my, t) in (marks or {}).get(nm, []):
                q.plot([mx], [my], '+', color='lime', ms=7, mew=0.8); q.text(mx, my, t, color='lime', fontsize=7)
    fig.tight_layout(); fig.savefig(out, pil_kwargs={'quality': 89}); plt.close(fig)


# ---------- regions chosen by eye (arcmin offsets, east and north positive) ----------
# poly: outline inside which 3 sigma light may belong to the source; cut: unrelated compact sources (x, y, radius)
# drop: polygons thrown away as a whole; psf: bright unrelated points fitted and taken off first
def box(x0, x1, y0, y1): return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
CFG = {
 'S1': dict(poly=box(-3.4, 3.7, -3.4, 3.6), cut=[], drop=[box(.42, 2.3, .55, 2.9)]),
 'S2': dict(poly=box(-3.5, 2.1, -4.5, 4.4), cut=[(-2.97, 2.47, .45)], drop=[[(1.95, 1.05), (0.0, 1.05), (-0.25, 0.3), (0.0, -0.5), (1.95, -0.5)]]),
 'S3': dict(poly=box(-3.3, 4.0, -3.8, 3.6), cut=[], minus=12.0),
 'S4': dict(poly=box(-3.9, 4.1, -2.45, 2.5), cut=[(1.08, -1.76, .42)], drop=[box(-2.7, -1.4, 2.35, 3.8)]),
 'S5': dict(poly=box(-4.95, 4.75, -3.9, 4.3), drop=[box(-5.0, -4.0, 2.9, 4.5), box(-3.4, -2.5, 3.3, 4.2)], cut=[(1.45, 2.90, .85), (-1.03, 3.10, .45), (-3.60, -.50, .35), (-1.23, -1.28, .3), (-1.15, 1.77, .3)]),
 'S6': dict(poly=box(-2.4, 1.75, -4.4, 4.4), cut=[(1.09, 1.59, .42), (-1.67, -2.14, .3), (1.45, 1.2, .3)]),
 'S7': dict(poly=box(-3.2, 2.8, -4.6, 4.9), cut=[(-.77, .65, .42), (-2.24, -3.85, .35)], drop=[box(1.6, 2.4, 1.6, 2.7), box(-3.3, -2.25, -1.95, -1.2), box(-3.3, -2.8, -.9, -.2)]),
 'S8': dict(poly=[(-3.0, -3.6), (4.8, -3.6), (4.8, 2.0), (1.8, 5.5), (-2.4, 5.5), (-3.0, 1.0)], cut=[(3.24, .86, .45), (-2.63, -.01, .33), (.35, 3.95, .25), (-1.97, 3.70, .35), (-.65, 1.27, .60)]),
 'S9': dict(poly=box(-5.0, 4.6, -2.7, 3.6), cut=[(-1.18, -2.18, .36)], drop=[box(3.3, 4.6, 1.8, 4.3)]),
 'S10': dict(poly=box(-3.7, 3.9, -5.0, 3.8), cut=[(2.67, 2.06, .42)], drop=[[(-0.35, -1.75), (-1.2, -1.75), (-2.9, -2.4), (-2.9, -3.5), (-1.6, -3.4), (-0.35, -2.6)], box(-.1, .9, 3.2, 4.3)]),
 'S11': dict(poly=[(1.3, -1.45), (1.3, 1.5), (.6, 2.3), (-1.7, 2.3), (-3.3, 1.1), (-3.6, 0), (-3.7, -3.3), (-2.9, -4.2), (-1.9, -4.2), (-.3, -3.2)], cut=[]),
 'S12': dict(poly=[(6.2, -3.2), (4.6, -4.0), (-.2, -.95), (-3.55, .85), (-5.6, 2.0), (-5.6, 3.7), (-4.0, 3.5), (-.5, 1.75), (2.2, .6), (6.2, -2.0)], cut=[(-.67, .78, .45), (-.38, -.28, .33)], drop=[box(-4.4, -3.55, .8, 1.75)]),
 'S13': dict(poly=box(-2.7, 3.6, -3.4, 3.7), cut=[(1.60, -1.64, .33), (-.95, -1.42, .36), (.88, -2.40, .3)]),
 'S14': dict(poly=box(-3.7, 3.1, -5.1, 5.1), cut=[(-2.48, 4.30, .38)]),
 'S15': dict(poly=[(-4.4, -6.9), (1.9, -6.9), (1.9, -3.6), (1.4, -2.9), (1.4, -1.9), (2.0, -.8), (2.0, .8), (4.6, 1.7), (4.6, 6.1), (-.8, 6.1), (-.8, 1.0), (1.0, .2), (.2, -.3), (-.9, -.7), (-2.6, -1.5), (-4.0, -3.0)], psf=[(.31, -1.23), (-.38, -1.39)], own=[1], cut=[(-.21, -3.69, .38), (2.52, 4.78, .3)]),
 'S16': dict(poly=box(-3.1, 2.8, -3.0, 2.9), cut=[(-.62, -1.72, .35)]),
 'S17': dict(poly=box(-4.1, 4.5, -4.8, 5.6), cut=[(3.31, -2.95, .42), (3.88, -2.85, .36), (3.67, -2.25, .3), (1.44, -3.39, .36), (-1.18, 4.80, .4), (.59, .89, .36), (1.35, -.43, .33)], drop=[box(2.4, 4.1, -1.4, -.2), box(-.5, .4, 3.8, 4.8)]),
 'S18': dict(poly=box(-2.6, 3.2, -5.6, 5.6), cut=[(-.78, 2.52, .33)], drop=[box(2.15, 3.3, -2.35, -1.5)]),
 'S19': dict(poly=[(4.7, -1.3), (4.7, 2.9), (-4.4, 4.0), (-4.4, .3), (-2.4, -1.0), (-1.6, -2.4), (1.4, -2.7), (1.4, -4.0), (3.7, -4.0), (3.7, -1.6)], cut=[(.55, .93, .3), (2.67, .10, .3)], drop=[box(1.0, 2.2, 2.6, 3.7)]),
 'S20': dict(poly=box(-4.1, 4.6, -2.15, 5.6), cut=[(-1.66, 3.77, .3), (.05, .0, .25)]),
 'S21': dict(poly=box(-4.4, 3.5, -4.6, 4.4), cut=[(-1.60, 1.43, .32), (-.08, .82, .3), (1.19, 3.21, .3), (-3.59, -.05, .28)], drop=[box(-.7, .2, 3.7, 4.6), box(-1.75, -.95, 3.0, 3.75)]),
 'S22': dict(poly=[(6.3, 3.0), (6.3, 4.8), (2.0, 4.0), (1.7, 1.7), (-.6, .2), (-2.2, -1.2), (-4.0, -.3), (-6.8, -.5), (-6.8, -4.6), (-2.0, -5.0), (-1.9, -3.2), (.4, -2.3), (.4, -.3), (4.9, .2), (4.9, 2.6)], cut=[(4.30, 3.60, .42), (-3.13, -.8, .3)]),
 'S23': dict(poly=[(4.9, 4.8), (4.9, 2.4), (3.0, 1.7), (.5, -.35), (-.9, -.7), (-2.9, -3.0), (-2.9, -5.1), (-4.7, -5.1), (-4.7, -1.4), (-2.6, -.8), (-.9, .5), (1.1, 1.6), (3.0, 4.8)], cut=[]),
 'S24': dict(poly=box(-4.1, 3.5, -3.5, 3.9), cut=[], drop=[box(-4.2, -2.95, -3.2, -2.0)]),
 'S25': dict(poly=[(6.6, .4), (6.6, -1.2), (3.4, -1.35), (1.9, -1.9), (-.6, -2.0), (-3.0, -.4), (-4.65, .2), (-4.65, 1.7), (-2.0, 1.6), (-1.5, .3), (.2, -.9), (2.8, .3)], cut=[(1.20, -1.53, .28)]),
 'S26': dict(poly=box(-3.7, 3.8, -3.3, 2.2), cut=[(-1.58, -1.04, .3), (-.65, .92, .3)], drop=[box(-3.8, -2.85, -3.4, -2.35)]),
 'S27': dict(poly=box(-3.6, 3.4, -3.6, 3.0), cut=[(.05, 1.70, .3)]),
 'S28': dict(poly=[(2.0, 1.4), (1.6, -4.6), (-.2, -4.6), (-.3, -1.6), (-3.6, -1.6), (-3.6, 3.9), (.1, 3.9), (.1, 1.6)], cut=[(-1.04, -1.78, .42)]),
 'S29': dict(poly=box(-3.6, 3.6, -2.3, 1.4), cut=[(.67, .48, .42), (-1.61, -.72, .3)]),
 'S30': dict(poly=box(-2.8, 2.8, -2.3, 3.0), cut=[(1.89, .48, .3)]),
}

def in_poly(X, Y, poly):
    from matplotlib.path import Path
    return Path(np.array(poly)).contains_points(np.c_[X.ravel(), Y.ravel()]).reshape(X.shape)

def fill_disc(d, X, Y, x, y, r, ring=.38):
    """replace a disc by a plane fitted to the ring round it (outliers clipped); returns new map and what was taken"""
    R = np.hypot(X - x, Y - y)
    i = R < r; o = (R >= r) & (R < r + ring) & np.isfinite(d)
    A = np.c_[np.ones(o.sum()), X[o] - x, Y[o] - y]; v = d[o]; k = np.ones(len(v), bool)
    for _ in range(5):
        c, *_z = np.linalg.lstsq(A[k], v[k], rcond=None)
        res = v - A @ c; sg = 1.4826 * np.median(abs(res[k] - np.median(res[k]))) + 1e-9
        k2 = abs(res) < 3 * sg
        if (k2 == k).all() or k2.sum() < 8: break
        k = k2
    f = c[0] + c[1] * (X[i] - x) + c[2] * (Y[i] - y)
    lo, hi = np.percentile(v, [2, 98]); f = np.clip(f, lo, hi)
    dd = d.copy(); took = d[i] - f; dd[i] = f
    return dd, took.sum()

def fit_points(d, X, Y, pts, fwhm, r=1.05):
    """beam-shaped points at given places plus a plane, fitted together; positions may move a little"""
    from scipy.optimize import least_squares
    R = np.min([np.hypot(X - x, Y - y) for x, y in pts], axis=0); m = (R < r) & np.isfinite(d)
    x, y, v = X[m], Y[m], d[m]; sg = fwhm / 60. / 2.3548; n = len(pts)
    def model(p):
        M = p[-3] + p[-2] * x + p[-1] * y
        for i in range(n):
            M = M + p[4 * i] * np.exp(-((x - p[4 * i + 1]) ** 2 + (y - p[4 * i + 2]) ** 2) / 2 / (sg * p[4 * i + 3]) ** 2)
        return M
    p0 = []
    for (a, b) in pts:
        p0 += [v[np.argmin(np.hypot(x - a, y - b))], a, b, 1.02]
    p0 += [0., 0., 0.]
    lo = []; hi = []
    for (a, b) in pts:
        lo += [0, a - .08, b - .08, .97]; hi += [np.inf, a + .08, b + .08, 1.25]
    sc = np.nanmax(v)
    f = least_squares(lambda p: (model(p) - v) / sc, p0, bounds=(lo + [-np.inf] * 3, hi + [np.inf] * 3), x_scale=[sc, .02, .02, .05] * n + [sc * 1e-3] * 3)
    return f.x

def prepare(nm):
    """20 arcsec map with the unrelated sources taken off; returns map, offsets, the mask of the source, notes"""
    d, X, Y, pix, bp, s, fld = grid20(nm)
    d = np.nan_to_num(d); c = CFG[nm]; taken = []
    dd = d.copy()
    if c.get('psf'):
        p = fit_points(d, X, Y, c['psf'], 20.)
        for i in range(len(c['psf'])):
            g = p[4 * i] * np.exp(-((X - p[4 * i + 1]) ** 2 + (Y - p[4 * i + 2]) ** 2) / 2 / (20. / 60 / 2.3548 * p[4 * i + 3]) ** 2)
            S = p[4 * i] * p[4 * i + 3] ** 2
            taken.append(('psf', c['psf'][i], S * 1e3, i in c.get('own', [])))
            if i not in c.get('own', []): dd = dd - g
    for (x, y, r) in c.get('cut', []):
        dd, t = fill_disc(dd, X, Y, x, y, r)
        taken.append(('cut', (x, y), t / bp * 1e3, False))
    P = in_poly(X, Y, c['poly'])
    for q in c.get('drop', []): P &= ~in_poly(X, Y, q)
    lab, n = ndi.label((dd > 3 * s) & P, structure=np.ones((3, 3)))
    size = ndi.sum(np.ones_like(dd), lab, range(1, n + 1))
    keep = np.isin(lab, 1 + np.where(size >= c.get('minpix', 45))[0])
    return d, dd, X, Y, pix, bp, s, P, keep, taken

def span(X, Y, m):
    from scipy.spatial import ConvexHull
    p = np.c_[X[m], Y[m]]; h = p[ConvexHull(p).vertices]
    D = np.hypot(h[:, None, 0] - h[None, :, 0], h[:, None, 1] - h[None, :, 1]); i, j = np.unravel_index(D.argmax(), D.shape)
    return D[i, j], h[i], h[j]

def flux144(nm):
    d, dd, X, Y, pix, bp, s, P, m, taken = prepare(nm)
    S3 = dd[m].sum() / bp * 1e3 - CFG[nm].get('minus', 0.)
    # local zero level: ring 1.2 to 4 arcmin outside the source, all 2.5 sigma light left out
    dist = ndi.distance_transform_edt(~m) * pix / 60.
    ring = (dist > 1.2) & (dist < 4.) & (ndi.maximum_filter(d, 9) < 3.0 * s)
    zero = float(np.median(d[ring])) if ring.sum() > 200 else 0.
    N = m.sum() / bp
    # wider outline: 3 sigma of the 45 arcsec map, joined to the source, inside the polygon
    sm = smooth_jy(dd, pix, 20., 45.); s45, _ = rms(sm[20:-20, 20:-20])
    big = ndi.binary_dilation(P, iterations=int(20 / pix))
    lab, n = ndi.label((sm > 3 * s45) & big)
    ids = np.unique(lab[m]); w = np.isin(lab, ids[ids > 0]) | m
    Sw = dd[w].sum() / bp * 1e3 - CFG[nm].get('minus', 0.)
    Sd = dd[ndi.binary_dilation(m, iterations=3) & big].sum() / bp * 1e3
    L, a, b = span(X, Y, m)
    return dict(place=nm, noise=s * 1e3, S3=S3, Swide=Sw, Sdil=Sd, zero_uJy=zero * 1e6, beams=N, beams_wide=w.sum() / bp, stat=s * np.sqrt(N) * 1e3,
                size=L, e0=tuple(np.round(a, 2)), e1=tuple(np.round(b, 2)), size_wide=span(X, Y, w)[0], taken=taken)


# ---------- 1400 MHz: NVSS over the same area ----------
def nvss(nm, pts_extra=(), parts=None, verbose=False):
    """light at 1400 MHz of the same source: the 144 MHz map of the source alone, at the 45 arcsec beam, sets the area;
    unrelated points are fitted together with it and taken off"""
    d, dd, X, Y, pix, bp, s, P, m, taken = prepare(nm)
    src = np.where(ndi.binary_dilation(m, iterations=2) & (dd > 0), dd, 0)
    T = smooth_jy(src, pix, 20., 45.)
    PL = {p[0]: p for p in places()}
    _, ra0, dec0, fld = PL[nm]
    N, wn, pn, bmn, _x = load(nm, 'nvss')
    bn = np.pi * 45. ** 2 / (4 * np.log(2)) / pn ** 2
    yy, xx = np.indices(N.shape); r, dc = wn.all_pix2world(xx, yy, 0)
    XN, YN = sky2off(r, dc, ra0, dec0)
    wl = load(nm, 'low')[1]
    px, py = wl.all_world2pix(r, dc, 0)
    TN = ndi.map_coordinates(T, [py, px], order=1, cval=0.)
    MN = ndi.map_coordinates(m.astype(float), [py, px], order=1, cval=0.) > .5
    # neighbours: LoTSS islands and cut points near the source
    lab, isl, _q = islands(nm)
    pts = [(x, y, v) for k, (x, y), v, own in taken if not own and v > 3.0]
    near = ndi.distance_transform_edt(~m) * pix / 60.
    for q in isl:
        j = np.argmin(np.hypot(X - q['px'], Y - q['py'])); dist = near.ravel()[j]
        if q['flux'] > 6 and .2 < dist < 2.6 and not m.ravel()[j] and not any(np.hypot(q['px'] - a[0], q['py'] - a[1]) < .5 for a in pts):
            pts.append((q['px'], q['py'], q['flux']))
    pts += list(pts_extra)
    sn, md = rms(N)
    dN = ndi.distance_transform_edt(~MN) * pn / 60.
    fit = (dN < 2.2) & np.isfinite(N)
    sg = 45. / 60 / 2.3548
    cols = [TN[fit]] + [np.exp(-((XN[fit] - a) ** 2 + (YN[fit] - b) ** 2) / 2 / sg ** 2) for a, b, v in pts]
    far = (dN > 1.0) & (dN < 5) & (abs(N) < 3 * sn); zero = float(np.mean(N[far])) if far.sum() > 300 else 0.
    A = np.array(cols).T
    c, *_z = np.linalg.lstsq(A, N[fit] - zero, rcond=None)
    # points that cannot be told apart from the source at 45 arcsec: keep them within 0 and an index of +0.6; S3's point is set from an index of -0.75
    for i, (a, b, v) in enumerate(pts): c[1 + i] = np.clip(c[1 + i], 0, v * 1e-3 * 3.9)
    if nm == 'S3':
        for i, (a, b, v) in enumerate(pts):
            if np.hypot(a + .6, b + .73) < .1: c[1 + i] = 2.5e-3
    clean = N - zero
    if nm == 'S3': clean = clean - 2.5e-3 * np.exp(-((XN + .60) ** 2 + (YN + .73) ** 2) / 2 / sg ** 2)
    for (a, b, v), q in zip(pts, c[1:]): clean = clean - q * np.exp(-((XN - a) ** 2 + (YN - b) ** 2) / 2 / sg ** 2)
    Ap = dN < .42
    corr = TN.sum() / TN[Ap].sum()
    Sap = clean[Ap].sum() / bn * corr * 1e3
    nb = Ap.sum() / bn
    err = np.hypot(sn * np.sqrt(nb) * corr * 1.15, .1e-3 * nb) * 1e3
    S144 = src.sum() / bp * 1e3
    al = np.log(max(Sap, 1e-3) / S144) / np.log(1400 / 144.)
    out = dict(place=nm, S1400=Sap, err=err, S1400_template=c[0] * S144, corr=corr, rms=sn * 1e3, zero=zero * 1e3, beams=nb, S144=S144, alpha=al,
               pts=[(round(float(a), 2), round(float(b), 2), round(float(v), 1), round(float(q) * 1e3, 1)) for (a, b, v), q in zip(pts, c[1:])])
    if parts:
        out['parts'] = {}
        QQ = np.zeros(X.shape, bool); QQN = np.zeros(XN.shape, bool)
        for k, poly in parts.items():
            Q = in_poly(X, Y, poly) if poly else ~QQ
            QQ |= Q; p144 = np.where(Q, src, 0); t144 = smooth_jy(p144, pix, 20., 45.)
            QN = (in_poly(XN, YN, poly) if poly else ~QQN) & Ap; QQN |= QN
            # share of the 45 arcsec light inside the part's own area that comes from the part itself
            tn = ndi.map_coordinates(t144, [py, px], order=1, cval=0.)
            S1 = clean[QN].sum() / bn * 1e3; L1 = TN[QN].sum() / bn * 1e3
            e1 = sn * np.sqrt(QN.sum() / bn) * 1.15 * 1e3
            out['parts'][k] = dict(S144=p144.sum() / bp * 1e3, in45_144=L1, in45_1400=S1, err=e1, alpha=np.log(max(S1, e1 * .5) / L1) / np.log(1400 / 144.), da=e1 / max(S1, e1) / np.log(1400 / 144.))
    return out, (N, clean, XN, YN, TN, MN, Ap, sn)


def scale_check(nm, smin=30.):
    """brightness scale check: spectral index of the compact isolated sources of the field (middle value should lie near -0.75)"""
    lab, isl, (d, X, Y, pix, bp, s, fld) = islands(nm)
    PL = {p[0]: p for p in places()}
    _, ra0, dec0, _ = PL[nm]
    N, wn, pn, bmn, _x = load(nm, 'nvss')
    bn = np.pi * 45. ** 2 / (4 * np.log(2)) / pn ** 2
    yy, xx = np.indices(N.shape); r, dc = wn.all_pix2world(xx, yy, 0); XN, YN = sky2off(r, dc, ra0, dec0)
    sn, md = rms(N); out = []
    for q in isl:
        if q['flux'] < smin or max(abs(q['px']), abs(q['py'])) > 22: continue
        if q['flux'] / q['peak'] > 1.7: continue
        oth = [o for o in isl if o is not q and o['flux'] > .08 * q['flux'] and np.hypot(o['px'] - q['px'], o['py'] - q['py']) < 1.7]
        if oth: continue
        R = np.hypot(XN - q['px'], YN - q['py']); a = R < .75
        if a.sum() < 100: continue
        S = N[a].sum() / bn / (1 - np.exp(-.75 ** 2 / 2 / (45 / 60 / 2.3548) ** 2)) * 1e3
        e = sn * np.sqrt(a.sum() / bn) * 1e3
        out.append((np.log(max(S, e) / q['flux']) / np.log(1400 / 144.), q['flux'], S, e, q['px'], q['py']))
    return out


def fetch_sv(p, survey, tag, pixels=480, size=.8):
    """any other SkyView survey, one request at a time"""
    name, ra, dec, fld = p
    fn = DATA + '%s_%s.fits' % (name, tag)
    if os.path.exists(fn) and os.path.getsize(fn) > 5000: return name, tag, 'have', os.path.getsize(fn)
    try:
        r = get('https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl', params={'Position': '%.5f,%.5f' % (ra, dec), 'Survey': survey, 'Return': 'FITS', 'Pixels': pixels, 'Size': size})
        if r.content[:6] != b'SIMPLE': return name, tag, 'notfits ' + r.content[:120].decode('latin1').replace('\n', ' '), len(r.content)
        open(fn, 'wb').write(r.content); return name, tag, 'ok', len(r.content)
    except Exception as e:
        return name, tag, 'FAIL ' + str(e), 0


def nvss_sheet(names, out, ncol=4):
    """NVSS pictures with the 144 MHz outline and the unrelated points that were fitted"""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    nrow = int(np.ceil(len(names) / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(3.9 * ncol, 4.05 * nrow), dpi=100)
    PL = {p[0]: p for p in places()}
    for a in np.atleast_2d(ax).ravel(): a.axis('off')
    for a, nm in zip(np.atleast_2d(ax).ravel(), names):
        a.axis('on')
        r, (N, clean, XN, YN, TN, MN, Ap, sn) = nvss(nm)
        h = PL[nm][3] * .62
        a.pcolormesh(XN[::2, ::2], YN[::2, ::2], N[::2, ::2] * 1e3, cmap='gray_r', vmin=-1.2, vmax=8, shading='auto')
        a.contour(XN, YN, N, levels=sn * np.array([2.5, 5, 10, 20, 40, 80, 160]), colors='tab:blue', linewidths=.6)
        a.contour(XN, YN, N, levels=[-2.5 * sn], colors='tab:green', linewidths=.6, linestyles='--')
        a.contour(XN, YN, MN.astype(float), levels=[.5], colors='red', linewidths=.9)
        for q in r['pts']: a.plot([q[0]], [q[1]], 'x', color='orange', ms=6)
        a.set_title('%s NVSS  S=%.1f+-%.1f mJy (templ %.0f) a=%.2f' % (nm, r['S1400'], r['err'], r['S1400_template'], r['alpha']), fontsize=8.5)
        a.set_xlim(h, -h); a.set_ylim(-h, h); a.tick_params(labelsize=7); a.set_aspect('equal')
    fig.tight_layout(); fig.savefig(out, pil_kwargs={'quality': 88}); plt.close(fig)


def tgss_check(nm, smin=60.):
    """LoTSS against TGSS (150 MHz) for the compact sources of the field: ratio of the light within 40 arcsec"""
    lab, isl, (d, X, Y, pix, bp, s, fld) = islands(nm)
    PL = {p[0]: p for p in places()}
    _, ra0, dec0, _ = PL[nm]
    N, wn, pn, _b, _x = load(nm, 'tgss')
    bmaj = 25. / np.cos(np.radians(min(0, dec0 - 19.))) if dec0 < 19 else 25.
    bn = np.pi * 25. * bmaj / (4 * np.log(2)) / pn ** 2
    yy, xx = np.indices(N.shape); r, dc = wn.all_pix2world(xx, yy, 0); XN, YN = sky2off(r, dc, ra0, dec0)
    sn, md = rms(N); out = []
    for q in isl:
        if q['flux'] < smin or max(abs(q['px']), abs(q['py'])) > 22 or q['flux'] / q['peak'] > 2.2: continue
        if [o for o in isl if o is not q and o['flux'] > .08 * q['flux'] and np.hypot(o['px'] - q['px'], o['py'] - q['py']) < 1.5]: continue
        a = np.hypot(XN - q['px'], YN - q['py']) < .67; b = np.hypot(X - q['px'], Y - q['py']) < .67
        S = N[a].sum() / bn * 1e3; L = np.nan_to_num(d)[b].sum() / bp * 1e3
        if not np.isfinite(S): continue
        e = sn * np.sqrt(a.sum() / bn) * 1e3
        out.append((L * (150 / 144.) ** -.75 / S, L, S, e, q['px'], q['py']))
    return out, sn


# ---------- extra care for faint steep light: limits from blank sky ----------
def careful(nm, nmc=4000, seed=5, cores=()):
    """aperture sum and brightness-weighted fit at 1400 MHz, with errors from the same shapes laid on blank NVSS sky (2 degree map)"""
    d, dd, X, Y, pix, bp, s, P, m, taken = prepare(nm)
    c144 = []
    for (x, y, r) in cores:
        dd, tk = fill_disc(dd, X, Y, x, y, r); c144.append(tk / bp * 1e3)
    src = np.where(ndi.binary_dilation(m, iterations=2) & (dd > 0), dd, 0)
    T = smooth_jy(src, pix, 20., 45.)
    PL = {p[0]: p for p in places()}
    _, ra0, dec0, fld = PL[nm]
    N, wn, pn, _b, _x = load(nm, 'nvssbig')
    N = np.nan_to_num(N); bn = np.pi * 45. ** 2 / (4 * np.log(2)) / pn ** 2
    yy, xx = np.indices(N.shape); r, dc = wn.all_pix2world(xx, yy, 0); XN, YN = sky2off(r, dc, ra0, dec0)
    wl = load(nm, 'low')[1]; px, py = wl.all_world2pix(r, dc, 0)
    ok = np.isfinite(px)
    TN = np.zeros_like(N); TN[ok] = ndi.map_coordinates(T, [py[ok], px[ok]], order=1, cval=0.)
    MN = np.zeros(N.shape, bool); MN[ok] = ndi.map_coordinates(m.astype(float), [py[ok], px[ok]], order=1, cval=0.) > .5
    sn, _m = rms(N); sg = 45. / 60 / 2.3548
    _r, q = nvss(nm); pts = [(a, b) for a, b, v, z in _r['pts']]
    # neighbours, cores and source fitted together
    dN = ndi.distance_transform_edt(~MN) * pn / 60.
    fit = dN < 2.2
    pc = [(x, y) for x, y, r in cores]
    cols = [TN[fit]] + [np.exp(-((XN[fit] - a) ** 2 + (YN[fit] - b) ** 2) / 2 / sg ** 2) for a, b in pts + pc] + [np.ones(fit.sum())]
    A = np.array(cols).T; c, *_z = np.linalg.lstsq(A, N[fit], rcond=None)
    clean = N.copy()
    for (a, b), v in zip(pts + pc, c[1:-1]): clean = clean - v * np.exp(-((XN - a) ** 2 + (YN - b) ** 2) / 2 / sg ** 2)
    Ap = dN < .42
    # stamps for the blank sky test
    iy, ix = np.where(dN < 2.2); y0, y1, x0, x1 = iy.min(), iy.max() + 1, ix.min(), ix.max() + 1
    st_A = Ap[y0:y1, x0:x1]; st_T = np.where(Ap, TN, 0)[y0:y1, x0:x1]; st_R = ((dN > .9) & (dN < 2.2))[y0:y1, x0:x1]
    def both(M):
        z = np.median(M[st_R]); B = M - z
        return B[st_A].sum() / bn * 1e3, (B * st_T).sum() / (st_T ** 2).sum()
    S0, a0 = both(clean[y0:y1, x0:x1])
    rng = np.random.default_rng(seed); H, W = N.shape; h, w = st_A.shape; v = []
    big = ndi.maximum_filter(N, 5) > 4.5 * sn; srcbox = np.zeros_like(big); srcbox[y0:y1, x0:x1] = True
    for _ in range(nmc):
        a, b = rng.integers(0, H - h), rng.integers(0, W - w)
        if srcbox[a:a + h, b:b + w].mean() > .02: continue
        cut = N[a:a + h, b:b + w]
        if (big[a:a + h, b:b + w] & st_A).mean() > 0: continue
        v.append(both(cut))
    v = np.array(v); L = src.sum() / bp * 1e3; corr = TN.sum() / TN[Ap].sum()
    # spread by the middle 68 percent
    e = [(np.percentile(v[:, i], 84) - np.percentile(v[:, i], 16)) / 2 for i in (0, 1)]; md = np.median(v, axis=0)
    k = np.log(1400 / 144.)
    out = dict(S144=L, core144=c144, core1400=[round(float(z) * 1e3, 2) for z in c[1 + len(pts):-1]], ap=(S0 - md[0]) * corr, ap_err=e[0] * corr, blank_n=len(v), blank_mean=md[0], tmpl=(a0 - md[1]) * L, tmpl_err=e[1] * L, rms=sn * 1e3,
               pts=[(round(a, 2), round(b, 2), round(float(z) * 1e3, 1)) for (a, b), z in zip(pts, c[1:1 + len(pts)])])
    out['alpha_ap'] = np.log(max(out['ap'], .1) / L) / k; out['alpha_ap_2sig'] = np.log(max(out['ap'] + 2 * out['ap_err'], .1) / L) / k
    out['alpha_t'] = np.log(max(out['tmpl'], .1) / L) / k; out['alpha_t_2sig'] = np.log(max(out['tmpl'] + 2 * out['tmpl_err'], .1) / L) / k
    return out


PARTS = {
 'S2': dict(north=box(-3.6, 2.2, -.35, 4.6), south=None),
 'S3': dict(patch=[(.55, -1.9), (.55, .55), (-.4, .9), (-1.7, .8), (-1.7, -1.9)], arc=None),
 'S10': dict(west_ridge=[(-.9, -.1), (-1.0, 1.2), (-1.9, 3.0), (-3.4, 4.0), (-3.4, 2.0), (-1.9, 0.)], east_ridge=[(.8, 1.6), (2.2, 1.6), (3.0, -1.8), (1.8, -2.2), (1.2, -.4)], rest=None),
 'S13': dict(head=[(1.25, -1.95), (1.3, -1.0), (.6, -.65), (-.05, -.6), (-.05, -1.3), (.5, -1.95)], wide=None),
 'S14': dict(core=box(-.75, .05, -1.25, -.35), north=box(-3.7, 3.1, -.6, 5.2), south=None),
 'S18': dict(east_blob=[(3.3, -2.3), (.35, -2.3), (-.25, -2.9), (-.45, -3.4), (-.1, -4.1), (.6, -4.2), (3.3, -4.2)], main=None),
 'S20': dict(head_n=box(-2.4, -.45, 1.5, 3.1), head_s=[(-1.75, -2.2), (-1.85, -.65), (-3.6, -.4), (-3.8, -2.2)], band=None),
 'S21': dict(core_jets=box(-3.3, .2, 1.7, 2.85), tails=None),
 'S30': dict(double=[(-.35, -1.35), (-.35, .2), (-1.2, 1.35), (-2.6, 1.35), (-2.7, -1.45)], arc=None),
 'S26': dict(head=box(1.9, 3.7, -1.0, .8), rest=None),
 'S28': dict(core=box(.1, 1.2, -.5, .8), rest=None),
 'S29': dict(core=box(-3.6, -1.4, -.1, 1.3), tail=None),
 'S24': dict(core=box(-.25, .9, 2.0, 3.3), rest=None),
 'S17': dict(bright=box(-3.9, -1.0, -.45, 3.4), rest=None),
 'S7': dict(jet=[(-1.3, 4.9), (-3.2, 4.9), (-3.2, -1.2), (-1.2, -1.2), (-1.9, .5), (-2.0, 3.0)], rest=None),
}


# ---------- home galaxies: NED name to look up, and offsets as read off the pictures ----------
HOME = {
 'S1': 'WISEA J135302.05+330528.6', 'S2': '2MASX J15033451+0807484', 'S3': 'UGC 10853', 'S4': 'WISEA J025931.65+355630.5',
 'S5': '2MASX J07205047+2117252', 'S6': 'WISEA J064111.36+661357.2', 'S7': 'WISEA J191407.54+471843.3', 'S8': 'WISEA J070037.59+222941.6',
 'S9': 'B2 0732+25', 'S10': 'WISEA J135254.06+050713.9', 'S11': 'WISEA J042827.38+114630.9', 'S12': 'CGCG 233-008',
 'S13': 'WISEA J153209.70+585418.4', 'S14': 'WISEA J211922.85+335026.4', 'S15': 'IC 5180', 'S16': 'WISEA J041104.81+244629.1',
 'S17': 'UGC 10493', 'S18': 'MCG +08-22-064a', 'S19': 'WISEA J223648.57+385317.2', 'S20': 'WISEA J033012.75+083504.9',
 'S21': 'IC 0257', 'S22': 'CGCG 033-040', 'S23': 'WISEA J210319.48+141844.2', 'S24': '2MASX J14401795+0556341',
 'S25': 'WISEA J192659.09+482640.8', 'S26': 'WISEA J084433.41+260615.2', 'S27': 'I Zw 187', 'S28': 'VII Zw 488', 'S29': 'V Zw 012', 'S30': 'CGCG 279-018'}
SECOND = {'S3': 'UGC 10853 NED01', 'S10': 'WISEA J135306.40+050859.1', 'S13': 'VII Zw 608', 'S18': 'WISEA J120451.79+483326.8', 'S20': 'WISEA J033017.63+083853.9', 'S30': 'UGC 11298', 'S22': 'CGCG 033-038'}

def ned_row(nm, name):
    import pandas as pd
    c = pd.read_csv(DATA + nm + '_ned.csv'); c['prefname'] = c.prefname.astype(str).str.strip()
    q = c[c.prefname == name].iloc[0]
    PL = {p[0]: p for p in places()}
    x, y = sky2off(q.ra, q.dec, PL[nm][1], PL[nm][2])
    return dict(name=name, ra=float(q.ra), dec=float(q.dec), z=q.z, zflag=str(q.zflag), x=float(x), y=float(y))

def core_at(nm, ra, dec):
    """is there a compact radio peak on the galaxy? sharp map: value there, nearest local peak and its distance, light just outside"""
    d, w, pix, bm, bp = load(nm, 'high'); d = np.nan_to_num(d); s, _ = rms(d)
    x, y = w.all_world2pix(ra, dec, 0); yy, xx = np.indices(d.shape); R = np.hypot(xx - x, yy - y) * pix
    mx = ndi.maximum_filter(d, 5); pk = np.argwhere((d == mx) & (R < 14) & (d > 4 * s))
    best = None
    for a, b in pk:
        # sub-pixel centre by a parabola
        r = R[a, b]
        if best is None or d[a, b] - 0.02 * d[a, b] * r > best[0] - 0.02 * best[0] * best[1]: best = (d[a, b], r, a, b)
    ring = (R > 1.6 * bm[0]) & (R < 2.4 * bm[0])
    v = d[int(round(float(y))), int(round(float(x)))]
    return dict(at=v * 1e3, peak=best[0] * 1e3 if best else np.nan, off=best[1] if best else np.nan, ring_med=np.median(d[ring]) * 1e3, ring_max=d[ring].max() * 1e3, s=s * 1e3)


def mask_sheet(names, out, ncol=4):
    """the area that was summed (red), the discs taken off (green) and the two ends of the source"""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import AsinhNorm
    nrow = int(np.ceil(len(names) / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(3.9 * ncol, 4.05 * nrow), dpi=100)
    for a in np.atleast_2d(ax).ravel(): a.axis('off')
    for a, nm in zip(np.atleast_2d(ax).ravel(), names):
        a.axis('on')
        d, dd, X, Y, pix, bp, s, P, m, taken = prepare(nm)
        r = flux144(nm); h = max(5.2, r['size'] / 2 + 1.6)
        cx, cy = X[m].mean(), Y[m].mean(); cx = (X[m].min() + X[m].max()) / 2; cy = (Y[m].min() + Y[m].max()) / 2
        a.pcolormesh(X, Y, dd, cmap='inferno', norm=AsinhNorm(linear_width=4 * s, vmin=-1.5 * s, vmax=np.clip(np.percentile(dd[m], 97), 15 * s, 300 * s)), shading='auto', rasterized=True)
        a.contour(X, Y, dd, levels=[3 * s], colors='cyan', linewidths=.4)
        a.contour(X, Y, m.astype(float), levels=[.5], colors='red', linewidths=.9)
        for c in CFG[nm].get('cut', []): a.add_patch(plt.Circle((c[0], c[1]), c[2], fill=False, ec='lime', lw=.7))
        for c in CFG[nm].get('drop', []): a.plot(*np.array(list(c) + [c[0]]).T, color='w', lw=.5)
        a.plot([r['e0'][0], r['e1'][0]], [r['e0'][1], r['e1'][1]], color='w', lw=.6, ls=':')
        a.set_title("%s  %.0f mJy (wide %.0f), %.1f' (%.1f)" % (nm, r['S3'], r['Swide'], r['size'], r['size_wide']), fontsize=9)
        a.set_xlim(cx + h, cx - h); a.set_ylim(cy - h, cy + h); a.tick_params(labelsize=7); a.set_aspect('equal')
    fig.tight_layout(); fig.savefig(out, pil_kwargs={'quality': 88}); plt.close(fig)


def linear_zoom(items, out, pct=99.9):
    """close view of the sharp map on a straight brightness scale, with visible light galaxies marked from NED"""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import pandas as pd
    PL = {p[0]: p for p in places()}
    n = len(items); nc = min(3, n); nr = int(np.ceil(n / nc))
    fig, ax = plt.subplots(nr, nc, figsize=(5.2 * nc, 5.4 * nr), dpi=100); ax = np.atleast_1d(ax).ravel()
    for a, (nm, x0, y0, size, vmax) in zip(ax, items):
        _, ra, dec, fld = PL[nm]
        r, d = off2sky(x0, y0, ra, dec)
        hi, bh = regrid(nm, 'high', float(r), float(d), size, 400)
        s, _ = rms(load(nm, 'high')[0])
        ext = [x0 + size / 2, x0 - size / 2, y0 - size / 2, y0 + size / 2]
        vm = vmax or np.nanpercentile(hi, pct)
        a.imshow(hi * 1e3, origin='lower', extent=ext, cmap='inferno', vmin=-2e3 * s, vmax=vm * (1 if vmax else 1e3))
        g = (np.arange(400) + .5) / 400 * size - size / 2
        a.contour(x0 - g, y0 + g, hi * 1e3, levels=np.linspace(.12, .95, 8) * np.nanmax(hi) * 1e3, colors='w', linewidths=.4)
        c = pd.read_csv(DATA + nm + '_ned.csv'); X, Y = sky2off(c.ra, c.dec, ra, dec); k = (abs(X - x0) < size / 2) & (abs(Y - y0) < size / 2) & c.prefname.astype(str).str.contains('WISEA|UGC|CGCG|MCG|SDSS|2MASX|IC |Zw')
        a.plot(X[k], Y[k], 'c+', ms=5, mew=.7)
        a.set_xlim(ext[0], ext[1]); a.set_ylim(ext[2], ext[3]); a.set_title('%s peak %.1f mJy/b' % (nm, np.nanmax(hi) * 1e3), fontsize=9); a.tick_params(labelsize=7)
    fig.tight_layout(); fig.savefig(out, pil_kwargs={'quality': 88}); plt.close(fig)


def faint_sheet(items, out, b1=45.):
    """smoothed 20 arcsec map after taking off the compact sources, to look for faint ends beyond the outline"""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import AsinhNorm
    fig, ax = plt.subplots(2, 3, figsize=(15.6, 10.6), dpi=100)
    for a, (nm, x0, y0, h) in zip(ax.ravel(), items):
        d, X, Y, pix, bp, s, fld = grid20(nm); d = np.nan_to_num(d)
        lab, isl, _q = islands(nm)
        dd = d.copy(); PLm = prepare(nm)[8]
        for q in isl:   # compact islands away from the source are blanked to the local level
            if q['flux'] / q['peak'] < 1.6 and not PLm[lab == q['id']].any(): dd[ndi.binary_dilation(lab == q['id'], iterations=3)] = 0
        m = smooth_jy(dd, pix, 20., b1); s1, _ = rms(m[20:-20, 20:-20])
        a.pcolormesh(X, Y, m, cmap='inferno', norm=AsinhNorm(linear_width=5 * s1, vmin=-2 * s1, vmax=100 * s1), shading='auto', rasterized=True)
        a.contour(X, Y, m, levels=s1 * np.array([3, 5, 9, 18, 40]), colors=['cyan'] + ['w'] * 4, linewidths=[.8] + [.4] * 4)
        a.contour(X, Y, m, levels=[-3 * s1], colors='lime', linewidths=.5)
        a.contour(X, Y, PLm.astype(float), levels=[.5], colors='red', linewidths=.8)
        a.set_xlim(x0 + h, x0 - h); a.set_ylim(y0 - h, y0 + h); a.set_aspect('equal'); a.set_title('%s  %.0f" beam 3 sigma %.2f mJy/b, red: 20" outline' % (nm, b1, 3e3 * s1), fontsize=9)
        a.set_xticks(np.arange(np.ceil((x0 - h) / 2) * 2, x0 + h, 2)); a.set_yticks(np.arange(np.ceil((y0 - h) / 2) * 2, y0 + h, 2)); a.tick_params(labelsize=7); a.grid(color='w', alpha=.12, lw=.4)
    fig.tight_layout(); fig.savefig(out, pil_kwargs={'quality': 88}); plt.close(fig)


def local_noise(nm):
    """noise of the 20 arcsec map 1 to 8 arcmin outside the source"""
    d, dd, X, Y, pix, bp, s, P, m, taken = prepare(nm)
    dist = ndi.distance_transform_edt(~m) * pix / 60.
    k = (dist > 1.0) & (dist < 8.0)
    return rms(np.where(k, d, np.nan))[0] * 1e3

def all_numbers(save=True):
    import json as js
    out = {}
    for nm in CFG:
        a = flux144(nm); b, _ = nvss(nm); a['local'] = local_noise(nm)
        k = np.log(1400 / 144.); S = (a['S3'] + a['Swide']) / 2
        e = np.hypot(b['err'], .03 * b['S1400'])
        out[nm] = dict(S=float(S), S3=float(a['S3']), Sw=float(a['Swide']), low=float(.9 * a['S3']), high=float(1.1 * a['Swide']), noise=float(a['noise']), local=float(a['local']),
                       size=float(a['size']), size_wide=float(a['size_wide']), nv=float(b['S1400']), nve=float(e), templ=float(b['S1400_template']),
                       al=float(np.log(max(b['S1400'], .1) / b['S144']) / k), ale=float(np.hypot(e / max(b['S1400'], e), .1) / k), al2=float(np.log((max(b['S1400'], 0) + 2 * e) / b['S144']) / k))
    if save: js.dump(out, open(D + 'numbers.json', 'w'), indent=1)
    return out


# ---------- the written judgement of each place (by eye), joined with the numbers ----------
# key: title, shape sentence, confidence, redshift source, second home, flags, remark
WORDS = {
'S1': ('Radio galaxy bent like a hook', 'Two jets leave a galaxy and both bend over: the western one makes a tight U-turn into a bright knot and fades south, the other runs 5 arcmin south-east into a wide faint lobe.', 'sure', 'SDSS spectrum', '', 'catalogued radio source B2 1350+33; galaxy group at z 0.06', 'Bent-tail radio galaxy; core on the galaxy.'),
'S2': ('Two arcs from one galaxy', 'Two broad curved lobes start at one galaxy and open to the east like a pair of jaws (wide-angle tail).', 'sure', 'SDSS spectrum', '', 'bright point between the arcs is an unrelated background source (galaxy at z 0.624, 281 mJy, left out)', 'Weak core (3 mJy/beam) on the galaxy exactly where the two arcs meet.'),
'S3': ('Curled arm in a small cluster', 'A ragged bright patch beside the main galaxy of a small cluster, with one broad arm that sweeps round it from the south over the east to the north.', 'likely', 'NED spectroscopic', 'UGC 10853 NED01 (260.59485, +74.36685, z 0.0446)', 'cluster RX J1722.5+7422; a small background source (WISEA J172229.39+742117.6, 12 mJy) lies on the patch and is taken off', 'No compact core on the galaxy, so the home rests on position only. The arm alone (about 315 mJy) is not seen at 1400 MHz: index steeper than about -1.45 (2 sigma), the patch -0.9.'),
'S4': ('Radio galaxy with joined ends', 'Bright jets run both ways from a galaxy, the two lobes bend up and touch at the top, so the light closes into a ring with a small hole.', 'sure', 'NED spectroscopic', '', 'catalogued as B2 0256+35; one compact unrelated source (13 mJy) taken off', 'A bent double whose lobes overlap; whether they really touch or only overlap on the sky is open.'),
'S5': ('Faded pinwheel with four arms', 'Two lobes on either side of a weak core, each with a side wing, turned round the centre like a pinwheel (X- or S-shaped radio galaxy).', 'likely', 'photometric (Legacy DR9), +-0.035', '', 'spokes from an unrelated bright point (292 mJy at 144 MHz, 79 at 1400) lie on the northern arm; it is taken off', 'Weak core (1.1 mJy/beam, 12 sigma) 1.6 arcsec from the galaxy. Wide light without core: 834 mJy at 144, 17+-9 at 1400 MHz.'),
'S6': ('Long straight dumb-bell radio galaxy', 'A thin straight bright jet pair with a wide faint lobe at each end, like a dumb-bell.', 'sure', 'DESI DR1 spectrum', '', '', 'Ordinary straight double by shape, but large: about 1.3 Mpc. On the smoothed map the southern lobe is a faint ring.'),
'S7': ('Radio jets shaped like an ear', 'Long thin jets leave the galaxy north and south; the northern one folds back over the top and down, the southern one turns east, so the whole looks like an ear.', 'sure', 'NED spectroscopic', '', '87GB source; one compact unrelated source (9 mJy) taken off', 'One radio galaxy, core on the galaxy; no doubt about the shape.'),
'S8': ('Swept-back twin tails', 'Two thin jets leave a galaxy at the eastern tip and are swept back into two broad tails that merge in the west (narrow-angle tail).', 'sure', 'photometric (NED)', '', 'a bright round spot on the northern tail (360 mJy at 144, 69 at 1400) is probably an unrelated small double and is left out; other unrelated sources at both sides left out', 'With the spot the total is 1790 mJy (410 at 1400). Faint wisp 5 arcmin north included.'),
'S9': ('Squid-like tail of streaks', 'Short twin jets bend at once into one broad tail made of several streaks, with an extra thin arm to the east, like a squid.', 'sure', 'NED spectroscopic', '', 'known radio galaxy B2 0732+25 in a cluster (WHL J073539.8+251020, given there as z 0.0856)', 'Head -0.5, tail -1.1 in index.'),
'S10': ('Old light in Abell 1809', 'A ragged patch in a galaxy cluster with two bright ridges left and right and a weak bridge between them, a little like a butterfly; no clear jets.', 'unclear', 'SDSS spectrum', 'WISEA J135306.40+050859.1 (208.27669, +5.14976, z 0.0788, brightest cluster galaxy, own weak core)', 'well-known cluster Abell 1809 (z 0.079); the short bright source to the south-west (77 mJy) is another cluster galaxy, WISEA J135249.64+050415.1, and is left out', 'The galaxy named lies on the bridge with a weak peak 5 arcsec off (3 mJy/beam); it may or may not have made the light. Not seen at 1400 MHz. GLEAM: 1.71+-0.11 Jy at 88 MHz in 7 arcmin radius against 0.67 Jy at 144 MHz, index about -1.9+-0.25.'),
'S11': ('C-shaped bent radio galaxy', 'Two bright knots either side of a galaxy with both tails swept back to the east, a letter C open to the east.', 'likely', 'photometric (NED)', '', 'catalogued as MRC 0425+116; spokes from a bright unrelated double 5 arcmin north-east lie on the northern tail', 'Ordinary bent tail. The galaxy lies in the gap between the knots; no separate core at 9 arcsec resolution.'),
'S12': ('Thin straight needle of light', 'One thin, almost straight streak through a galaxy, 4 arcmin long to the south-east and 8 to the north-west.', 'sure', 'NED spectroscopic', '', 'a small background double (11 mJy) and another point lie on the streak and are taken off; companion CGCG 233-007 is a separate source', 'Bright inner double 2 arcmin long inside the long faint streak.'),
'S13': ('Faint wings above a jet', 'Two faint wings meet at an angle north of a bright galaxy whose short jet points to the place where they meet.', 'likely', 'SDSS spectrum', 'VII Zw 608 (233.06741, +58.90094, z 0.0694, own core, left out)', 'galaxy group at z 0.068 (ZwCl 1531.4+5901)', 'Head and jet 92 mJy, index -0.7; wings 118 mJy, index -1.4 (+-0.3).'),
'S14': ('Hourglass radio galaxy', 'Two round clouds that touch at a bright core, like an hourglass.', 'sure', 'DESI DR1 spectrum (0.049), NED 0.0493', '', 'catalogued as B2 2117+33', 'Ordinary double with fat lobes; the southern one is more than twice as bright.'),
'S15': ('Large S-shaped radio galaxy', 'Two jets leave the galaxy IC 5180 west and east, bend south and north and end in two wide lobes: a large S.', 'sure', 'NED spectroscopic', '', 'B2 2209+38, a bright compact source without a visible galaxy (0.61 Jy at 144, 0.12 Jy at 1400 MHz) 0.7 arcmin from the core, is taken off; its spokes cover the inner eastern jet', 'The southern lobe carries the catalogue name B3 2208+386.'),
'S16': ('Two offset round lobes', 'Two round lobes set off to either side of a short bright jet, like a compact S.', 'sure', 'photometric (NED), doubtful behind dust', '', 'behind the dark clouds of Taurus, so the photometric redshift is not to be trusted', 'Core (21 mJy/beam) exactly on the reddened galaxy.'),
'S17': ('Galaxy with a winding tail', 'A bright double bend at a large galaxy, with one long faint tail that winds 8 arcmin to the south-east, like a snake.', 'sure', 'NED spectroscopic', '', 'seven small unrelated sources on the tail taken off (21 mJy)', 'Bright part -0.6, faint tail -1.1 in index.'),
'S18': ('Two radio galaxies, one outline', 'A tall column with a wavy jet (galaxy MCG +08-22-064a) beside a bright flat body: two radio galaxies of one group whose light overlaps, together like a sailing boat.', 'sure', 'SDSS spectrum', 'WISEA J120451.79+483326.8 (181.21583, +48.55746, z 0.0656, SDSS) or WISEA J120455.03+483257.3 (181.22930, +48.54925, z 0.0656)', 'two radio galaxies in one outline; group at z 0.065', 'Of the total about 1030 mJy (221 at 1400) belong to MCG +08-22-064a and about 1730 mJy (257) to the eastern one.'),
'S19': ('Bright double with upturned arms', 'A bright double with the galaxy at its neck; from both ends a wide faint arm turns north (wide-angle tail, like goal posts).', 'sure', 'photometric (NED)', '', 'known radio source 4C +38.52; dark bowls round the bright part make the faint western arm less certain', 'Ordinary wide-angle tail; nearly all light is in the bright double.'),
'S20': ('Old light between two galaxies', 'A broad band of faint light runs from one galaxy past a second one, widens and folds back over it.', 'unclear', 'NED spectroscopic', 'WISEA J033017.63+083853.9 (52.57347, +8.64833, z 0.0344)', 'two radio galaxies of one group with overlapping light; separate small sources to the south left out', 'Heads 74 (southern) and 112 mJy (northern); band 217 mJy, not seen at 1400 MHz, index steeper than -1.3 (2 sigma).'),
'S21': ('Crook-shaped radio tails', 'Short bright jets either side of IC 257 go over into long faint tails; the western one sweeps round to the south like a shepherd\'s crook.', 'sure', 'NED spectroscopic', '', 'the field borders on a far larger and brighter radio galaxy (IC 260, z 0.028, 13 arcmin east) of the same group, not part of this source', 'NVSS value is that of core and jets; the tails are not seen there (-8+-5 mJy, map uneven near IC 260), so they are steep.'),
'S22': ('Long crooked radio jets', 'A long crooked double: the north-eastern jet ends in a bright lobe with a spur, the south-western one breaks into knots and ends in a faint cloud.', 'sure', 'SDSS spectrum', '', 'the spiral CGCG 033-038 (z 0.029) stands in front of the south-western jet and adds a few mJy', 'Ordinary bent radio galaxy, but nearly 1 Mpc long; faint light may go on beyond both ends.'),
'S23': ('Faint giant stretched S', 'A weak long double with a small core and two arms bent in opposite senses, a stretched S.', 'sure', 'photometric (Legacy DR9 0.188+-0.006, NED 0.191)', '', 'stripes from a 4.8 Jy source 11 arcmin south; the north-eastern arm is seen only in pieces', 'If the photometric redshift holds, a giant of about 2.3 Mpc.'),
'S24': ('Broad lobe and curled arm', 'A bright core at the top, one thin arm curled to the east and one broad lobe hanging to the south-west: a lopsided bent double.', 'sure', 'SDSS spectrum', '', 'galaxy group at z 0.061; unrelated point 4 arcmin south-west left out', 'Bent-tail radio galaxy with a strong flat core.'),
'S25': ('Thin winding river of light', 'A thin one-sided tail that winds 8 arcmin west from a small galaxy, with a short stub to the east.', 'sure', 'NED spectroscopic', '', 'the bright L-shaped source to the north-west belongs to the background cluster CIZA J1926.1+4833 (z 0.098) and is left out', 'The western end fades into unrelated sources at 9 arcmin, so its length is a lower value.'),
'S26': ('Wide cloud behind bright head', 'A bright head on a galaxy at the eastern tip and a broad two-part cloud behind it with a bright lower edge.', 'sure', 'SDSS spectrum', '', 'cluster WHL J084433.4+260615 at z 0.109', 'Head-tail or strongly bent double seen at a slant.'),
'S27': ('Round halo of a blazar', 'A bright point with a round, slightly lopsided glow about it.', 'sure', 'NED spectroscopic', '', 'well-known blazar I Zw 187 = 1ES 1727+502', 'Point 213 mJy at 144 and 209 at 1400 MHz; halo 320 and 31+-7 mJy, index -1.0. The halo shows in NVSS, too, so it is no artefact; probably a radio galaxy seen end-on. Not an odd shape.'),
'S28': ('Arch of two unequal jets', 'Two jets bend away from a bright core like an arch: a thin straight one to the south, a wide one to the west that ends in two clouds.', 'sure', 'NED spectroscopic', '', 'the southern jet may go on to a faint patch 10 arcmin south, outside the field; then the whole would be about 15 arcmin long; the double to the north-east is unrelated', 'Bent-tail radio galaxy.'),
'S29': ('Wavy one-sided radio tail', 'A bright core at the western end and one wavy tail 5.5 arcmin to the east.', 'sure', 'photometric (NED)', '', 'one unrelated point (5 mJy) taken off', 'Ordinary one-sided tail.'),
'S30': ('Horseshoe beside a fading double', 'A thick faint horseshoe arc beside a small bright double without a core.', 'sure for the double, unclear for the arc', 'NED spectroscopic', 'UGC 11298 (279.08582, +51.46648, z 0.0349, own weak core)', 'cluster RXC J1836.1+5127 (z 0.0325)', 'The double (775 mJy, index -1.3) belongs surely to CGCG 279-018; whose the arc is (180 mJy, not seen at 1400 MHz, steeper than -1.5 at 2 sigma) is open. Both lights are old.'),
}
# numbers that need a hand: NVSS value, error and the text for the index (reasons in the remarks)
HAND = {'S5': (17.5, 9.0, -1.70, '+-0.25; 2 sigma limit: steeper than -1.4'), 'S10': (1.4, 6.4, None, '2 sigma limit: steeper than -1.6'), 'S21': (47., 9., None, None)}

def final_table(fresh=True):
    fn = D + 'numbers.json'
    num = all_numbers() if fresh or not os.path.exists(fn) else json.loads(open(fn).read()); k = np.log(1400 / 144.); rows = []
    from astropy.cosmology import Planck18 as cos
    ddir = {'S2': .0886, 'S5': .101, 'S6': .142, 'S14': .0493, 'S23': .188, 'S29': .0666}
    for nm in CFG:
        v = num[nm]; h = ned_row(nm, HOME[nm]); w = WORDS[nm]
        S, lo, hi = v['S'], v['low'], v['high']
        if nm == 'S8': hi = 1.1 * (v['Sw'] + 360)
        nv, ne = v['nv'], v['nve']; al = np.log(max(nv, .1) / S) / k; ae = '+-%.2f' % max(v['ale'], .05)
        if nm in HAND:
            nv, ne = HAND[nm][:2]; al = HAND[nm][2] if HAND[nm][2] else np.log(nv / S) / k; ae = HAND[nm][3] or '+-%.2f' % (np.hypot(ne / nv, .1) / k)
        z = ddir.get(nm, h['z']); L = v['size'] * cos.kpc_proper_per_arcmin(z).value
        r3 = lambda q: int(round(q, -1)) if q >= 1000 else int(round(q))
        rows.append(dict(place=nm, shape=w[1], title=w[0], flux144_mJy=r3(S), flux144_low=r3(lo), flux144_high=r3(hi), noise_mJy_beam_20arcsec=round(v['local'], 3), size_arcmin=round(v['size'], 1),
            home_name=HOME[nm], home_ra=round(h['ra'], 5), home_dec=round(h['dec'], 5), home_z=round(float(z), 4), home_z_source=w[3], home_confidence=w[2], second_home=w[4],
            nvss_mJy=round(nv, 1), nvss_err=round(ne, 1), alpha_144_1400='<-1.60' if nm == 'S10' else round(float(al), 2), alpha_err_or_limit=ae, flags=w[5], remark=w[6] + (' Length about %d kpc.' % (round(L, -1)) if nm not in ('S16',) else '')))
    import pandas as pd
    T = pd.DataFrame(rows); T.to_csv(D + 'result.csv', index=False); return T
