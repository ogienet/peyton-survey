"""Fetches the 408 MHz maps of the Canadian Galactic Plane Survey around Peyton-R3, R4 and R7 from the Canadian Astronomy Data Centre: the wide mosaics and the single ones within 8.5 degrees, each with its weights (76 files, 320 MB, on December 26, 2026)."""
import os, io, time, urllib.parse, urllib.request, pandas as pd, numpy as np; from astropy.coordinates import SkyCoord; from concurrent.futures import ThreadPoolExecutor
D='.cache/cgps408/'; TAP='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync'; GET='https://cadc-west-01.canfar.net/raven/files/cadc:CGPS/'   # the second address passes each request on to a storage server of the archive
Q="""SELECT o.observationID, COORD1(CENTROID(p.position_bounds)) AS ra, COORD2(CENTROID(p.position_bounds)) AS de, a.uri, a.contentLength FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID=p.obsID JOIN caom2.Artifact AS a ON a.planeID=p.planeID WHERE o.collection='CGPS' AND a.uri LIKE '%408%'"""
def index(): return pd.read_csv(io.StringIO(urllib.request.urlopen(TAP,data=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=Q)).encode(),timeout=120).read().decode()))
if __name__=='__main__':
    os.makedirs(D,exist_ok=True); T=index(); T['f']=T.uri.str.split('/').str[-1]; size=T.drop_duplicates('f').set_index('f').contentLength; I=T[T.f.str.contains('image.fits')].drop_duplicates('f').copy(); I['tile']=I.f.str.extract(r'CGPS_([A-Z0-9]+)_408'); c=SkyCoord(I.ra.values,I.de.values,unit='deg')
    take=I.tile.str.match(r'^(MC\d|C\d|MCM\d|MC\dU)$').values
    for p in ((30.074,66.770),(329.951,59.262),(81.666,50.864)): take=take|(SkyCoord(*p,unit='deg').separation(c).deg<8.5)
    def get(f):
        if os.path.exists(D+f) and os.path.getsize(D+f)==size[f]: return f
        b=urllib.request.urlopen(GET+f,timeout=120).read(); assert len(b)==size[f]; open(D+f,'wb').write(b); return f
    with ThreadPoolExecutor(4) as X: print(len(list(X.map(get,[f'CGPS_{t}_408_MHz_{k}.fits' for t in I.tile[take] for k in ('image','wght')]))),'files')
