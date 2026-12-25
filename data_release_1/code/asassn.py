"""ASAS-SN precomputed light curves (V band 2012-2018, g band later) for one position"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from pslib import *
B='https://asas-sn.osu.edu'
def find(ra,dec,rad=0.1):
    t=get(f'{B}/photometry?utf8=%E2%9C%93&ra={ra}&dec={dec}&radius={rad}&commit=Search',timeout=60,tries=3).decode(errors='replace'); return list(dict.fromkeys(re.findall(r'/photometry/([0-9a-f-]{36})',t)))
def var(ra,dec,rad=0.1):
    t=get(f'{B}/variables.csv?action=index&controller=variables&dec={dec}&ra={ra}&radius={rad}',timeout=60,tries=3).decode(errors='replace'); return t
def lc(uid):
    for u in (f'{B}/photometry/{uid}.csv',f'{B}/photometry/{uid}/light_curve.csv'):
        try: return get(u,timeout=90,tries=2).decode(errors='replace')
        except FileNotFoundError: continue
