# Peyton Survey Data Release 2. PEYTON_WORK is a folder for downloads and results (default: working_data).
"""How the pictures were put in order before anyone looked at them. X: the 640 numbers of each picture from e_embed.py, one row per picture.
Round 1: distance from the other pictures. Rounds 2 to 4: likeness to every galaxy marked so far. Rounds 5 to 7: likeness to the rings marked so far.
The marks were made by eye on sheets of 140 pictures; the notebook has the numbers of each round."""
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import NearestNeighbors

def standard(z): return (z - z.mean(0)) / (z.std(0) + 1e-6)

def rank_like(X, marked, seen, seed=0, weight_marked=5., weight_seen=.3, n_background=6000, weight_background=.12, C=3e-4):
    """order of the pictures not seen yet, those most like the marked ones first"""
    g = np.array(sorted(marked)); n = np.array(sorted(set(seen) - set(marked))); un = np.setdiff1d(np.arange(len(X)), np.array(sorted(seen)))
    bg = np.random.default_rng(seed).choice(un, n_background, replace=False); T = np.r_[g, n, bg]
    y = np.r_[np.ones(len(g)), np.zeros(len(n) + len(bg))]; w = np.r_[np.full(len(g), weight_marked), np.full(len(n), weight_seen), np.full(len(bg), weight_background)]
    c = LogisticRegression(C=C, max_iter=5000).fit(X[T], y, sample_weight=w); s = X @ c.coef_[0]
    return un[np.argsort(-s[un])], s

def rank_like_rings(X, rings, seen, seed=1): return rank_like(X, rings, seen, seed, 8., .6, 8000, .25, 6e-4)
