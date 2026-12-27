"""Peyton Survey: the steps after next_places.py, from the answers of the first two looks to the list of galaxies that passed.
usage: python3 later_looks.py third  FOLDER ANSWERS_A ANSWERS_B    says how the first two looks did on the tests, and makes FOLDER/third_look (48 larger pictures a sheet) from all that both called strange, with tests among them
       python3 later_looks.py graded FOLDER ANSWERS_THIRD          the same for the third look, and makes FOLDER/graded_look (40 a sheet, below the same eight reference pictures) from every yes and maybe
       python3 later_looks.py result FOLDER ANSWERS_GRADED         writes FOLDER/passed.csv: strange in both first looks, yes in the third, grade 3 or 4 in the fourth
Several files of answers for one look are joined with commas. In the first two looks the words s and z are turned back where a picture was shown mirrored, so they are meant for the sky; but the judges of round VIII wrote s in four cases out of five, whatever the picture showed, so judge the direction of every S shape again at the end. In the later looks s stands for both directions."""
import sys, os, re, pickle, shutil, numpy as np, pandas as pd
from collections import Counter
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import pictures as E, measure as M
from PIL import Image, ImageDraw, ImageFont
STEP, O = sys.argv[1], os.path.abspath(sys.argv[2]); W = pickle.load(open(O+'/cutouts.pkl', 'rb')); K = pd.read_csv(O+'/key.csv').set_index('place'); PAT = {'first': r'\s*(\d+)\s+()([a-z]+)\s*([+*!]*)', 'third': r'\s*(\d+)\s+(yes|maybe|no)\s*([a-z]*)\s*([+*!]*)', 'graded': r'\s*(\d+)\s+([1-4])\s*([a-z]*)\s*([+*!]*)'}
REF = ((1044, '4'), (2698, '4'), (1809, '3'), (3691, '3'), (816, '2'), (2804, '2'), (2859, '1'), (3460, '1'))   # places of the reference pictures of round VIII in the ranking, with their grades


def answers(files, kind, numbers, mirrored):
    """number on the sheets -> (verdict or grade, word, marks), as a table by place; numbers and mirrored are series by place"""
    A = {}
    for f in files.split(','):
        for l in open(f):
            for p in (l.split(':', 1)[1].split(',') if ':' in l else []):
                m = re.match(PAT[kind], p)
                if m: A[int(m[1])] = (m[2], m[3], m[4])
    gone = [int(n) for n in numbers if int(n) not in A]; assert not gone, f'{len(gone)} pictures have no answer, for example {gone[:10]}'
    R = pd.DataFrame([A[int(n)] for n in numbers], index=numbers.index, columns=['v', 'w', 'mark']); t = mirrored.astype(bool) & R.w.isin(['s', 'z']) & (kind == 'first'); R.loc[t, 'w'] = R.w[t].map({'s': 'z', 'z': 's'}); return R


def sheets(q, name, per, refs=()):
    """q: table by place with n (number) and mirror (turn the picture)"""
    os.makedirs(f'{O}/{name}', exist_ok=True); shutil.copy(f'{H}/looks/{name}.md', f'{O}/{name}/README.md'); S = 191; c = 8; top = S+8 if refs else 0; big = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf', 22)
    def pic(p, m): r = W[p]; x = M.measure(r); L = x['length'] if x else 4.; return E.color(r, S-2, w=float(np.clip(1.5*L+1.6, 5.2, 2*r['h']*M.PXA)), mirror=bool(m))
    head = [pic(p, K.mirrored_in_the_file.get(p, False)) for p, _ in refs]
    for s in range(0, len(q), per):
        b = q.iloc[s:s+per]; A = np.zeros((top+-(-len(b)//c)*S, c*S, 3), 'u1')
        if refs: A[S:S+8] = (120, 110, 0)
        for a, i in enumerate(head): A[0:S-2, a*S:a*S+S-2] = i
        for a, (p, m) in enumerate(zip(b.index, b.mirror)): y, x = top+(a//c)*S, (a % c)*S; A[y:y+S-2, x:x+S-2] = pic(p, m)
        A = Image.fromarray(A); D = ImageDraw.Draw(A)
        for a, (_, g) in enumerate(refs): D.text((a*S+4, 3), g, font=big, fill=(255, 230, 0), stroke_width=2, stroke_fill=(0, 0, 0))
        for a, n in enumerate(b.n): D.text(((a % c)*S+3, top+(a//c)*S+2), str(n), font=M.FN, fill=(255, 255, 255), stroke_width=2, stroke_fill=(0, 0, 0))
        A.save(f'{O}/{name}/sheet_{s//per+1:02d}.jpg', quality=87)
    print(-(-len(q)//per), 'sheets in', f'{O}/{name}')


def mixed(q, seed):
    """new order, numbers and mirroring for the next look"""
    r = np.random.default_rng(seed); q = q.iloc[r.permutation(len(q))].copy(); q['n'] = np.arange(1, len(q)+1); q['shown_mirrored'] = r.random(len(q)) < .5; q['mirror'] = q.shown_mirrored ^ q.mirrored_in_the_file.astype(bool); return q


T = K[K.what != 'reference picture'].copy()
if STEP == 'third':
    a, b = (answers(sys.argv[3+i], 'first', T['number_in_look_'+l].astype(int), T['shown_mirrored_in_look_'+l]) for i, l in enumerate('ab')); T['word_a'], T['word_b'] = a.w, b.w; T['lens_a'], T['lens_b'] = a.mark.str.contains(r'\*'), b.mark.str.contains(r'\*'); T['both'] = (a.w != 'no') & (b.w != 'no')
    print(T.assign(a=a.w != 'no', b=b.w != 'no').groupby('what')[['a', 'b', 'both']].agg(['sum', 'mean']).round(2).to_string()); t = T[T.what.str.startswith('find')].both.mean(); o = T[T.what == 'ordinary'].both.mean(); print('In round VIII 83% of the known finds and 2% of the ordinary galaxies passed both looks.', 'THIS LOOK FAILED ITS TEST: do not use it, change the instructions or the sheets.' if t < .7 or o > .1 else 'The looks passed their test.')
    T.to_csv(O+'/looks_1_2.csv'); q = mixed(pd.concat([T[(T.what == 'new') & T.both], T[T.what != 'new']]), 34); q[['what', 'n', 'shown_mirrored']].to_csv(O+'/key_third.csv'); sheets(q, 'third_look', 48)
elif STEP == 'graded':
    k = pd.read_csv(O+'/key_third.csv').set_index('place'); r = answers(sys.argv[3], 'third', k.n, k.shown_mirrored); k['third'], k['word_third'], k['lens_third'], k['apart'] = r.v, r.w, r.mark.str.contains(r'\*'), r.mark.str.contains(r'\+'); print(pd.crosstab(k.what, k.third).to_string()); x = k.sort_values('n'); x = x[x.what == 'new']; print('share of yes in each fifth of the look, from first to last:', [round(float((x.third.values[i::1][:len(x)//5] == 'yes').mean()), 2) for i in range(0, len(x)-len(x)//5+1, max(len(x)//5, 1))], '(if it climbs, the judge grew more generous)')
    k.to_csv(O+'/look_3.csv'); q = k[(k.third != 'no') | (k.what != 'new')][['what']].join(K.mirrored_in_the_file); q = mixed(q, 808); q[['what', 'n', 'shown_mirrored']].to_csv(O+'/key_graded.csv'); sheets(q, 'graded_look', 40, REF)
else:
    k = pd.read_csv(O+'/key_graded.csv').set_index('place'); r = answers(sys.argv[3], 'graded', k.n, k.shown_mirrored); f = pd.read_csv(O+'/looks_1_2.csv').set_index('place'); t = pd.read_csv(O+'/look_3.csv').set_index('place'); k['grade'], k['word_graded'] = r.v.astype(int), r.w; k = k[['what', 'grade', 'word_graded']].join(f[['word_a', 'word_b', 'both', 'lens_a', 'lens_b']]).join(t[['third', 'word_third', 'lens_third', 'apart']])
    def word(x):
        c = Counter({'z': 's'}.get(w, w) for w in (x.word_a, x.word_b, x.word_third, x.word_graded) if isinstance(w, str) and w not in ('', 'no')).most_common(); third = {'z': 's'}.get(x.word_third, x.word_third); return c[0][0] if len(c) == 1 or (c and c[0][1] > c[1][1]) else third
    k['shape'] = [word(x) for x in k.itertuples()]; k['passed'] = k.both & (k.third == 'yes') & (k.grade >= 3); k['looks_that_see_a_lens'] = k[['lens_a', 'lens_b', 'lens_third']].sum(axis=1); print(k.groupby('what').passed.agg(['sum', 'size', 'mean']).round(2).to_string()); print('In round VIII 24 of 45 finds of round VII passed all four looks.'); p = k[(k.what == 'new')].sort_values(['passed', 'grade'], ascending=False); p.to_csv(O+'/passed.csv'); print(int(p.passed.sum()), 'new galaxies passed; shapes:', p[p.passed]['shape'].value_counts().to_dict())
