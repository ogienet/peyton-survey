"""Peyton Survey V: a network that reads the ellipse of a ring from its picture.

The cells of the notebook in which it was trained on a graphics card (RTX 4090), joined into one file.
Input, in the folder ellipse_data:
  ell_known_*.npz   the 575 rings of Data Release 2, visible light and H band, 384 x 384 pixels, ring in the middle, arcsinh scale 0 to 255
  ell_cand_*.npz    the 1,104 candidates of the second search, 288 x 288 pixels
  ell_meta.npz      q: the fitted ellipses of the 575 (x, y, long half-axis, axis ratio, angle in packed pixels); s: scale of each candidate; js, n: their list numbers
  zoobot_part_*     the public weights of Zoobot (convnext_nano, trained on Euclid pictures), cut into parts
Output: ell_pred.npz with 48 ellipses for each candidate (2 networks x 3 crops x 4 turns x 2 mirror images) and their median C.
"""
import glob, io, time
import numpy as np, cv2, torch, timm, torch.nn as nn, torch.nn.functional as F

MD = 'ellipse_data/'
A1 = np.concatenate([np.load(f)['a'] for f in sorted(glob.glob(MD+'ell_known_*.npz'))])
A2 = np.concatenate([np.load(f)['a'] for f in sorted(glob.glob(MD+'ell_cand_*.npz'))])
ME = np.load(MD+'ell_meta.npz')
b = b''.join(open(f, 'rb').read() for f in sorted(glob.glob(MD+'zoobot_part_*')))
try: sd = torch.load(io.BytesIO(b), weights_only=True)
except Exception:
    from safetensors.torch import load; sd = load(b)
sd = {k: v.float() for k, v in sd.items()}

def base():
    m = timm.create_model('convnext_nano', pretrained=False, num_classes=0, in_chans=3)
    r = m.load_state_dict({k.replace('encoder.', ''): v for k, v in sd.items()}, strict=False)
    return m, r

dev = 'cuda'
T1 = torch.from_numpy(A1).to(dev); Qk = torch.from_numpy(ME['q'].astype('f4')).to(dev); T2 = torch.from_numpy(A2).to(dev)

def tgt(x, y, a, q, t, H):
    """target from an ellipse in a square of half side H centered on (0, 0)"""
    return torch.stack([x/H*2, y/H*2, torch.log(a*torch.sqrt(q)/H)+1.2, -torch.log(q)*torch.cos(2*t), -torch.log(q)*torch.sin(2*t)], -1)

def inv(o, H):
    e = torch.hypot(o[..., 3], o[..., 4]); q = torch.exp(-e); r = torch.exp(o[..., 2]-1.2)*H
    return torch.stack([o[..., 0]*H/2, o[..., 1]*H/2, r/torch.sqrt(q), q, .5*torch.atan2(o[..., 4], o[..., 3])], -1)

def chans(u, gen=None, aug=False):
    """u: B, 2, h, w, values 0 to 255 (arcsinh scale) -> three channels, normalized"""
    x = u/25.5-1.5; v = torch.sinh(x)*2; V = v[:, :1]; Hh = v[:, 1:2]; B = V.shape[0]
    fl = V.flatten(1); k = torch.quantile(fl[:, ::7], .93, dim=1).clamp(min=3.).view(B, 1, 1, 1)
    if aug: k = k*torch.exp(.35*torch.randn(B, 1, 1, 1, device=u.device))
    c1 = torch.asinh(V.clamp(min=0)/k*2.)/2.4; kh = torch.quantile(Hh.flatten(1)[:, ::7], .96, dim=1).clamp(min=3.).view(B, 1, 1, 1)
    c2 = torch.asinh(Hh.clamp(min=0)/kh*2.)/2.4; c3 = (V/(2.2*k)).clamp(0, 1.6)
    x = torch.cat([c1, c2, c3], 1); return (x-.45)/.25

NN = 224

def crop_known(idx, train=True):
    """random crop, turn and mirror image of known rings, with the ellipse that belongs to it"""
    B = len(idx); U = T1[idx].float(); a0 = Qk[idx, 2]; q = Qk[idx, 3]; t = Qk[idx, 4]; S = 384
    fr = torch.exp(torch.rand(B, device=dev)*(np.log(.85)-np.log(.17))+np.log(.17)); sh = torch.randn(B, 2, device=dev)*.17
    rot = torch.rand(B, device=dev)*2*np.pi; fl = torch.where(torch.rand(B, device=dev) < .5, -1., 1.)
    H = a0/fr  # half side of the crop in pixels of the packed picture
    H = torch.minimum(H, torch.full_like(H, 300.)); cx = S/2+sh[:, 0]*H; cy = S/2+sh[:, 1]*H
    ys, xs = torch.meshgrid(torch.linspace(-1, 1, NN, device=dev), torch.linspace(-1, 1, NN, device=dev), indexing='ij')
    X = xs[None]*fl[:, None, None]; Y = ys[None].expand(B, -1, -1)
    c, s = torch.cos(rot)[:, None, None], torch.sin(rot)[:, None, None]
    dx = (X*c-Y*s)*H[:, None, None]; dy = (X*s+Y*c)*H[:, None, None]
    G = torch.stack([(cx[:, None, None]+dx+.5)/S*2-1, (cy[:, None, None]+dy+.5)/S*2-1], -1)
    out = F.grid_sample(U-38.25, G, mode='bilinear', padding_mode='zeros', align_corners=False)+38.25
    ex, ey = S/2-cx, S/2-cy; c1, s1 = torch.cos(rot), torch.sin(rot); X0 = (ex*c1+ey*s1)*fl; Y0 = (-ex*s1+ey*c1)
    ux, uy = torch.cos(t), torch.sin(t); vx = (ux*c1+uy*s1)*fl; vy = -ux*s1+uy*c1; tt = torch.atan2(vy, vx)
    nz = torch.randn_like(out)*torch.rand(B, 1, 1, 1, device=dev)*6; out = (out+nz).clamp(0, 255)
    return out, tgt(X0, Y0, a0, q, tt, H), H, (X0, Y0, a0, q, tt)

class Net(nn.Module):
    def __init__(s):
        super().__init__(); s.m, _ = base()
        s.h = nn.Sequential(nn.LayerNorm(640*49), nn.Dropout(.2), nn.Linear(640*49, 256), nn.GELU(), nn.Dropout(.2), nn.Linear(256, 5))
    def forward(s, x): f = s.m.forward_features(x); return s.h(f.flatten(1))

def loss_f(o, y): return F.smooth_l1_loss(o, y, beta=.15)

def train(tr, steps=2200, bs=96, seed=0, lr=2.5e-4):
    torch.manual_seed(seed); net = Net().to(dev)
    opt = torch.optim.AdamW([dict(params=net.m.parameters(), lr=lr*.35), dict(params=net.h.parameters(), lr=lr*2)], weight_decay=.05)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, [lr*.35, lr*2], total_steps=steps, pct_start=.15)
    sc = torch.amp.GradScaler('cuda'); tr = torch.as_tensor(tr, device=dev); net.train(); L = []
    for it in range(steps):
        ix = tr[torch.randint(len(tr), (bs,), device=dev)]; u, y, H, _ = crop_known(ix); x = chans(u, aug=True)
        with torch.autocast('cuda', dtype=torch.float16): o = net(x)
        l = loss_f(o.float(), y); opt.zero_grad(); sc.scale(l).backward(); sc.unscale_(opt)
        nn.utils.clip_grad_norm_(net.parameters(), 2.); sc.step(opt); sc.update(); sch.step(); L.append(l.item())
        if it % 400 == 399: print(it+1, round(np.mean(L[-200:]), 4), flush=True)
    return net.eval()

def crop_at(U, cx, cy, H, rot, fl, S, N=NN):
    """U: B, 2, S, S; crop centered on (cx, cy) with half side H (packed pixels), turned by rot, mirrored by fl"""
    B = U.shape[0]; ys, xs = torch.meshgrid(torch.linspace(-1, 1, N, device=dev), torch.linspace(-1, 1, N, device=dev), indexing='ij')
    X = xs[None]*fl[:, None, None]; Y = ys[None].expand(B, -1, -1); c, s = torch.cos(rot)[:, None, None], torch.sin(rot)[:, None, None]
    dx = (X*c-Y*s)*H[:, None, None]; dy = (X*s+Y*c)*H[:, None, None]
    G = torch.stack([(cx[:, None, None]+dx+.5)/S*2-1, (cy[:, None, None]+dy+.5)/S*2-1], -1)
    return F.grid_sample(U-38.25, G, mode='bilinear', padding_mode='zeros', align_corners=False)+38.25

def back(p, cx, cy, rot, fl):
    """ellipse in the frame of the crop -> frame of the packed picture"""
    X, Y = p[:, 0]*fl, p[:, 1]; c, s = torch.cos(rot), torch.sin(rot); x = cx+X*c-Y*s; y = cy+X*s+Y*c
    ux, uy = torch.cos(p[:, 4])*fl, torch.sin(p[:, 4]); t = torch.atan2(ux*s+uy*c, ux*c-uy*s)
    return torch.stack([x, y, p[:, 2], p[:, 3], t], -1)

@torch.no_grad()
def predict(net, U, cx, cy, H, S, scales=(1.,), nrot=4):
    """turned and mirrored copies; returns B, K, 5 ellipses in the packed frame"""
    P = []
    for sc_ in scales:
        for r in range(nrot):
            for f in (1., -1.):
                rot = torch.full_like(cx, r*2*np.pi/nrot+.2); fl = torch.full_like(cx, f); u = crop_at(U, cx, cy, H*sc_, rot, fl, S)
                with torch.autocast('cuda', dtype=torch.float16): o = net(chans(u))
                P.append(back(inv(o.float(), H*sc_), cx, cy, rot, fl))
    return torch.stack(P, 1)

def combine(P):
    """median ellipse, from the median center and the median shape"""
    x, y, a, q, t = [P[..., k] for k in range(5)]; la = torch.log(a*torch.sqrt(q)); e = -torch.log(q); e1, e2 = e*torch.cos(2*t), e*torch.sin(2*t)
    m = lambda v: v.median(1).values; x, y, la, e1, e2 = map(m, (x, y, la, e1, e2)); e = torch.hypot(e1, e2); q = torch.exp(-e); r = torch.exp(la)
    return torch.stack([x, y, r/torch.sqrt(q), q, .5*torch.atan2(e2, e1)], -1)

def emask(p, n):
    m = np.zeros((n, n), np.uint8); cv2.ellipse(m, ((float(p[0]), float(p[1])), (2*float(p[2]), 2*float(p[2]*p[3])), float(np.degrees(p[4]))), 1, -1); return m > 0

def iou(p, q, n):
    """area that two ellipses share, divided by the area that they cover together"""
    a, b = emask(p, n), emask(q, n); return float((a & b).sum()/max((a | b).sum(), 1))

def test(net, te, seed=5, scales=(1.,)):
    g = np.random.default_rng(seed); te = np.asarray(te); fr = np.clip(np.exp(g.normal(np.log(.36), .33, len(te))), .19, .82)
    H = torch.tensor(np.minimum(ME['q'][te, 2]/fr, 300), dtype=torch.float32, device=dev); sh = torch.tensor(g.normal(0, .13, (len(te), 2)), dtype=torch.float32, device=dev)
    cx, cy = 192+sh[:, 0]*H, 192+sh[:, 1]*H; R = []
    for b_ in range(0, len(te), 64):
        ix = torch.as_tensor(te[b_:b_+64], device=dev); P = predict(net, T1[ix].float(), cx[b_:b_+64], cy[b_:b_+64], H[b_:b_+64], 384, scales); R.append(combine(P).cpu())
    R = torch.cat(R).numpy(); I = np.array([iou(R[k], ME['q'][te[k]], 384) for k in range(len(te))]); return R, I

if __name__ == '__main__':
    t0 = time.time(); rng = np.random.default_rng(1); perm = rng.permutation(575); te = perm[:115]; tr = perm[115:]
    netA = train(tr, steps=2500, seed=1); RA, IA = test(netA, te, scales=(.8, 1., 1.25))
    print('test: overlap > 0.7', (IA > .7).mean(), '> 0.8', (IA > .8).mean(), 'median', np.median(IA))   # printed 0.913, 0.800, 0.872
    netB = train(np.arange(575), steps=2500, seed=2); netC = train(np.arange(575), steps=2500, seed=3)
    Hc = torch.tensor(144.*ME['s'][:, 1]/ME['s'][:, 0], dtype=torch.float32, device=dev); PB = []
    for net in (netB, netC):
        O = []
        for b_ in range(0, len(A2), 48):
            U = T2[b_:b_+48].float(); c0 = torch.full((len(U),), 143.5, device=dev); O.append(predict(net, U, c0, c0, Hc[b_:b_+48], 288, scales=(.75, 1., 1.3)).cpu())
        PB.append(torch.cat(O))
    PB = torch.cat(PB, 1); CBN = combine(PB).numpy()
    np.savez(MD+'ell_pred.npz', P=PB.numpy(), C=CBN, js=ME['js'], n=ME['n'], s=ME['s'], te=te, RA=RA, IA=IA); print(round(time.time()-t0), 's')
