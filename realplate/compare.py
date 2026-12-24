"""Real free-edge square plate (Kirchhoff, Ritz in Legendre polynomials) against the game's cosine plate. See PREREG.md."""
import json, subprocess, sys, os
import numpy as np
from numpy.polynomial import legendre as L
from scipy.linalg import eigh
HERE = os.path.dirname(os.path.abspath(__file__))
P, N, ETA, SIG, WIN, M = 30, 40, 0.03, 0.35, 0.85, 11
G = (np.arange(N) + .5) / N                                   # cell centres, side 1

def basis(x, d):                                              # d-th derivative of normalised Legendre polynomials, x in [-1,1]
    out = []
    for n in range(P):
        c = np.zeros(n + 1); c[n] = np.sqrt((2 * n + 1) / 2)
        out.append(L.legval(x, L.legder(c, d)) if d <= n else np.zeros_like(x))
    return np.array(out)

def solve(nu):
    q, w = L.leggauss(P + 4); B = [basis(q, d) for d in range(3)]
    I = lambda a, b: (B[a] * w) @ B[b].T
    m, s1, s2, c = I(0, 0), I(1, 1), I(2, 2), I(2, 0)
    K = np.kron(s2, m) + np.kron(m, s2) + nu * (np.kron(c, c.T) + np.kron(c.T, c)) + 2 * (1 - nu) * np.kron(s1, s1)
    lam, V = eigh((K + K.T) / 2)
    return 4 * np.sqrt(np.clip(lam, 0, None)), V              # Omega for side 1; V in the orthonormal basis

class Plate:                                                  # modes with rms 1 on the unit square
    def __init__(s, w, shape, at, rigid=0): s.w, s.shape, s.at, s.rigid = w, shape, at, rigid
    def sand(s, f, p):
        f = np.atleast_1d(f)[:, None]; g = s.at(p)[None]; W = s.w[None]
        d = W * W - f * f; e = ETA * W * f; r = g * f * f / (d * d + e * e)
        re, im = (r * d) @ s.shape, (r * e) @ s.shape
        if s.rigid:                                           # rigid motion: translation and two tilts, frequency 0
            q = np.sqrt(12); x = np.tile(G, N) - .5; y = np.repeat(G, N) - .5
            re = re - (1 + q * q * ((p[0] - .5) * x + (p[1] - .5) * y))
        u2 = re * re + im * im
        return np.exp(-u2 / u2.mean(1, keepdims=True) / (2 * SIG * SIG))

def real_plate(nu, rigid=0, fcut=260):
    om, V = solve(nu); w = om / np.pi ** 2; k = (w > 0.5) & (w < fcut); C = V[:, k].reshape(P, P, -1); b = basis(2 * G - 1, 0)
    # first index = x, second = y; grid row = y, as in core.js. Factor 2: rms 1 over an area of 4 -> unit square
    S = 2 * np.einsum('pi,qj,pqm->mji', b, b, C).reshape(k.sum(), -1)
    def at(p):
        bx, by = basis(np.array([2 * p[0] - 1.]), 0)[:, 0], basis(np.array([2 * p[1] - 1.]), 0)[:, 0]
        return 2 * np.einsum('p,q,pqm->m', bx, by, C)
    return Plate(w[k], S, at, rigid), om

def cos_plate():
    ab = [(a, b) for a in range(M + 1) for b in range(M + 1) if a + b]; k = lambda a: np.sqrt(2) if a else 1.
    f = lambda a, x: k(a) * np.cos(a * np.pi * x)
    S = np.array([np.outer(f(b, G), f(a, G)).ravel() for a, b in ab])
    return Plate(np.array([a * a + b * b for a, b in ab], float), S, lambda p: np.array([f(a, p[0]) * f(b, p[1]) for a, b in ab]))

def match(T, S):
    t = T - T.mean(); s = S - S.mean(1, keepdims=True)
    return np.maximum(0, s @ t / np.sqrt((t * t).sum() * (s * s).sum(1)))

def targets():
    js = "const c=require(process.argv[1]);const t=[...c.LEVELS.map(l=>[l.f,...l.at]),...c.PLATES];" \
         "console.log(JSON.stringify(t.map(p=>({p,s:Array.from(c.sand(c.field(p[0],p[1],p[2],c.N)))}))))"
    return json.loads(subprocess.check_output(['node', '-e', js, os.path.join(HERE, '..', 'core.js')]))

if __name__ == '__main__':
    pub = np.array([13.468, 19.596, 24.270, 34.8008, 34.8008, 61.093, 61.093, 63.687, 69.2653, 77.1724, 105.461, 105.461, 117.108])
    pl, om = real_plate(.3); got = om[3:15]; err = abs(got / pub - 1).max()
    print('rigid modes', om[:3].round(4), '| solver', got.round(4), '| worst error %.4f%%' % (100 * err))
    if err > 1e-4: sys.exit('gate failed')
    T = targets(); C = cos_plate(); F = np.geomspace(1, 110, 1500)
    worst = max(abs(C.sand(t['p'][0], t['p'][1:])[0] - np.array(t['s'])).max() for t in T)
    print('python copy of core.js, largest sand difference: %.1e' % worst)
    print('positive control, lowest self match: %.4f' % min(match(np.array(t['s']), C.sand(t['p'][0], t['p'][1:]))[0] for t in T))
    f0 = np.array([t['p'][0] for t in T]); low = f0 <= 20; n = len(T)
    def run(p, shift=0):
        best, arg, same = [], [], []
        for i, t in enumerate(T):
            pt = T[(i + shift) % n]['p'][1:]; m = match(np.array(t['s']), p.sand(F, pt))
            best.append(m.max()); arg.append(F[m.argmax()]); same.append(match(np.array(t['s']), p.sand(t['p'][0], pt))[0])
        return map(np.array, (best, arg, same))
    out = {}
    for name, p, sh in [('nu .3 main', pl, 0), ('nu .3 rigid', real_plate(.3, 1)[0], 0), ('nu .225', real_plate(.225)[0], 0),
                        ('nu .33', real_plate(.33)[0], 0), ('nu .3, other point', pl, 37), ('cosine, other point', C, 37)]:
        b, a, s = run(p, sh); ok = b >= WIN
        print(f'{name:20s} pass {ok.sum():2d}/{n} | pitch<=20 {ok[low].sum()}/{low.sum()}, above {ok[~low].sum()}/{(~low).sum()} | median best {np.median(b):.3f} | same pitch: pass {(s >= WIN).sum()}, median {np.median(s):.3f}')
        out[name] = dict(best=b.round(4).tolist(), at=a.round(3).tolist(), same=s.round(4).tolist())
    json.dump(dict(targets=[t['p'] for t in T], runs=out), open(os.path.join(HERE, 'result.json'), 'w'))
