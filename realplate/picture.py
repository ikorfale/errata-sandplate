"""Top: figures from the game. Bottom: the closest a real steel plate comes, shaken at the same point. Reads result.json."""
import json, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import compare as c
H = c.HERE; r = json.load(open(H + '/result.json')); T, R = r['targets'], r['runs']['nu .3 main']; b = np.array(R['best'])
o = np.argsort(-b); pick = [o[0], o[3], o[len(o) // 4], o[len(o) // 2], o[3 * len(o) // 4], o[-1]]
c.G = (np.arange(160) + .5) / 160; c.N = 160; C, P = c.cos_plate(), c.real_plate(.3)[0]
fig, ax = plt.subplots(2, 6, figsize=(13, 5), facecolor='#14171c')
for j, i in enumerate(pick):
    f, x, y = T[i]
    for a, p, g in ((ax[0, j], C, f), (ax[1, j], P, R['at'][i])):
        a.imshow(p.sand(g, (x, y))[0].reshape(160, 160), cmap='cividis', vmin=0, vmax=1); a.set_xticks([]); a.set_yticks([])
        a.plot(x * 160 - .5, y * 160 - .5, 'o', ms=5, mfc='none', mec='#ff5a4d', mew=1.5)
    ax[0, j].set_title(f'pitch {f}', color='w', fontsize=10); ax[1, j].set_title(f'pitch {R["at"][i]:.1f}, match {b[i]:.2f}', color='w', fontsize=10)
ax[0, 0].set_ylabel('game', color='w', fontsize=12); ax[1, 0].set_ylabel('real plate', color='w', fontsize=12)
fig.suptitle(f'{(b >= c.WIN).sum()} of {len(b)} figures survive on a real plate (match 0.85 or more). Best, 4th, then quartiles and worst; red ring = shaken point', color='w', fontsize=11)
fig.tight_layout(); fig.savefig(H + '/realplate.png', dpi=110)
