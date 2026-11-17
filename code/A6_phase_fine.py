"""A6_phase_fine.py — 细网格 (21×15) 的政策相图，供 Fig 3 使用。

分类口径（与 Fig 3 的着色、与 §4.4 的文字完全一致，两判据、不含其它附加条件）：
    worthwhile  := gain > KAPPA_HI
    has trough  := dip < -TROUGH_TOL
    green  = worthwhile and not has trough
    amber  = worthwhile and has trough
    red    = not worthwhile

TROUGH_TOL = 2e-3，约等于 W(0) 的 2.7%，远高于数值噪声。

修正记录：本脚本原用 -2e-4（且额外要求 gain > |dip|），而 Fig 3 的着色用 -2e-3。
两处不一致导致正文引用的分区计数（90/142/83）与图上看到的区域面积对不上。
现统一到 -2e-3，两判据，重新生成后为 112/120/83。
"""
import os
import numpy as np
import pandas as pd
from amodel import build, solve, welfare

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
W_CN = np.array([0.017, 0.078, 0.906])
KAPPA_HI, THETA = 0.0391, 2.0
TROUGH_TOL = 2e-3
_C = {}


def pop(s):
    if s not in _C:
        _C[s] = build(s, W_CN)
    return _C[s]


def curve(g, l, seeds=range(5), cgrid=np.linspace(0, 1, 21)):
    out = []
    for c in cgrid:
        v = []
        for s in seeds:
            f, st = pop(s)
            rho, S, d, V = solve(f, st, W_CN, c=c, gamma=g, lam=l, theta=THETA)
            v.append(welfare(f, V, S, d, gamma=g, lam=l, c=c))
        out.append(np.mean(v))
    return np.array(out), cgrid


rows = []
for g in np.linspace(0.15, 0.85, 21):
    for l in np.linspace(0.0, 0.70, 15):
        W, cg = curve(g, l)
        j = int(np.argmin(W)); dip = W[j] - W[0]; gain = W[-1] - W[0]
        hd = dip < -TROUGH_TOL
        worth = gain > KAPPA_HI
        rows.append({'gamma': g, 'lam': l, 'gain': gain, 'dip': dip,
                     'has_dip': hd, 'worth': worth,
                     'regime': ('A invest now' if worth and not hd else
                                'B invest all-at-once' if worth and hd else
                                'C not worth it')})
d = pd.DataFrame(rows)
d.to_csv(os.path.join(OUT, 'A6_phase_fine.csv'), index=False)
print(d.regime.value_counts().to_string())
print(f'max dip = {d.dip.min():.4f}')
print(f'λ=0 时 has_dip = {d[d.lam==0].has_dip.mean():.2f}')
print('saved A6_phase_fine.csv')
