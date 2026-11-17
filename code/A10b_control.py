"""
A10b_control.py — 把"联邦"拆成两个可分离的效应。

P0 (单区域) 与 P1 (CN+IN) 同时改变了两个东西：**伙伴的构成**（B 区更碎片化）
与**跨区基因距离**（φ=1.5 倍）。两个都要，但必须分开报，否则"联邦更差"这句话
不能归因。四个格子：

  构成相同、无跨区距离 : ('CN','CN'), φ=1.0   —— 纯粹的"池更大"
  构成相同、有跨区距离 : ('CN','CN'), φ=1.5   —— 纯粹的距离
  构成不同、有跨区距离 : ('CN','IN'), φ=1.5   —— = P1

预期：池更大本身是中性的（构成相同 ⇒ S 不变），距离才是把洼地做深的东西。
若 Q1 ≈ P0 且 Q2 ≈ P1，则"联邦更差"来自距离与低质量伙伴，而非"联邦"这件事。
"""
import os
import sys
import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
import amodel  # noqa: E402
import amodel2 as A2  # noqa: E402

PG = np.linspace(0, 1, 31)
SEEDS = range(16)
GAM, LAM = 0.45, 0.30


def run(regions, phi):
    W, R = [], []
    for s in SEEDS:
        firms, pk = A2.build2(amodel.RANDOM_SEED + s, regions, phi=phi)
        w_, r_ = [], []
        for p in PG:
            out = A2.evaluateK(firms, pk, c1=p, c2=p, gamma=GAM, lam=LAM)
            w_.append(out['W'])
            r_.append(out['T100'])
        W.append(w_)
        R.append(r_)
    return np.array(W), np.array(R)


rows = []
cases = [
    ('Q0 one region', ('CN',), 1.0),
    ('Q1 two, same composition, phi=1.0', ('CN', 'CN'), 1.0),
    ('Q2 two, same composition, phi=1.5', ('CN', 'CN'), 1.5),
    ('Q4 two, B fragmented, phi=1.5 (=P1)', ('CN', 'IN'), 1.5),
]
for name, regs, phi in cases:
    W, R = run(regs, phi)
    m = W.mean(0)
    j = int(np.argmin(m))
    rows.append({'case': name, 'W0': m[0], 'W1': m[-1], 'delta': m[-1] - m[0],
                 'depth': m[j] - m[0], 'depth_norm': (m[j] - m[0]) / m[0],
                 'c_min': PG[j], 'T100_end': R.mean(0)[-1]})
    print(f'{name:38s} depth={m[j] - m[0]:+.5f} '
          f'({(m[j] - m[0]) / m[0]:+.1%})  delta={m[-1] - m[0]:+.5f}  c*={PG[j]:.2f}')

pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A10b_control.csv'), index=False)
