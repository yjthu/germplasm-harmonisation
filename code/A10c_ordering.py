"""
A10c_ordering.py — 顺序本身是不是一个政策变量？

发现（先做单区域，避免把"联邦"的效应混进来）
--------------------------------------------
同时推进 vs 精英先、长尾后，端点完全相同、成本相同，但洼地深度差一倍。
这不是掩码造成的（把两张掩码都按同一个 c 推进，结果与同时推进逐位相同），
而是**顺序**造成的。所以再加一个反方向的顺序作对照：长尾先、精英后。

三个路径（单区域，K=3）
  S  simultaneous        r ≡ c
  E  elite-first         H/M 对先满，L 对后满
  L  tail-first          反过来

报告：depth、c*、低于基准的时长占比、终期 delta、以及 5 年 NPV（T=1/3/5）。
NPV 口径与 §5.2 一致：W_t = W(min(1, t/T))，每年付 κ/T。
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

PG = np.linspace(0, 1, 41)
SEEDS = range(32)
GAM, LAM = 0.45, 0.30
KAPPA = 0.039112
R = 0.05

K = 3
q = np.array([1.0, 1.0, 0.0])
ELITE = np.outer(q, q)
REST = 1.0 - ELITE

PATHS = [
    ('S simultaneous', None, None, False),
    ('E elite first', ELITE, REST, True),
    ('L tail first', REST, ELITE, True),
]


def npv_ratio(Wbar, T, horizon=5):
    """Wbar: 平均 W(p)。返回 5 年窗口的 NPV 比值（相对不作为）。"""
    W0 = float(np.interp(0.0, PG, Wbar))
    num = sum((float(np.interp(min(1.0, t / T), PG, Wbar)) - KAPPA / T)
              / (1 + R) ** t for t in range(1, horizon + 1))
    den = sum(W0 / (1 + R) ** t for t in range(1, horizon + 1))
    return num / den


rows, curves = [], []
for name, mA, mB, ts in PATHS:
    W = []
    for s in SEEDS:
        f, pk = A2.build2(amodel.RANDOM_SEED + s, ('CN',))
        w_ = []
        for p in PG:
            c1, c2 = A2.prog2(p, ts)
            w_.append(A2.evaluateK(f, pk, c1=c1, c2=c2, mA=mA, mB=mB,
                                   gamma=GAM, lam=LAM)['W'])
        W.append(w_)
    W = np.array(W)
    m = W.mean(0)
    e = m[0]
    j = int(np.argmin(m))
    rows.append({'path': name, 'depth': m[j] - e, 'depth_norm': (m[j] - e) / e,
                 'c_min': PG[j], 'below_share': float((m < e).mean()),
                 'delta': m[-1] - e,
                 'npv_T1': npv_ratio(m, 1), 'npv_T3': npv_ratio(m, 3),
                 'npv_T5': npv_ratio(m, 5)})
    for i, p in enumerate(PG):
        curves.append({'path': name, 'p': p, 'W_mean': m[i],
                       'W_sd': W[:, i].std()})
    print(f'{name:22s} depth={m[j] - e:+.5f} ({((m[j] - e) / e):+.1%})  '
          f'c*={PG[j]:.2f}  below={rows[-1]["below_share"]:.0%}  '
          f'NPV(5y,T=5)={rows[-1]["npv_T5"]:.3f}')

pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A10c_ordering.csv'), index=False)
pd.DataFrame(curves).to_csv(os.path.join(OUT, 'A10c_paths.csv'), index=False)
