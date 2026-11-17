"""
A12_stage_robust.py — 补 §4.5 的顺序结论在"阶段长度"与"NPV 窗口"上的短板。

动机
----
§4.5 的 Table 3 三行都假设两个等长阶段（各占一半成本）。真实政策不会这么整齐：
往往先把便宜的、容易谈的做完，或者相反，先啃硬骨头。若结论只在 50/50 成立，
它就是"挑了一个恰好对我有利的基准"。这里把阶段长度放开到 s1=0.25–0.75。

另外，Table 3 的 NPV 是 5 年窗口。窗口越长，三条路径的端点（相同）权重越大，
顺序带来的差异必然衰减。这里同时报 5/10/20 年，看排序会不会翻转。

以及顺带补联邦的单点问题（φ 只测了 1.0 与 1.5 两个值）。

输出
----
A12_stages.csv   3 种顺序 × 5 个阶段划分（S 与 s1 无关，只算一次）
A12_paths.csv    对应的 W(p) 曲线（画图备用）
A12_phi.csv      两区域一次建成，φ = 1.00–2.00 五个取值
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
SEEDS_PHI = range(16)
GAM, LAM = 0.45, 0.30
KAPPA = 0.039112
R = 0.05

q = np.array([1.0, 1.0, 0.0])
ELITE = np.outer(q, q)
REST = 1.0 - ELITE

ORDERS = [('E elite first', ELITE, REST),
          ('L tail first', REST, ELITE)]
SHARES = (0.25, 0.40, 0.50, 0.60, 0.75)
PHIS = (1.00, 1.25, 1.50, 1.75, 2.00)


def prog3(p, s1):
    """总进度 p 映射成两阶段进度；第一阶段吃掉 s1 的成本份额。"""
    return min(1.0, p / s1), max(0.0, (p - s1) / (1.0 - s1))


def npv_ratio(Wbar, T, horizon=5):
    W0 = float(np.interp(0.0, PG, Wbar))
    num = sum((float(np.interp(min(1.0, t / T), PG, Wbar)) - KAPPA / T)
              / (1 + R) ** t for t in range(1, horizon + 1))
    den = sum(W0 / (1 + R) ** t for t in range(1, horizon + 1))
    return num / den


def run(order_name, mA, mB, s1, seeds=SEEDS, regions=('CN',), phi=1.5,
        simultaneous=False):
    W = []
    for s in seeds:
        f, pk = A2.build2(amodel.RANDOM_SEED + s, regions, phi=phi)
        w_ = []
        for p in PG:
            if simultaneous:
                c1 = c2 = p
            else:
                c1, c2 = prog3(p, s1)
            w_.append(A2.evaluateK(f, pk, c1=c1, c2=c2, mA=mA, mB=mB,
                                   gamma=GAM, lam=LAM)['W'])
        W.append(w_)
    W = np.array(W)
    m = W.mean(0)
    e = m[0]
    j = int(np.argmin(m))
    row = {'order': order_name, 's1': s1, 'depth': m[j] - e,
           'depth_norm': (m[j] - e) / e, 'c_min': PG[j],
           'below_share': float((m < e).mean()), 'delta': m[-1] - e}
    for h in (5, 10, 20):
        row[f'npv_{h}y'] = npv_ratio(m, 5, h)
    return row, m


rows, curves = [], []

# S：与阶段划分无关，只算一次
row, m = run('S simultaneous', None, None, np.nan, simultaneous=True)
rows.append(row)
print(f"S  depth={row['depth_norm']:+.1%}  npv5={row['npv_5y']:.3f}  "
      f"npv20={row['npv_20y']:.3f}", flush=True)
for i, p in enumerate(PG):
    curves.append({'order': 'S simultaneous', 's1': np.nan, 'p': p, 'W_mean': m[i]})

for name, mA, mB in ORDERS:
    for s1 in SHARES:
        row, m = run(name, mA, mB, s1)
        rows.append(row)
        print(f"{name:14s} s1={s1:.2f}  depth={row['depth_norm']:+.1%}  "
              f"c*={row['c_min']:.2f}  below={row['below_share']:.0%}  "
              f"npv5={row['npv_5y']:.3f}  npv10={row['npv_10y']:.3f}  "
              f"npv20={row['npv_20y']:.3f}", flush=True)
        for i, p in enumerate(PG):
            curves.append({'order': name, 's1': s1, 'p': p, 'W_mean': m[i]})

pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A12_stages.csv'), index=False)
pd.DataFrame(curves).to_csv(os.path.join(OUT, 'A12_paths.csv'), index=False)

print('\n--- phi sweep (two regions, all at once) ---', flush=True)
phi_rows = []
for phi in PHIS:
    row, _ = run('P1 all at once', None, None, np.nan, seeds=SEEDS_PHI,
                 regions=('CN', 'IN'), phi=phi, simultaneous=True)
    row['phi'] = phi
    phi_rows.append(row)
    print(f"phi={phi:.2f}  depth={row['depth_norm']:+.1%}", flush=True)

pd.DataFrame(phi_rows).to_csv(os.path.join(OUT, 'A12_phi.csv'), index=False)
print('done', flush=True)
