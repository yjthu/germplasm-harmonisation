"""
A13_weighted_ordering.py — 顺序结论对福利加总权重的敏感性。

背景：正文 W 是按企业数平均（per-firm mean），90.6% 的 L 型长尾支配加总。
§4.5 的 caveat 说"按产量加权，精英块会更重"。本脚本把这句话变成数字：

  W_w(k) = Σ_cel w_cell · W_cell / Σ_cel w_cell,   w = (k, 1, 1)  即 1 家 H 企业 = k 家 L 企业
  k ∈ {1, 2, 5, 10, 20}；k=1 逐位复现 A10c 的基线（权重 = nc 实现份额）。

路径与种子与 A10c_ordering.py 完全相同（S/E/L，32 总体，41 点，两阶段等长）。
报告每个 k 下三条路径的洼地深度（% of W(0)）与 5 年 NPV（T=5, r=5%）。

输出：A13_weighted.csv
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
BETA = A2.BETA
KAPPA = 0.039112
R = 0.05
WEIGHTS = [1, 2, 5, 10, 20]

K = 3
q = np.array([1.0, 1.0, 0.0])
ELITE = np.outer(q, q)
REST = 1.0 - ELITE

PATHS = [
    ('S simultaneous', None, None, False),
    ('E elite first', ELITE, REST, True),
    ('L tail first', REST, ELITE, True),
]


def welfare_by_cell(firms, pack, V, S, lam):
    """返回每格的 W_cell（λβS_cell + 该格企业剩余均值），不含权重。"""
    cell, F = firms['cell'], firms['F']
    out = np.zeros(pack['K'])
    for k in range(pack['K']):
        m = cell == k
        if m.any():
            out[k] = lam * BETA * S[k] + np.mean(np.maximum(V[m] - F[m], 0.0))
    return out


def npv_ratio(Wbar, T=5, horizon=5):
    W0 = float(np.interp(0.0, PG, Wbar))
    num = sum((float(np.interp(min(1.0, t / T), PG, Wbar)) - KAPPA / T)
              / (1 + R) ** t for t in range(1, horizon + 1))
    den = sum(W0 / (1 + R) ** t for t in range(1, horizon + 1))
    return num / den


rows = []
for name, mA, mB, ts in PATHS:
    # 每个种子的逐格福利路径与实现份额：Wc[seed, p, K]，NC[seed, K]
    Wc = np.zeros((len(SEEDS), len(PG), K))
    NC = np.zeros((len(SEEDS), K))
    for si, s in enumerate(SEEDS):
        f, pk = A2.build2(amodel.RANDOM_SEED + s, ('CN',))
        NC[si] = pk['nc']
        for pi, p in enumerate(PG):
            c1, c2 = A2.prog2(p, ts)
            rho, S, d, V = A2.solveK(f, pk, c1=c1, c2=c2, mA=mA, mB=mB,
                                     gamma=GAM, lam=LAM)
            Wc[si, pi] = welfare_by_cell(f, pk, V, S, LAM)
    # 权重：w_cell = nc_cell * (k,1,1)（1 家 H 企业按 k 家计），k=1 逐位复现 A10c 基线
    for k in WEIGHTS:
        mult = np.array([float(k), 1.0, 1.0])
        paths = np.zeros((len(SEEDS), len(PG)))
        for si in range(len(SEEDS)):
            w = NC[si] * mult
            w = w / w.sum()
            paths[si] = Wc[si] @ w
        Wpath = paths.mean(0)
        e, j = Wpath[0], int(np.argmin(Wpath))
        rows.append({'path': name, 'wH_per_L': k,
                     'depth': Wpath[j] - e,
                     'depth_pct': (Wpath[j] - e) / e * 100,
                     'c_min': PG[j],
                     'below_share': float((Wpath < e).mean()),
                     'delta': Wpath[-1] - e,
                     'npv_T5': npv_ratio(Wpath)})
    r = rows[-len(WEIGHTS):]
    print(name, flush=True)
    for x in r:
        print(f"  wH={x['wH_per_L']:>2}  dip={x['depth_pct']:+6.2f}%  "
              f"NPV5={x['npv_T5']:.3f}", flush=True)

pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A13_weighted.csv'), index=False)
print('saved A13_weighted.csv')
