"""A14_coverage.py — 覆盖项（coverage）扩展。

问题：主模型里 S 是贡献者数据质量的加权平均，因此 500 家企业的池与 8,000 家的
每标记精度相同。真实育种里精度还取决于池子覆盖了行业种质的多少——只能从参与
企业取样。

扩展：A_φ = S_φ · C(N)，C(N) = N/(N+K0)，N = Σ n_ψ ρ_ψ 为参与份额。
K0 是半饱和参量，读法是"池子要覆盖到行业多大比例才算成熟"。K0 → 0 时逐位退化
为原模型（covmod 与 amodel 偏差 1.7e-16，amodel2 为 0.0）。

三个问题
  1 洼地在什么 K0 之下还存在？（阈值 K0*）
  2 顺序结论对 K0 敏感吗？
  3 联邦的代价对 K0 敏感吗（覆盖项应当削弱"只有稀释、没有精度收益"的偏误）？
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
import covmod as CV  # noqa: E402

W_CN = np.array([0.017, 0.078, 0.906])
GAM, LAM = 0.45, 0.30
KAPPA = 0.039112
RATE = 0.05
PG = np.linspace(0, 1, 41)
CGRID = np.linspace(0, 1, 41)
K0S = [0.0, 0.01, 0.02, 0.03, 0.05, 0.10]
N_POP_TROUGH, N_POP_ORDER, N_POP_FED = 16, 16, 12


def npv_ratio(Wbar, T, horizon=5):
    W0 = float(np.interp(0.0, PG, Wbar))
    num = sum((float(np.interp(min(1.0, t / T), PG, Wbar)) - KAPPA / T)
              / (1 + RATE) ** t for t in range(1, horizon + 1))
    den = sum(W0 / (1 + RATE) ** t for t in range(1, horizon + 1))
    return num / den


def dip_stats(m):
    e = m[0]
    j = int(np.argmin(m))
    return (m[j] - e) / e, e, j


# ---------------------------------------------------------------- 1 阈值
rows = []
# 基线参与率：无覆盖项（K0=0）时各总体 c=0 的均衡。
# C_at_baseline 用这个参与率算 C(N,K0)，即"若只有广度起作用、参与率仍停在基线"
# 的描述性口径，与同行的均衡型洼地/终期倍数不构成反事实矛盾。
RHO0 = []
for s in range(N_POP_TROUGH):
    f, st = amodel.build(amodel.RANDOM_SEED + s, W_CN)
    RHO0.append(CV.solve_cov(f, st, W_CN, c=0.0, K0=0.0,
                             gamma=GAM, lam=LAM)[0])
print(f"  baseline participation = {np.mean([W_CN @ r for r in RHO0]):.4f}")

for K0 in K0S:
    W = []
    for s in range(N_POP_TROUGH):
        f, st = amodel.build(amodel.RANDOM_SEED + s, W_CN)
        w_ = []
        for c in CGRID:
            rho, Se, d, V, C = CV.solve_cov(f, st, W_CN, c=c, K0=K0,
                                            gamma=GAM, lam=LAM)
            w_.append(CV.welfare_cov(f, Se, d, c=c, gamma=GAM, lam=LAM))
        W.append(w_)
    W = np.array(W).mean(0)
    dp, e, j = dip_stats(W)
    # 旧口径把参与率硬编码为 [0.5, 0.55, 0.038]（8.6%），低于模型自身的 9.5%，
    # 与表内其他列不同源；现统一用 RHO0。
    C0 = (float(np.mean([CV.coverage(r, W_CN, K0) for r in RHO0]))
          if K0 > 0 else 1.0)
    rows.append({'K0': K0, 'W0': e, 'dip_pct': dp * 100, 'c_min': CGRID[j],
                 'terminal': W[-1] / e, 'C_at_baseline': C0})
    print(f"K0={K0:5.2f}  W0={e:.5f}  dip={dp*100:+6.2f}%  c*={CGRID[j]:.2f}  "
          f"end={W[-1]/e:5.2f}x", flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A14_trough.csv'), index=False)

# ---------------------------------------------------------------- 2 顺序
ELITE = np.outer(np.array([1.0, 1.0, 0.0]), np.array([1.0, 1.0, 0.0]))
REST = 1.0 - ELITE
PATHS = [('S simultaneous', None, None, False),
         ('E elite first', ELITE, REST, True),
         ('L tail first', REST, ELITE, True)]

rows = []
for K0 in K0S:
    for name, mA, mB, ts in PATHS:
        W = []
        for s in range(N_POP_ORDER):
            f, pk = A2.build2(amodel.RANDOM_SEED + s, ('CN',))
            w_ = []
            for p in PG:
                c1, c2 = A2.prog2(p, ts)
                w_.append(A2.evaluateK(f, pk, c1=c1, c2=c2, mA=mA, mB=mB,
                                       gamma=GAM, lam=LAM, K0=K0)['W'])
            W.append(w_)
        m = np.array(W).mean(0)
        dp, e, j = dip_stats(m)
        rows.append({'K0': K0, 'path': name, 'dip_pct': dp * 100,
                     'c_min': PG[j], 'npv_T5': npv_ratio(m, 5),
                     'below_share': float((m < e).mean())})
        print(f"K0={K0:5.2f}  {name:16s} dip={dp*100:+6.2f}%  "
              f"NPV5={npv_ratio(m,5):.3f}", flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A14_ordering.csv'), index=False)

# ---------------------------------------------------------------- 3 联邦
def masks(K, nreg=2):
    intra = np.zeros((K, K))
    for r in range(nreg):
        intra[3 * r:3 * r + 3, 3 * r:3 * r + 3] = 1.0
    return {'ALL': np.ones((K, K)), 'INTRA': intra, 'CROSS': 1.0 - intra}


FED = [('P0 single region', ('CN',), None, None, False, 1.0),
       ('P1 two regions at once', ('CN', 'IN'), 'ALL', None, False, 1.5),
       ('P2 geography first', ('CN', 'IN'), 'INTRA', 'CROSS', True, 1.5),
       ('C1 same composition, no extra distance', ('CN', 'CN'), 'ALL', None, False, 1.0),
       ('C2 same composition, distance 1.5x', ('CN', 'CN'), 'ALL', None, False, 1.5)]

rows = []
for K0 in K0S:
    for name, regions, mAk, mBk, ts, phi in FED:
        W = []
        for s in range(N_POP_FED):
            f, pk = A2.build2(amodel.RANDOM_SEED + s, regions, phi=phi)
            mk = masks(pk['K'], len(regions)) if pk['K'] > 3 else None
            w_ = []
            for p in PG:
                c1, c2 = A2.prog2(p, ts)
                kw = {}
                if mk:
                    kw = {'mA': mk[mAk] if mAk else None,
                          'mB': mk[mBk] if mBk else None}
                w_.append(A2.evaluateK(f, pk, c1=c1, c2=c2, gamma=GAM, lam=LAM,
                                       K0=K0, **kw)['W'])
            W.append(w_)
        m = np.array(W).mean(0)
        dp, e, j = dip_stats(m)
        rows.append({'K0': K0, 'path': name, 'dip_pct': dp * 100,
                     'terminal': m[-1] / e})
        print(f"K0={K0:5.2f}  {name:40s} dip={dp*100:+6.2f}%  "
              f"end={m[-1]/e:.3f}", flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A14_federation.csv'), index=False)
print('done')
