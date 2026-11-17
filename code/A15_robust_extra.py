"""A15_robust_extra.py — 三项补强检查。

A. λ 的上界：把免费搭车份额扫到 0.70，看"洼地存在"的符号是否翻转。
B. 覆盖口径：head（按参与企业数）与 info（按带来的信息量）两种口径，
   把阈值统一表述为"基线覆盖率 C(0)"，这样两种口径可比。
C. 质量门槛 × 覆盖项：门槛会压缩广度，而广度现在有价格，所以 0.028 的方向
   需要在带覆盖项的模型里重算。
"""
import os
import sys
import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
import amodel  # noqa: E402
import covmod as CV  # noqa: E402

W_CN = np.array([0.017, 0.078, 0.906])
CGRID = np.linspace(0, 1, 41)
GAM = 0.45
NPOP = 10
lam_default = 0.30


def baseline_rho(npop=NPOP):
    """无覆盖项（K0=0）时各总体 c=0 的均衡参与率与**进池质量**。
    info 口径要用采纳者的条件均值，不能用类型均值。"""
    out = []
    for s in range(npop):
        f, st = amodel.build(amodel.RANDOM_SEED + s, W_CN)
        r, Se, d, V, C = CV.solve_cov(f, st, W_CN, c=0.0, K0=0.0, gamma=GAM,
                                      lam=lam_default)
        out.append((r, amodel.adopter_means(f, V)))
    return out


def dip_of(K0=0.0, lam=0.30, measure='head', gate=None, npop=NPOP):
    W = []
    for s in range(npop):
        f, st = amodel.build(amodel.RANDOM_SEED + s, W_CN)
        row = []
        for c in CGRID:
            r, Se, d, V, C = CV.solve_cov(f, st, W_CN, c=c, K0=K0, gamma=GAM,
                                          lam=lam, measure=measure, gate=gate)
            row.append(CV.welfare_cov(f, Se, d, c=c, gamma=GAM, lam=lam))
        W.append(row)
    W = np.array(W).mean(0)
    e = W[0]
    j = int(np.argmin(W))
    # 覆盖率列与附录 E 的表 E1 同口径：基线参与率（K0=0 的均衡）下算 C(N,K0)，
    # 而不是把 K0 反馈进均衡后再取 C——后者会与同表其他列不同源。
    if K0 > 0:
        C0 = float(np.mean([CV.coverage(r, W_CN, K0, measure=measure, meanI=mi)
                            for r, mi in baseline_rho(npop)]))
    else:
        C0 = 1.0
    return (W[j] - e) / e * 100, C0, e


# ---------------------------------------------------------------- A. λ 上界
rows = []
for lam in (0.05, 0.15, 0.30, 0.50, 0.70):
    dp, _, e = dip_of(lam=lam)
    rows.append({'lam': lam, 'dip_pct': dp, 'W0': e})
    print(f'A lam={lam:4.2f}  dip={dp:+6.2f}%  W0={e:.5f}', flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A15_lambda_max.csv'), index=False)

# ---------------------------------------------------------------- B. 覆盖口径
rows = []
for measure in ('head', 'info'):
    for K0 in (0.01, 0.02, 0.03, 0.05, 0.08):
        dp, C0, e = dip_of(K0=K0, measure=measure)
        rows.append({'measure': measure, 'K0': K0, 'C_at_baseline': C0,
                     'dip_pct': dp, 'W0': e})
        print(f'B {measure:5s} K0={K0:5.2f}  C(0)={C0:.3f}  dip={dp:+6.2f}%'
              f'  W0={e:.5f}', flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A15_coverage_measure.csv'), index=False)

# ---------------------------------------------------------------- C. 门槛 × 覆盖
rows = []
for K0 in (0.0, 0.02):
    base = None
    for name, gate in (('no gate', None), ('floor (L excluded)', (1, 1, 0))):
        dp, C0, e = dip_of(K0=K0, gate=gate)
        if base is None:
            base = e
        rows.append({'K0': K0, 'regime': name, 'W_at_c0': e, 'dW_vs_nogate': e - base,
                     'dip_pct': dp, 'C_at_baseline': C0})
        print(f'C K0={K0:4.2f}  {name:20s}  W(0)={e:.5f}  dW={e-base:+.5f}  '
              f'dip={dp:+6.2f}%', flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A15_gate_coverage.csv'), index=False)
print('done')
