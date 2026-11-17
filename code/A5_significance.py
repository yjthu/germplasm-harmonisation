"""
A5_significance.py — dip 的统计推断与稳健性。

1. 逐 seed 估计 dip = min_c W(c) − W(0) 与 W'(0)，给出 bootstrap 置信区间
2. 配对比较不同 w_L 下的 dip（同 seed 配对，消除抽样噪声）
3. 多重均衡检验：5 个初值 × 若干 c，终态 spread
4. 稳健性：两种 c 的作用口径、a≥0 修正、η 与 θ 的变化
"""
import os
import numpy as np
import pandas as pd
from amodel import build, evaluate, curve

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
CGRID = np.linspace(0, 1, 51)
NSEED = 40
RNG = np.random.default_rng(20261020)

W_BASE = np.array([0.03, 0.15, 0.82])
W_CN906 = np.array([0.017, 0.078, 0.906])
W_CN943 = np.array([0.017, 0.041, 0.943])


def per_seed(Wmat):
    """逐 seed 的 dip 与 c_at_min。"""
    i = np.argmin(Wmat, axis=1)
    dip = Wmat[np.arange(len(Wmat)), i] - Wmat[:, 0]
    return dip, CGRID[i], Wmat[:, 0], Wmat[:, -1]


def boot_ci(x, n=5000):
    bs = RNG.choice(x, size=(n, len(x)), replace=True).mean(1)
    return float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def report(tag, dip, cmin, W0, W1):
    lo, hi = boot_ci(dip)
    print(f'  {tag:22s} dip = {dip.mean():+.4f}  [{lo:+.4f}, {hi:+.4f}]  '
          f'c_min={cmin.mean():.2f}  W0={W0.mean():.4f} W1={W1.mean():.4f}  '
          f'占比={dip.mean()/W0.mean()*100:+.1f}%  '
          f'{"显著<0" if hi < 0 else "不显著"}')
    return {'tag': tag, 'dip': dip.mean(), 'dip_lo': lo, 'dip_hi': hi,
            'c_min': cmin.mean(), 'W0': W0.mean(), 'W1': W1.mean(),
            'dip_pct': dip.mean() / W0.mean(), 'n_seed': len(dip)}


rows = []

print('=== 1. 主口径（mode=gamma，无自由参数）===')
print('-- 逐 seed 的 dip 与置信区间 --')
store = {}
for tag, sh in [('FARSYS baseline', W_BASE), ('China w_L=0.906', W_CN906),
                ('China w_L=0.943', W_CN943)]:
    Wm, _ = curve(shares=sh, seeds=range(NSEED), cgrid=CGRID, mode='gamma')
    store[tag] = Wm
    d, cm, z, o = per_seed(Wm)
    rows.append(report(tag, d, cm, z, o))

print('\n-- 配对差（同 seed 相减，消除抽样噪声）--')
d_base, _, _, _ = per_seed(store['FARSYS baseline'])
d_cn, _, _, _ = per_seed(store['China w_L=0.906'])
diff = d_cn - d_base
lo, hi = boot_ci(diff)
print(f'  dip(China .906) − dip(baseline) = {diff.mean():+.5f}  '
      f'[{lo:+.5f}, {hi:+.5f}]  {"显著" if (lo > 0 or hi < 0) else "不显著"}')

print('\n-- W\'(0) 的符号（前向差分，h=0.02）--')
for tag, Wm in store.items():
    slope = (Wm[:, 1] - Wm[:, 0]) / (CGRID[1] - CGRID[0])
    print(f'  {tag:22s} W\'(0) = {slope.mean():+.4f} ± {slope.std(ddof=1):.4f}  '
          f'负值比例 {int((slope < 0).sum())}/{len(slope)}')

print('\n=== 2. 多重均衡检验（7 个初值 × c∈{0,.1,.2,.4,.7,1}）===')
import amodel as AM
RHO0S = ([0.10, 0.02, 0.00], [0.00, 0.00, 0.00], [1.00, 1.00, 1.00],
         [0.60, 0.30, 0.10], [0.05, 0.90, 0.50], [0.95, 0.05, 0.95],
         [0.02, 0.60, 0.02])
f, st = build(42, W_CN906)
mD = st['mean_D']
pool_st = {'mean_I': st['mean_I'], 'mean_D': mD, 'omega': np.exp(-2.0 * mD)}


def _pool_fn(r, Ibar):
    return AM.pool(pool_st, r, W_CN906, 2.0, Ibar)


for c in (0.0, 0.1, 0.2, 0.4, 0.7, 1.0):
    outs = []
    for rho0 in RHO0S:
        def _prem(S, d, _g=0.45 * (1 - c)):
            return AM.premiums(f, S, d, gamma=_g, lam=0.30)
        rho, S, d, V = AM.solve_flexible(f, _pool_fn, _prem, rho0=rho0)
        outs.append(float(W_CN906 @ rho))
    print(f'  c={c:.1f}  T100 跨初值 = {np.round(outs,4)}  spread={max(outs)-min(outs):.4f}')

print('\n=== 3. 稳健性 ===')
Wm, _ = curve(shares=W_CN906, seeds=range(16), cgrid=CGRID, mode='distance')
d, cm, z, o = per_seed(Wm)
rows.append(report('distance mode eta=2.5', d, cm, z, o))
for eta in (1.0, 4.0):
    Wm, _ = curve(shares=W_CN906, seeds=range(12), cgrid=CGRID,
                  mode='distance', eta=eta)
    d, cm, z, o = per_seed(Wm)
    rows.append(report(f'distance mode eta={eta}', d, cm, z, o))
Wm, _ = curve(shares=W_CN906, seeds=range(16), cgrid=CGRID, mode='gamma',
              floor_a=True)
d, cm, z, o = per_seed(Wm)
rows.append(report('gamma + a>=0 floor', d, cm, z, o))
for lam in (0.15, 0.5):
    Wm, _ = curve(shares=W_CN906, seeds=range(12), cgrid=CGRID, mode='gamma',
                  lam=lam)
    d, cm, z, o = per_seed(Wm)
    rows.append(report(f'gamma lam={lam}', d, cm, z, o))

d = pd.DataFrame(rows)
d.to_csv(os.path.join(OUT, 'A5_significance.csv'), index=False)
print('\nsaved A5_significance.csv')
