"""
A7_financing.py — 过渡长度的代价：把"分几年做完"变成一个可计算的融资问题。

设定：c 是已消除的错配份额；线性爬坡 c(t) = min(1, t/T) 表示用 T 年完成。
成本 κ 在 T 年内均摊。社会每年获得流量福利 W(c(t))。折现率 r。

输出
  1. NPV(T) 对 T 的曲线，与"什么都不做"的 NPV 比较 → 临界过渡长度 T*
  2. 不同 κ 基准与折现率下的 T*
  3. 与"五年均摊"相比，压缩工期带来的 NPV 增幅
"""
import os
import numpy as np
import pandas as pd
from amodel import build, solve, welfare

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
W_CN = np.array([0.017, 0.078, 0.906])
BETA, THETA = 0.5, 2.0
CGRID = np.linspace(0, 1, 51)
_C = {}


def pop(s):
    if s not in _C:
        _C[s] = build(s, W_CN)
    return _C[s]


def curve(nseed=12, gamma=0.45, lam=0.30):
    out = []
    for c in CGRID:
        vals = []
        for s in range(nseed):
            f, st = pop(s)
            rho, S, d, V = solve(f, st, W_CN, c=c, gamma=gamma, lam=lam,
                                 theta=THETA)
            vals.append(welfare(f, V, S, d, gamma=gamma, lam=lam, c=c))
        out.append(np.mean(vals))
    return np.array(out)


print('=== 0. 基线曲线 ===')
W = curve()
np.savetxt(os.path.join(OUT, 'A7_curve.csv'),
           np.column_stack([CGRID, W]), delimiter=',',
           header='c,W', comments='')
print(f'  W(0)={W[0]:.4f}  W(1)={W[-1]:.4f}  κ*=W(1)-W(0)={W[-1]-W[0]:.4f}')
print(f'  局部极小 W({CGRID[np.argmin(W)]:.2f})={W.min():.4f}')


HORIZON = 20      # 所有 T 用同一个评估期，否则长工期会因为多算几年收益而显得更好


def npv(T, kappa, r, horizon=HORIZON):
    """线性爬坡 T 年、成本 T 年内均摊的 NPV（年度末计，评估期固定）。"""
    v = 0.0
    for t in range(1, horizon + 1):
        c = min(1.0, t / T)
        w = np.interp(c, CGRID, W)
        v += (w - kappa / T * (1 if t <= T else 0)) / (1 + r) ** t
    return v


def annuity(r, n=HORIZON):
    return sum(1 / (1 + r) ** t for t in range(1, n + 1))


print('\n=== 1. NPV 对过渡长度 T 的响应 ===')
KAPPA_HI, KAPPA_LO = 0.0391, 0.00053
rows = []
for kappa in (KAPPA_HI, KAPPA_LO):
    for r in (0.0, 0.03, 0.05, 0.10):
        base = sum(W[0] / (1 + r) ** t for t in range(1, HORIZON + 1))
        best = max(npv(T, kappa, r) for T in (1, 2, 3, 4, 5, 6, 8, 10, 15, 20))
        crit = np.nan
        for T in range(1, HORIZON + 1):
            if npv(T, kappa, r) < base:
                crit = T
                break
        rows.append({'kappa': kappa, 'r': r, 'NPV_do_nothing': base,
                     'NPV_T1': npv(1, kappa, r), 'NPV_T5': npv(5, kappa, r),
                     'NPV_best': best, 'T_critical': crit})
res = pd.DataFrame(rows)
print(res.round(4).to_string(index=False))

print('\n=== 2. 关键读数（κ 取最保守的自顶向下基准，r=5%）===')
kappa, r = KAPPA_HI, 0.05
base = sum(W[0] / (1 + r) ** t for t in range(1, HORIZON + 1))
print(f'  什么都不做：NPV = {base:.4f}（{HORIZON} 年，r={r:.0%}）')
for T in (1, 2, 3, 5, 6, 8, 10, 15, 20):
    v = npv(T, kappa, r)
    print(f'  T={T:2d} 年完成：NPV = {v:.4f}  '
          f'（相对不做事 {(v/base-1)*100:+.1f}%）')

print('\n=== 3. 压缩工期的价值（相对 T=5，评估期 20 年、r=5%）===')
v5 = npv(5, kappa, r)
for T in (1, 2, 3, 4):
    v = npv(T, kappa, r)
    print(f'  T={T} vs T=5：NPV {v:.4f} vs {v5:.4f}，多出 {v-v5:+.4f}'
          f'（= 全成本的 {(v-v5)/kappa:.1f} 倍，= 不做事基线 NPV 的 {(v-v5)/base*100:+.0f}%）')

print('\n=== 3b. 政治周期约束：短评估期下长工期的破产点 ===')
print('  政府按 5 年（一届）或 10 年（一个规划期）评估；括号内为相对"不做事"的百分比')
tab = []
for hz in (5, 10, 20):
    base_h = sum(W[0] / (1 + r) ** t for t in range(1, hz + 1))
    row = {'horizon': hz}
    for T in (1, 3, 5, 8, 10, 15, 20):
        row[f'T{T}'] = npv(T, kappa, r, horizon=hz) / base_h
    tab.append(row)
tb = pd.DataFrame(tab)
print(tb.round(3).to_string(index=False))
for hz in (5, 10):
    bad = [T for T in range(1, 21)
           if npv(T, kappa, r, horizon=hz) <
           sum(W[0] / (1 + r) ** t for t in range(1, hz + 1))]
    print(f'  评估期 {hz} 年：工期 T ≥ {min(bad) if bad else "—"} 年时 NPV 低于不做事')

print('\n=== 4. 静态投资回报（单期口径，对照 A4）===')
print(f'  κ* = {W[-1]-W[0]:.4f} M RMB/企业；κ_hi = {kappa:.4f} → '
      f'静态 B/C = {(W[-1]-W[0])/kappa:.1f}')
print(f'  NPV 口径 {HORIZON} 年 B/C = {(npv(1,kappa,r)/base):.1f}（T=1）')

res.to_csv(os.path.join(OUT, 'A7_financing.csv'), index=False)
print('\nsaved A7_*.csv')
