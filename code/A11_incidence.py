"""
A11_incidence.py — 洼地的成本落在谁头上，终期的收益又落在谁头上。

动机
----
§5.3/§4.5 会发现一个不对称：能压浅洼地的顺序（精英先）不是使 NPV 最大的顺序
（长尾先）。要解释为什么政治上总会选错，需要知道**谁在什么时候受损**。

对一个类型 φ 定义
    W_φ(c) = λβ S_φ(c) + E_φ[(V_φ(c) − F)^+]
（不再乘 n_φ，即"该类型单个企业的福利"），以及
    早期损失 = W_φ(0.2) − W_φ(0)
    终期收益 = W_φ(1) − W_φ(0)
并报规模加权后的行业份额贡献 n_φ·ΔW_φ，以便和总 W 对上。

输出：A11_incidence.csv
"""
import os
import sys
import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
import amodel  # noqa: E402
from amodel import build, pool, premiums, BASELINE_SHARES  # noqa: E402

SH = np.array([0.016511867905056758, 0.07762871230363488, 0.9058594197913084])
SEEDS = range(40)
GAM, LAM = 0.45, 0.30
LAB = ['H', 'M', 'L']


def Wphi(firms, S, V, lam=LAM):
    types, F = firms['types'], firms['F']
    out = np.zeros(3)
    for t in range(3):
        m = types == t
        if m.any():
            out[t] = lam * amodel.BETA * S[t] + np.mean(np.maximum(V[m] - F[m], 0.0))
    return out


rows = []
acc = {c: [] for c in (0.0, 0.2, 1.0)}
for s in SEEDS:
    f, st = build(amodel.RANDOM_SEED + s, SH)
    for c in (0.0, 0.2, 1.0):
        rho, S, d, V = amodel.solve(f, st, SH, c=c, gamma=GAM, lam=LAM)
        acc[c].append((Wphi(f, S, V), rho.copy(), S.copy()))

for t in range(3):
    w0 = np.mean([a[0][t] for a in acc[0.0]])
    w2 = np.mean([a[0][t] for a in acc[0.2]])
    w1 = np.mean([a[0][t] for a in acc[1.0]])
    r0 = np.mean([a[1][t] for a in acc[0.0]])
    r1 = np.mean([a[1][t] for a in acc[1.0]])
    s0 = np.mean([a[2][t] for a in acc[0.0]])
    s1 = np.mean([a[2][t] for a in acc[1.0]])
    rows.append({'type': LAB[t], 'share': SH[t], 'W0': w0, 'W_c02': w2, 'W1': w1,
                 'early_loss': w2 - w0, 'terminal_gain': w1 - w0,
                 'weighted_early': SH[t] * (w2 - w0),
                 'weighted_terminal': SH[t] * (w1 - w0),
                 'rho0': r0, 'rho1': r1, 'S0': s0, 'S1': s1})

df = pd.DataFrame(rows)
df.loc[len(df)] = {'type': 'TOTAL', 'share': 1.0,
                   'W0': df['W0'].mul(df['share']).sum(),
                   'W_c02': df['W_c02'].mul(df['share']).sum(),
                   'W1': df['W1'].mul(df['share']).sum(),
                   'early_loss': df['weighted_early'].sum(),
                   'terminal_gain': df['weighted_terminal'].sum(),
                   'weighted_early': df['weighted_early'].sum(),
                   'weighted_terminal': df['weighted_terminal'].sum()}
df.to_csv(os.path.join(OUT, 'A11_incidence.csv'), index=False)

pd.set_option('display.width', 200)
print(df[['type', 'share', 'W0', 'early_loss', 'terminal_gain',
          'weighted_early', 'weighted_terminal', 'rho0', 'rho1',
          'S0', 'S1']].round(4).to_string(index=False))
