"""A16_size.py — 总体规模敏感性：洼地深度对 N（每个总体的企业数）是否敏感。

正文 §3.6 有一句"N = 500 与 N = 2,000 时深度变化很小（未列表）"，
这里把它落成可复现的表：同一批种子、同一网格，只改 N。

输出：A16_size.csv（n_pop, mean_dip_pct, sd_dip_pct, min, max）
"""
import os
import sys

import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
import amodel as A  # noqa: E402

W_CN = np.array([0.017, 0.078, 0.906])
CGRID = np.linspace(0, 1, 41)
NPOP = 16

rows = []
for n in (500, 1000, 2000):
    dips = []
    for s in range(NPOP):
        f, st = A.build(A.RANDOM_SEED + s, W_CN, n=n)
        v = np.array([A.evaluate(f, st, W_CN, c, gamma=0.45, lam=0.30)['W']
                      for c in CGRID])
        dips.append((v.min() - v[0]) / v[0] * 100)
    dips = np.array(dips)
    rows.append({'n_firms': n, 'mean_dip_pct': dips.mean(),
                 'sd_dip_pct': dips.std(ddof=1), 'min': dips.min(),
                 'max': dips.max()})
    print(f'N={n:5d}  mean={dips.mean():+6.2f}%  sd={dips.std(ddof=1):5.2f}',
          flush=True)

pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A16_size.csv'), index=False)
