"""
A8_wL_full.py — w_L 全区间 0.70–1.00，每点 40 个总体，作为 Fig 1b 的唯一数据源。

为什么要重跑：粗网格（24 总体）在 0.96 之后露出"驼峰"，而 0.98 那一点与 24 总体的
旧值差 3%，说明低端与高端混用两套 seed 会在图上留下折点。这里统一成 40 总体。

网格：0.70–0.94 以 0.02 步长（含四个标定点），0.95–1.00 加密到 0.01 步长——
峰值在 0.96 附近、到 1.00 归零的那一段必须靠细网格才能定位，正文引用的
"0.96 处最深、0.99 处 −0.7%、1.00 处归零"就落在这一段上。
高/中研发企业按 1:5 拆分（w_L=0.82 时回到 FARSYS 的 0.03/0.15/0.82）。
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from amodel import build, solve, welfare, RANDOM_SEED  # noqa: E402

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
CGRID = np.linspace(0, 1, 41)
GRID = np.concatenate([np.round(np.arange(0.70, 0.941, 0.02), 3),
                    np.round(np.arange(0.95, 1.001, 0.01), 3)])


def main(nseed=40):
    rows = []
    for wl in GRID:
        rest = 1.0 - wl
        w = np.array([rest / 6.0, 5.0 * rest / 6.0, wl])
        w = w / w.sum()
        for s in range(nseed):
            f, st = build(RANDOM_SEED + s, w)
            W = []
            for c in CGRID:
                rho, S, d, V = solve(f, st, w, c=c)
                W.append(welfare(f, V, S, d, c=c))
            W = np.array(W)
            i = int(np.argmin(W))
            rows.append({'w_L': float(wl), 'seed': s, 'W0': W[0], 'W1': W[-1],
                         'dip': W[i] - W[0], 'c_min': CGRID[i],
                         'dip_pct': (W[i] - W[0]) / W[0],
                         'n_H': int((f['types'] == 0).sum())})
        sub = [r for r in rows if r['w_L'] == wl]
        d = np.array([r['dip'] for r in sub])
        bs = np.random.default_rng(7).choice(d, size=(4000, len(d)), replace=True).mean(1)
        print('  w_L=%.2f  n_H=%3d  dip=%+.5f  [%+.5f, %+.5f]  c_min=%.2f'
              % (wl, sub[0]['n_H'], d.mean(),
                 np.percentile(bs, 2.5), np.percentile(bs, 97.5),
                 np.mean([r['c_min'] for r in sub])))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'A8_wL_full.csv'), index=False)


if __name__ == '__main__':
    print('=== w_L full sweep, 40 populations ===')
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 40)
    print('done')
