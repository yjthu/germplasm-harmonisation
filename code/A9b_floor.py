"""
A9b_floor.py — 质量门槛的机制分解（§4.4 末段引用的每一个数）。

正文说门槛把 S_L 从 0.45 抬到 0.57、S_H 从 0.48 抬到 0.58，采纳率从
80 / 53 / 4.2% 变成 94 / 84 / 16%，ΔW = +0.028。这些是**40 个总体的均值**，
不是某个种子的值；本脚本把它们连同每个总体的分布一起落盘，便于核对。

三个状态
--------
base   c = 0，无门槛（= 正文的 W(0) 口径，取 amodel.evaluate）
gate   c = 0，只有 H 与 M 进池（零财政成本的监管工具）
full   c = 1，无门槛（对照：期末状态）

为什么门槛能抬高 S_L 却不是免费的
--------------------------------
门槛不改变谁可以采纳，只改变谁的数据进池。低研发企业仍可采纳、仍付成本，
但它的数据不再进入池子——所以 H/M 的池质量上升、溢价上升，而 L 从池中
获得的溢出 λβS_L 也随之变化。代价体现在 §4.4 的两条 caveat：门槛不给
覆盖定价（进不来的人得不到补偿），且非贡献者与贡献者同权（S_L 仍进入
它的溢出项）。这两条决定了 0.028 是上界而不是估计。

输出：A9b_floor.csv
"""
import os
import sys
import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
import amodel  # noqa: E402
import A9_instruments as A9  # noqa: E402
from amodel import build, evaluate  # noqa: E402

SH = np.array([0.016511867905056758, 0.07762871230363488, 0.9058594197913084])
GATE = (1, 1, 0)
NPOP = 40


def main():
    rows = []
    for s in range(NPOP):
        f, st = build(amodel.RANDOM_SEED + s, SH)
        W0 = evaluate(f, st, SH, 0.0, gamma=A9.GAM, lam=A9.LAM)['W']
        r0, S0, d0, V0 = A9.solve_gate(f, st, SH, c=0.0, gate=(1, 1, 1))
        r1, S1, d1, V1 = A9.solve_gate(f, st, SH, c=0.0, gate=GATE)
        W1 = A9.welfare_ad(f, S1, V1, f['F'])
        W2 = evaluate(f, st, SH, 1.0, gamma=A9.GAM, lam=A9.LAM)['W']
        rows.append({
            'pop': s,
            'S_H_base': S0[0], 'S_M_base': S0[1], 'S_L_base': S0[2],
            'S_H_gate': S1[0], 'S_M_gate': S1[1], 'S_L_gate': S1[2],
            'rho_H_base': r0[0], 'rho_M_base': r0[1], 'rho_L_base': r0[2],
            'rho_H_gate': r1[0], 'rho_M_gate': r1[1], 'rho_L_gate': r1[2],
            'W0': W0, 'W_gate': W1, 'W_full': W2,
            'dW_gate': W1 - W0,
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'A9b_floor.csv'), index=False)

    m = df.mean(numeric_only=True)
    print('--- 40-population means ---')
    print(f'S_H  {m.S_H_base:.4f} -> {m.S_H_gate:.4f}')
    print(f'S_M  {m.S_M_base:.4f} -> {m.S_M_gate:.4f}')
    print(f'S_L  {m.S_L_base:.4f} -> {m.S_L_gate:.4f}')
    print(f'rho  H {m.rho_H_base * 100:.1f}% -> {m.rho_H_gate * 100:.1f}%')
    print(f'     M {m.rho_M_base * 100:.1f}% -> {m.rho_M_gate * 100:.1f}%')
    print(f'     L {m.rho_L_base * 100:.1f}% -> {m.rho_L_gate * 100:.1f}%')
    print(f'dW_gate = {m.dW_gate:+.4f}   sd = {df.dW_gate.std():.4f}   '
          f'(trough = -0.0106, ratio = {m.dW_gate / -0.0106:.1f}x)')


if __name__ == '__main__':
    main()
