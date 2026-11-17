"""
A9_instruments.py — 工具比较（同一预算口径）与过渡桥的财政成本。

回答两个审稿人一定会问的问题
--------------------------
Q1 「既然兼容性投资这么好，为什么不先发补贴、先买时间？」
   做法：把每件工具都按**同一笔钱**（每企业 κ = 0.0391 百万元）来配，
   同时报三个口径：
     terminal  ΔW(1)            —— 期末状态（本文主结果的口径）
     path5     5 年 NPV 比值     —— 政策评估实际会用的窗口
     b/c       terminal ΔW ÷ 财政成本
   若排序在三个口径间翻转，那本身就是结论：仪器优劣取决于评估窗口。

Q2 「洼地期企业是净损失方，政治上撑不过去。把它补平要多少钱？」
   做法：B(T) = Σ_{t=1..T} E[max(0, W(0) − W(t/T))]，单位 百万元/企业。
   与 κ 和 κ* 对比。注意这是**转移**，不进 W；它买的是"不中途叫停"。

福利口径（与正文一致，且对补贴做了必要修正）
--------------------------------------------
W = Σ_φ n_φ [λβ S_φ + E_φ( 1{F_eff < V_φ} · (V_φ − F_real) )]

- 无补贴时 F_eff = F_real，退化为 (V−F)^+，与 amodel.welfare 逐位一致。
- 有补贴时企业按 F_eff 决策、但**真实资源成本是 F_real**，被补贴诱发的
  边际采纳者 (V < F_real) 计负剩余。这是把转移与效率分开的标准做法，
  也是本表能看出"补贴只是转移"的原因。若沿用 (V−F_eff)^+，补贴会
  凭空产生福利，b/c 恒等于 1，表格失去意义。

输出：A9_curve.csv, A9_bridge.csv, A9_instruments.csv
"""
import os
import sys
import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
import amodel  # noqa: E402
from amodel import (build, pool, premiums, evaluate, BASELINE_SHARES)  # noqa: E402

SH = np.array([0.016511867905056758, 0.07762871230363488, 0.9058594197913084])
CG = np.linspace(0, 1, 51)
KAPPA = 0.039112
KSTAR = 0.098305   # 旧口径参考值；实际用 kstar = W(1) − W(0) 现算
R = 0.05
GAM, LAM = 0.45, 0.30


# ----------------------------------------------------------------------
# 福利（带"真实成本"口径）
# ----------------------------------------------------------------------
def welfare_ad(firms, S, V, F_eff, lam=LAM):
    """λβS + mean(1{F_eff<V}·(V − F_real))。"""
    types, F = firms['types'], firms['F']
    adopt = (F_eff < V)
    surv = np.where(adopt, V - F, 0.0)
    spill = lam * amodel.BETA * np.array([S[t] for t in types])
    return float(np.mean(spill + surv))


def solve_subsidy(firms, stats, w, s, c=0.0, gamma=GAM, lam=LAM):
    """补贴 s 下的均衡：企业按 F_eff = max(0.05F, F(1−s)) 决策。"""
    F_eff = np.maximum(0.05 * firms['F'], firms['F'] * (1 - s))
    g_eff = gamma * (1 - c)
    st = {'mean_I': stats['mean_I'], 'mean_D': stats['mean_D'],
          'omega': np.exp(-amodel.THETA * stats['mean_D'])}

    def pool_fn(r, Ibar):
        return pool(st, r, w, amodel.THETA, Ibar)

    def prem_fn(S, d):
        return premiums(firms, S, d, gamma=g_eff, lam=lam)

    rho, S, d, V = amodel.solve_flexible(firms, pool_fn, prem_fn, F_dec=F_eff)
    return rho, S, d, V, F_eff


def solve_gate(firms, stats, w, c=0.0, gate=(1, 1, 0), gamma=GAM, lam=LAM):
    """质量门槛：gate_φ=0 的类型可以采纳、但不进池。"""
    gate = np.asarray(gate, float)
    g_eff = gamma * (1 - c)
    st = {'mean_I': stats['mean_I'], 'mean_D': stats['mean_D'],
          'omega': np.exp(-amodel.THETA * stats['mean_D'])}

    def pool_fn(r, Ibar):
        return pool_gated(st, r, w, gate, Ibar)

    def prem_fn(S, d):
        return premiums(firms, S, d, gamma=g_eff, lam=lam)

    rho, S, d, V = amodel.solve_flexible(firms, pool_fn, prem_fn)
    return rho, S, d, V


def pool_gated(st, rho, w, gate, Ibar=None):
    mI = st['mean_I'] if Ibar is None else np.asarray(Ibar, float)
    mD = st['mean_D']
    om = np.exp(-amodel.THETA * mD)
    nin = np.asarray(w) * rho * gate
    S = np.zeros(3)
    d = np.zeros(3)
    for p in range(3):
        num = sum(nin[j] * mI[j] * om[p, j] for j in range(3))
        den = sum(nin[j] * om[p, j] for j in range(3))
        S[p] = num / den if den > 1e-12 else 0.0
        dn = sum(nin[j] * mD[p, j] for j in range(3))
        dd = sum(nin[j] for j in range(3))
        d[p] = dn / dd if dd > 1e-12 else 0.0
    return S, d


# ----------------------------------------------------------------------
def main():
    seeds = range(40)
    pops = [build(amodel.RANDOM_SEED + s, SH) for s in seeds]

    # 1) 基线路径（逐总体）
    cache = os.path.join(OUT, '_A9_W.npy')
    if os.path.exists(cache):
        W = np.load(cache)
    else:
        W = np.zeros((len(seeds), len(CG)))
        for i, (f, st) in enumerate(pops):
            for j, c in enumerate(CG):
                W[i, j] = evaluate(f, st, SH, c, gamma=GAM, lam=LAM)['W']
        np.save(cache, W)
    W0 = W[:, 0]
    m = W.mean(0)
    kstar = float(m[-1] - m[0])      # 盈亏平衡 κ*：一年期终端收益差（见正文 §3.7 口径）
    pd.DataFrame({'c': CG, 'W_mean': m, 'W_sd': W.std(0),
                  'W_p05': np.percentile(W, 5, 0),
                  'W_p95': np.percentile(W, 95, 0)}).to_csv(
        os.path.join(OUT, 'A9_curve.csv'), index=False)

    # 2) 过渡桥的财政成本：B(T) = Σ_t E[max(0, W0 − W(t/T))]
    rows = []
    for T in list(range(1, 12)):
        gap = np.zeros(len(seeds))
        for t in range(1, T + 1):
            c = min(1.0, t / T)
            Wt = np.array([np.interp(c, CG, W[i]) for i in range(len(seeds))])
            gap += np.maximum(0.0, W0 - Wt)
        B = gap.mean()
        rows.append({'T_years': T, 'bridge_cost': B,
                     'bridge_over_kappa': B / KAPPA,
                     'bridge_over_kstar': B / kstar,
                     'bridge_pv': float(np.mean(
                         [sum(max(0.0, W0[i] - np.interp(min(1, t / T), CG, W[i]))
                              / (1 + R) ** t for t in range(1, T + 1))
                          for i in range(len(seeds))]))})
    br = pd.DataFrame(rows)
    br.to_csv(os.path.join(OUT, 'A9_bridge.csv'), index=False)

    # 3) 工具比较：同一笔预算 κ
    base = [evaluate(f, st, SH, 0.0, gamma=GAM, lam=LAM) for f, st in pops]
    W0i = np.array([b['W'] for b in base])

    def pack(name, dW_term, dW_npv, cost, note):
        return {'instrument': name, 'cost': cost,
                'dW_terminal': dW_term, 'dW_mean_path': dW_npv,
                'bc_terminal': (dW_term / cost) if cost > 1e-12 else np.nan,
                'bc_path': (dW_npv / cost) if cost > 1e-12 else np.nan,
                'note': note}

    out = []
    # (a) 兼容性投资
    W1i = W[:, -1]
    npv = np.mean([sum((np.interp(min(1, t / 5), CG, W[i]) - KAPPA / 5
                        * (1 if t <= 5 else 0)) / (1 + R) ** t
                       for t in range(1, 6)) / sum(W0i[i] / (1 + R) ** t
                                                   for t in range(1, 6))
                   for i in range(len(seeds))])
    out.append(pack('compatibility investment (all at once)', (W1i - W0i).mean(),
                    (npv - 1) * W0i.mean(), KAPPA, 'κ per firm, one-off; 5-year phase-in'))

    # (b) 补贴 F：把 s 调到花掉同样的钱
    f0, st0 = pops[0]
    r0, S0, d0, V0, Fe0 = solve_subsidy(f0, st0, SH, 0.0)
    adopt0 = Fe0 < V0
    unit = float(np.mean(f0['F'][adopt0]))       # 每 1% 补贴的财政成本
    s_star = min(1.0, KAPPA / unit)
    sub_a, sub_b = [], []
    for i, (f, st) in enumerate(pops):
        Wb = evaluate(f, st, SH, 0.0, gamma=GAM, lam=LAM)['W']
        r, S, d, V, Fe = solve_subsidy(f, st, SH, s_star)
        # (a) 资源成本口径：真实成本仍是 F，转移不进 W
        sub_a.append(welfare_ad(f, S, V, Fe) - Wb)
        # (b) 朴素口径：只按企业实际支付的 F_eff 计剩余（把转移当成福利）
        sub_b.append(float(np.mean(LAM * amodel.BETA
                                   * np.array([S[t] for t in f['types']])
                                   + np.maximum(V - Fe, 0.0))) - Wb)
    out.append(pack(f'adoption subsidy s={s_star:.2f}', np.mean(sub_b), np.mean(sub_b),
                    s_star * unit,
                    'convention (b) transfer counted as welfare'))
    out.append(pack(f'adoption subsidy s={s_star:.2f}, resource-cost', np.mean(sub_a),
                    np.mean(sub_a), s_star * unit,
                    'convention (a) real cost F, transfer excluded'))

    # (c) 质量门槛（零财政成本）
    gate = []
    for f, st in pops:
        Wb = evaluate(f, st, SH, 0.0, gamma=GAM, lam=LAM)['W']
        r, S, d, V = solve_gate(f, st, SH)
        gate.append(welfare_ad(f, S, V, f['F']) - Wb)
    out.append(pack('quality floor (H,M only in pool)', np.mean(gate),
                    np.mean(gate), 0.0, 'regulatory, no budget line'))

    # (d) 兼容性投资 + 质量门槛
    cg = []
    for f, st in pops:
        Wb = evaluate(f, st, SH, 0.0, gamma=GAM, lam=LAM)['W']
        r, S, d, V = solve_gate(f, st, SH, c=1.0)
        cg.append(welfare_ad(f, S, V, f['F']) - Wb)
    out.append(pack('compatibility + floor', np.mean(cg), np.mean(cg), KAPPA,
                    'terminal only; path not additive'))

    inst = pd.DataFrame(out)
    inst.to_csv(os.path.join(OUT, 'A9_instruments.csv'), index=False)

    print('--- baseline path ---')
    print(f'W(0) = {m[0]:.5f}   W(0.36) = {m[18]:.5f}   W(1) = {m[-1]:.5f}')
    print(f'trough  = {m.min() - m[0]:.5f} @ c = {CG[int(np.argmin(m))]:.2f}')
    print(f'kappa   = {KAPPA:.4f}   kappa* = {kstar:.4f}')
    print('--- bridge ---')
    print(br[['T_years', 'bridge_cost', 'bridge_over_kappa']].head(6).to_string(index=False))
    print('--- instruments ---')
    print(inst[['instrument', 'cost', 'dW_terminal', 'bc_terminal']].to_string(index=False))


if __name__ == '__main__':
    main()
