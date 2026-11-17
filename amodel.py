"""
amodel.py — Article A 的分析内核。

与 data-silo-trap/model 的区别（这是本文相对前作的方法学增量之一）：
  1. 池权重 w 显式传入，不读模块级常量。前作的 shared_pool_and_centroid
     固定用 config.FIRM_TYPE_SHARES 做分母，所以换 w_L 时只有企业抽样变了、
     池的加权没变 —— 跨国比较因此被系统性压缩。
  2. 兼容性投资 c 进入两个通道，而不是只缩距离：
       距离通道   D_ij(c) = D_ij · exp(−η c)
       池权重通道 ω_ij(c) = exp(−θ D_ij(c))
     后者才是"距离压缩会稀释池质量"的来源，也是本文明 dip 的第二条通道。
  3. 福利函数写成期权的形式，便于解析：
       W(c) = Σ_t n_t [ λβ S_t + E_t (V_t − F)^+ ]
     其中 V = αI + (1−λ)βS − γd，采纳当且仅当 F < V。
  4. 显式支持 a ≥ 0（准确率非负）的修正口径。

数值上与 published 基线对齐：默认份额下 T100 应复现 0.170（run_all 的期望值）。
"""
import os
import sys
import copy
import numpy as np

# 依赖解析：优先使用本目录下随包归档的 model/（自洽的代码包），
# 否则回退到同级目录 data-silo-trap/model（原始开发树）。
_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = _HERE if os.path.isdir(os.path.join(_HERE, 'model')) else os.path.join(
    os.path.dirname(_HERE), 'data-silo-trap')
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import model.accuracy as ACC           # noqa: E402
from model.config import (ALPHA, BETA, GAMMA, THETA, LAMBDA, DELTA,
                          RANDOM_SEED, RHO_H0, RHO_M0, RHO_L0)  # noqa: E402
from model.firm_generator import generate_firms   # noqa: E402
from model.distance import generate_distance_matrix  # noqa: E402
from model.dynamics import solve_dynamics          # noqa: E402

BASELINE_SHARES = np.array([0.03, 0.15, 0.82])

# ---- 标定用常数（见 A4_calibration.py 的出处表） ----
CNY_PER_USD = 7.2
N_FIRMS_CN = 8721          # 2023 年中国种子企业数（农业农村部口径）


# ----------------------------------------------------------------------
# 池与溢价（份额显式）
# ----------------------------------------------------------------------
def pool(stats, rho, w, theta=THETA, Ibar=None):
    """S_φ 与 d_φ，权重 w 由调用方给出。

    Ibar 是进入池的**数据质量**向量；缺省取统计量里的类型总体均值，
    这正是旧口径（每种类型由其均值企业代表）。传入采纳者的条件均值
    Ī_ψ = E[I_i | a_i = 1, φ_i = ψ] 即 Shan 意见 1 的乙方案。
    """
    mI = stats['mean_I'] if Ibar is None else np.asarray(Ibar, dtype=float)
    mD = stats['mean_D']
    om = np.exp(-theta * mD)
    rho = np.asarray(rho, dtype=float)
    S = np.zeros(3)
    d = np.zeros(3)
    for p in range(3):
        num = sum(w[j] * rho[j] * om[p, j] for j in range(3))
        den = sum(w[j] * rho[j] for j in range(3))
        S[p] = (sum(w[j] * rho[j] * mI[j] * om[p, j] for j in range(3)) / num
                if num > 1e-12 else 0.0)
        d[p] = (sum(w[j] * rho[j] * mD[p, j] for j in range(3)) / den
                if den > 1e-12 else 0.0)
    return S, d


def premiums(firms, S, d, gamma=GAMMA, lam=LAMBDA, alpha=ALPHA, beta=BETA,
             delta=DELTA):
    types, I = firms['types'], firms['I']
    V = np.zeros(firms['n_firms'])
    for t in range(3):
        m = types == t
        if m.any():
            V[m] = delta * (alpha * I[m] + (1 - lam) * beta * S[t] - gamma * d[t])
    return V


def adopter_means(firms, V):
    """Ī_ψ = 类型 ψ 内部**采纳者**的数据质量均值（无人采纳时回落到总体均值）。"""
    types, I, F = firms['types'], firms['I'], firms['F']
    adopt = F < V
    out = np.zeros(3)
    for t in range(3):
        m = (types == t) & adopt
        out[t] = I[m].mean() if m.any() else I[types == t].mean()
    return out


def solve(firms, stats, w, gamma=GAMMA, lam=LAMBDA, theta=THETA, c=0.0,
          eta=2.5, mode='gamma', pool_mode='conditional'):
    """在投资水平 c 下求最佳反应不动点。返回 (rho, S, d, V)。

    mode='gamma'    : 投资直接削减错配罚，γ_eff = γ(1−c)，距离不变。无自由参数，
                      作为主口径（c 的含义就是"已消除的错配份额"）。
    mode='distance' : 投资压缩有效遗传距离，D_eff = D·exp(−ηc)，同时改变池权重 ω。
                      作为稳健性口径（生物学的种质趋同叙事），η 为自由参数。

    pool_mode='conditional' : 池质量取采纳者的条件均值 Ī_ψ（默认，Shan 意见 1 的乙方案）。
                              采纳会反过来改变 Ī_ψ，故与 ρ 联立求解。
    pool_mode='type-mean'   : 池质量取类型总体均值（旧口径，作 SI 对照）。
    """
    if mode == 'distance':
        mD = stats['mean_D'] * np.exp(-eta * c)
        g_eff = gamma
    else:
        mD = stats['mean_D']
        g_eff = gamma * (1.0 - c)
    st = {'mean_I': stats['mean_I'], 'mean_D': mD,
          'omega': np.exp(-theta * mD)}
    if pool_mode == 'type-mean':
        old = ACC.FIRM_TYPE_SHARES
        ACC.FIRM_TYPE_SHARES = np.asarray(w, dtype=float)
        try:
            sol = solve_dynamics(firms, st, gamma=g_eff, lambda_=lam, theta=theta)
        finally:
            ACC.FIRM_TYPE_SHARES = old
        rho = sol.y[:, -1]
        S, d = pool(st, rho, w, theta)
        V = premiums(firms, S, d, gamma=g_eff, lam=lam)
        return rho, S, d, V
    return _solve_conditional(firms, st, w, g_eff, lam, theta)


def _solve_conditional(firms, st, w, g_eff, lam, theta,
                       k=0.20, max_iter=2000, tol=2e-3, patience=4):
    """池质量与采纳集合的联立不动点。

    S 依赖采纳者的条件均值，采纳又依赖 S，故用阻尼迭代：
        S, d = pool(ρ, Ī)  →  V  →  采纳集合  →  (ρ', Ī')  →  S', d'
    有限企业下采纳集合是离散的，恰好落在采纳边界上的企业会来回翻转，
    逐值收敛到机器精度既不可能也无意义（翻转一条企业只改变 ρ 约 1/n）。
    因此判据是"残差连续若干步停在单企业量级"，随后投影到与该采纳集合
    严格一致的状态。
    """
    rho = np.array([RHO_H0, RHO_M0, RHO_L0], dtype=float)
    wv = np.asarray(w, dtype=float)

    def pool_fn(r, Ibar):
        return pool(st, r, wv, theta, Ibar)

    def prem_fn(S, d):
        return premiums(firms, S, d, gamma=g_eff, lam=lam)

    return solve_flexible(firms, pool_fn, prem_fn, rho0=rho,
                          k=k, max_iter=max_iter, tol=tol, patience=patience)


def solve_flexible(firms, pool_fn, prem_fn, rho0=None, F_dec=None,
                   k=0.20, max_iter=2000, tol=2e-3, patience=4):
    """三类型模型上的通用联立不动点。

    pool_fn(rho, Ibar) -> (S, d)；Ibar=None 时该函数应回落到类型总体均值。
    prem_fn(S, d)      -> V。
    F_dec 为**决策**用的采纳成本（补贴或门槛场景下可与 firms['F'] 不同）。
    """
    types, I = firms['types'], firms['I']
    F = firms['F'] if F_dec is None else np.asarray(F_dec, dtype=float)
    mean_I = np.array([I[types == t].mean() if (types == t).any() else 0.0
                       for t in range(3)])
    rho = np.array([RHO_H0, RHO_M0, RHO_L0] if rho0 is None else rho0, dtype=float)
    Ibar = mean_I.copy()
    S, d = pool_fn(rho, None)
    hold = 0
    for _ in range(max_iter):
        V = prem_fn(S, d)
        adopt = F < V
        rho_s = np.array([adopt[types == t].mean() if (types == t).any() else 0.0
                          for t in range(3)])
        Ibar_s = np.array([I[(types == t) & adopt].mean()
                           if ((types == t) & adopt).any() else mean_I[t]
                           for t in range(3)])
        S_s, d_s = pool_fn(rho_s, Ibar_s)
        gap = max(np.max(np.abs(rho_s - rho)), np.max(np.abs(Ibar_s - Ibar)),
                  np.max(np.abs(S_s - S)))
        hold = hold + 1 if gap < tol else 0
        if hold >= patience:
            break
        rho = np.clip(rho + k * (rho_s - rho), 0.0, 1.0)
        Ibar = Ibar + k * (Ibar_s - Ibar)
        S = S + k * (S_s - S)
        d = d + k * (d_s - d)
    # 投影：以实际采纳集合为准重算 S 与 d，使返回的四元组严格自洽
    V = prem_fn(S, d)
    adopt = F < V
    rho_p = np.array([adopt[types == t].mean() if (types == t).any() else 0.0
                      for t in range(3)])
    Ibar_p = np.array([I[(types == t) & adopt].mean()
                       if ((types == t) & adopt).any() else mean_I[t]
                       for t in range(3)])
    S, d = pool_fn(rho_p, Ibar_p)
    V = prem_fn(S, d)
    return rho_p, S, d, V


def welfare(firms, V, S, d, gamma=GAMMA, lam=LAMBDA, alpha=ALPHA, beta=BETA,
            floor_a=False, c=0.0, mode='gamma'):
    """W = λβ S_i + (V_i − F_i)^+ 的样本均值；floor_a 打开 a≥0 修正。"""
    types, I, F = firms['types'], firms['I'], firms['F']
    g_eff = gamma * (1.0 - c) if mode == 'gamma' else gamma
    a = alpha * I + beta * np.array([S[t] for t in types]) \
        - g_eff * np.array([d[t] for t in types])
    if floor_a:
        a = np.maximum(a, 0.0)
    Vf = a - lam * beta * np.array([S[t] for t in types])
    spill = lam * beta * np.array([S[t] for t in types])
    return float(np.mean(spill + np.maximum(Vf - F, 0.0)))


def evaluate(firms, stats, w, c, **kw):
    kw = dict(kw)
    floor_a = kw.pop('floor_a', False)
    mode = kw.get('mode', 'gamma')
    rho, S, d, V = solve(firms, stats, w, c=c, **kw)
    W = welfare(firms, V, S, d, floor_a=floor_a, c=c, mode=mode,
                gamma=kw.get('gamma', GAMMA), lam=kw.get('lam', LAMBDA))
    return {'W': W, 'T100': float(np.dot(np.asarray(w), rho)),
            'rho': rho, 'S': S, 'd': d}


def build(seed, shares=None, n=1000):
    sh = BASELINE_SHARES if shares is None else np.asarray(shares, float)
    sh = sh / sh.sum()          # 允许标定值直接写成小数（四舍五入后不严格为 1）
    f = generate_firms(n, shares=sh, seed=seed)
    D, _ = generate_distance_matrix(f, seed=seed)
    mI = np.array([f['I'][f['types'] == t].mean() if (f['types'] == t).any()
                   else 0.0 for t in range(3)])
    mD = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            mi, mj = f['types'] == i, f['types'] == j
            if mi.any() and mj.any():
                mD[i, j] = D[np.ix_(mi, mj)].mean()
    return f, {'mean_I': mI, 'mean_D': mD}


def curve(shares=None, seeds=range(8), cgrid=np.linspace(0, 1, 51), **kw):
    """返回 (W[nseeds,nc], T100[nseeds,nc], rho[...,3])。"""
    W, R, RH = [], [], []
    for s in seeds:
        f, st = build(RANDOM_SEED + s, shares)
        w_, r_ = [], []
        for c in cgrid:
            out = evaluate(f, st, shares if shares is not None else BASELINE_SHARES,
                           c, **kw)
            w_.append(out['W'])
            r_.append(out['T100'])
        W.append(w_)
        R.append(r_)
    return np.array(W), np.array(R)
