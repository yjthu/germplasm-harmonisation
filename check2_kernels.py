"""_check2.py — 校验 amodel2 在单区域、全掩码下与 amodel 逐位一致。"""
import numpy as np
import amodel
import amodel2 as A2

SH = A2.REGION_SHARES['CN']
CG = np.linspace(0, 1, 11)

worst = 0.0
for s in range(3):
    f1, st1 = amodel.build(42 + s, SH)
    f2, pk2 = A2.build2(42 + s, ('CN',))
    assert np.allclose(f1['F'], f2['F']) and np.allclose(f1['I'], f2['I'])
    assert np.allclose(st1['mean_D'], pk2['mD'], atol=1e-12), 'mD 不一致'
    for c in CG:
        w1 = amodel.evaluate(f1, st1, SH, c, gamma=0.45, lam=0.30)['W']
        w2 = A2.evaluateK(f2, pk2, c1=c, c2=c, mA=np.ones((3, 3)),
                          mB=np.zeros((3, 3)), gamma=0.45, lam=0.30)['W']
        worst = max(worst, abs(w1 - w2))
print(f'max |W_amodel - W_amodel2| over 3 seeds x 11 c = {worst:.3e}')

# 联邦：两区域、全掩码，应当与单区域口径同构（只是池更大、距离更远）
f, pk = A2.build2(42, ('CN', 'IN'), phi=1.5)
print('K =', pk['K'], ' n =', np.round(pk['n'], 4))
print('mI =', np.round(pk['mI'], 3))
print('mD diag =', np.round(np.diag(pk['mD']), 3))
print('mD cross (cell0 vs cell3) =', round(pk['mD'][0, 3], 3))
