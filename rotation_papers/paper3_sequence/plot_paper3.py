# -*- coding: utf-8 -*-
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'common'))
from plot_style import plt, C, logfmt
sys.argv = ['x']
exec(open(os.path.join(os.path.dirname(__file__), 'sim_paper3.py'), encoding='utf8').read().split("if __name__")[0])

# 图1 一个转停循环内的速端曲线（经典等驻留 vs 矩条件设计）
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6))
for ax, key, ttl in [(axs[0], 'S2', '(a) S2 经典四位置，等驻留'), (axs[1], 'S3', '(b) S3 四位置，驻留补偿'),
                     (axs[2], 'S5', '(c) S5 八位置，矩条件设计')]:
    hd = np.load(os.path.join(RES, f'hodoA_{key}.npy'))
    I = hd[:, 1] + 1j * hd[:, 2]
    ax.plot(I.real, I.imag, color=C[2], lw=1.0)
    ax.plot(0, 0, 'k+', ms=8)
    ax.plot(I[-1].real, I[-1].imag, 's', color=C[3], ms=4, label='循环终点（零阶矩 $M_0$）')
    ax.plot(I.mean().real, I.mean().imag, 'o', color=C[1], ms=4, label='循环平均 $\\langle I\\rangle$')
    ax.set_aspect('equal'); ax.set_title(ttl, fontsize=9)
    ax.set_xlabel('Re$\\{I\\}$/s'); lim = 190; ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
axs[0].set_ylabel('Im$\\{I\\}$/s')
plt.tight_layout(rect=(0, 0, 1, 0.9))
fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', ncol=2, fontsize=8)
fig.savefig(os.path.join(FIG, 'fig1_cycle_hodograph.png'))

# 图2 A 部分 24 h 水平位置误差
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7))
sty = {'S1': (C[6], ':'), 'S2': (C[1], '-'), 'S3': (C[2], '--'), 'S5': (C[0], '-')}
lab = {'S1': 'S1 单向四位置', 'S2': 'S2 经典四位置', 'S3': 'S3 驻留补偿', 'S5': 'S5 矩条件设计'}
for k in ['S1', 'S2', 'S3', 'S5']:
    d = np.load(os.path.join(RES, f'tsA_{k}.npy'))
    for ax, col in [(axs[0], 1), (axs[1], 2)]:
        ax.plot(d[:, 0] / 3600, d[:, col], color=sty[k][0], ls=sty[k][1], lw=1.1, label=lab[k])
for ax, ttl in [(axs[0], '(a) 陀螺漂移 0.01 (°)/h'), (axs[1], '(b) 加速度计零偏 50 μg')]:
    ax.set_yscale('log'); ax.set_ylim(1e-1, 1e3); logfmt(ax); ax.set_xlim(0, 24)
    ax.set_xlabel('时间/h'); ax.set_title(ttl, fontsize=9, loc='left')
axs[0].set_ylabel('水平位置误差/m')
plt.tight_layout(rect=(0, 0, 1, 0.9))
fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', ncol=4, fontsize=8)
fig.savefig(os.path.join(FIG, 'fig2_schemes_timeseries.png'))

# 图3 B 部分 翻转间隔扫描
tab = np.loadtxt(os.path.join(RES, 'partB_flip_sweep.csv'), delimiter=',', skiprows=1)
m = StaticINSError(LAT, 0.5)
r = tab[:, 0]
rr = np.linspace(0.02, 4.0, 800)
th = np.array([theory_full(m, x * m.Ts) for x in rr])
fig, ax = plt.subplots(figsize=(7.2, 3.3))
ax.plot(r, tab[:, 1], 'v-', color=C[6], ms=2.5, lw=0.9, label='往复翻转，首段驻留 $T_f$')
ax.plot(r, tab[:, 3], 's-', color=C[1], ms=2.5, lw=0.9, label='往复翻转，半驻留起始')
ax.plot(r, tab[:, 5], 'o--', color=C[3], ms=2.5, lw=0.9, label='往复翻转，同一外框转角')
ax.plot(r, tab[:, 7], '^-', color=C[0], ms=3, lw=1.3, label='"正正反反"翻转，同一外框转角（本文）')
ax.plot(rr, th, color=C[2], lw=0.9, ls='-.', label='天向漂移方波稳态受迫响应（理论）')
for k in range(4):
    ax.axvline(k + 0.5, color=C[4], lw=0.6, ls=':')
ax.axvline(0.25, color=C[5], lw=0.6, ls=':')
ax.text(0.27, 2.2e4, '$T_s/4$', color=C[5], fontsize=8)
ax.text(0.52, 2.2e4, '$T_s/2$', color=C[4], fontsize=8)
ax.text(1.52, 2.2e4, '$3T_s/2$', color=C[4], fontsize=8)
ax.axhline(37061, color=C[6], lw=0.8, ls='--'); ax.text(2.6, 4.3e4, '不翻转：37.1 km', fontsize=8, color=C[6])
ax.set_yscale('log'); ax.set_ylim(2, 1e5); logfmt(ax)
ax.set_xlim(0, 4); ax.set_xlabel('翻转间隔 $T_f/T_s$'); ax.set_ylabel('72 h 内水平位置误差峰值/m')
ax.legend(loc='lower right', fontsize=7.5, ncol=2)
plt.tight_layout()
fig.savefig(os.path.join(FIG, 'fig3_flip_sweep.png'))

# 图4 B 部分 Tf = 0.1Ts 时间序列
z = np.load(os.path.join(RES, 'partB_timeseries.npz'))
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7))
for key, c, ls, lb in [('full_010', C[6], ':', '往复，首段驻留 $T_f$'), ('half_010', C[1], '-', '往复，半驻留起始'),
                       ('same_010', C[3], '--', '往复，同一外框转角'), ('ppmm_010', C[0], '-', '正正反反，同一外框转角')]:
    d = z[key]
    axs[0].plot(d[:, 0] / 3600, np.hypot(d[:, 6], d[:, 7]), color=c, ls=ls, lw=1.1, label=lb)
    axs[1].plot(d[:, 0] / 3600, d[:, 3] / ASEC, color=c, ls=ls, lw=1.0, label=lb)
d = z['noflip']
axs[1].plot(d[:, 0] / 3600, d[:, 3] / ASEC, color=C[4], lw=0.8, ls='-.', label='不翻转')
axs[0].set_yscale('log'); axs[0].set_ylim(1e-1, 1e4); logfmt(axs[0])
axs[0].set_ylabel('水平位置误差/m'); axs[1].set_ylabel('航向误差/(″)')
for ax, t in [(axs[0], '(a) 水平位置误差'), (axs[1], '(b) 航向误差')]:
    ax.set_xlim(0, 72); ax.set_xticks(range(0, 73, 12)); ax.set_xlabel('时间/h'); ax.set_title(t, fontsize=9, loc='left')
plt.tight_layout(rect=(0, 0, 1, 0.86))
h1, l1 = axs[1].get_legend_handles_labels()
fig.legend(h1, l1, loc='upper center', ncol=3, fontsize=8)
fig.savefig(os.path.join(FIG, 'fig4_flip_timeseries.png'))
print('ok')
