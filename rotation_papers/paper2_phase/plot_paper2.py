# -*- coding: utf-8 -*-
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'common'))
from plot_style import plt, C, logfmt
from ins_err_model import D2R

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, 'results'), os.path.join(HERE, 'figures')
W = 6 * D2R

# 图1 漂移矢量积分轨迹（速端曲线）
def hodo(profile_fn, T, dt=0.05):
    t = np.arange(0, T, dt)
    a = profile_fn(t)
    I = np.cumsum(np.exp(1j * a)) * dt * W        # 以 1/Ω 为单位
    return I

turn = 2 * np.pi / W
def plain(t): return W * t
def dsh(t): return np.where(t < np.pi / (2 * W), 2 * W * t, np.pi + W * (t - np.pi / (2 * W)))
def recip(t):
    ph = np.mod(t, 2 * turn)
    return np.where(ph < turn, W * ph, 2 * np.pi - W * (ph - turn))

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5))
for ax, fn, T, ttl in [(axs[0], plain, 3 * turn, '(a) 单向连续，直接起转'),
                       (axs[1], dsh, 3 * turn, '(b) 单向连续，倍速半周起转'),
                       (axs[2], recip, 4 * turn, '(c) 往复±360°，直接起转')]:
    I = hodo(fn, T)
    ax.plot(I.real, I.imag, color=C[2], lw=1.0)
    ax.plot(0, 0, 'k+', ms=8)
    cen = I.mean()
    ax.plot(cen.real, cen.imag, 'o', color=C[1], ms=4)
    ax.annotate('时间平均', (cen.real, cen.imag), xytext=(cen.real + 0.5, cen.imag - 1.6) if abs(cen) < 0.5 else (cen.real + 0.25, cen.imag + 0.55),
                fontsize=8, color=C[1], arrowprops=dict(arrowstyle='->', color=C[1], lw=0.7))
    ax.set_aspect('equal'); ax.set_xlim(-2.3, 2.3); ax.set_ylim(-2.6, 2.6)
    ax.set_title(ttl, fontsize=9)
    ax.set_xlabel(r'Re$\{\mathbf{I}\}$ /(|b|/Ω)')
axs[0].set_ylabel(r'Im$\{\mathbf{I}\}$ /(|b|/Ω)')
plt.tight_layout()
fig.savefig(os.path.join(FIG, 'fig1_hodograph.png'))

# 图2 起转相位扫描
s = np.loadtxt(os.path.join(RES, 'start_phase_sweep.csv'), delimiter=',', skiprows=1)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6))
for ax, off, ttl in [(axs[0], 1, '(a) 陀螺漂移 0.01 (°)/h'), (axs[1], 4, '(b) 加速度计零偏 50 μg')]:
    ax.plot(s[:, 0], s[:, off], 's-', color=C[2], ms=3, label='东向位置误差峰值')
    ax.plot(s[:, 0], s[:, off + 1], 'o--', color=C[3], ms=3, label='北向位置误差峰值')
    ax.plot(s[:, 0], s[:, off + 2], '^-', color=C[0], ms=3, label='水平位置误差峰值')
    ax.set_xlabel('起转相位 $\\alpha_0$/(°)'); ax.set_xlim(0, 345); ax.set_xticks(range(0, 361, 60))
    ax.set_title(ttl, fontsize=9)
    ax.set_ylim(0, s[:, off + 2].max() * 1.35)
axs[0].set_ylabel('24 h 内位置误差峰值/m')
axs[0].legend(loc='lower left', fontsize=8, ncol=1)
plt.tight_layout()
fig.savefig(os.path.join(FIG, 'fig2_start_phase.png'))

# 图3 时间序列
z = np.load(os.path.join(RES, 'timeseries_paper2.npz'))
t = z['t'] / 3600
hp = lambda x: np.hypot(x[:, 5], x[:, 6])
fig, axs = plt.subplots(2, 1, figsize=(7.2, 4.4), sharex=True)
for ax, key, ttl in [(axs[0], 'g', '(a) 陀螺漂移 0.01 (°)/h'), (axs[1], 'a', '(b) 加速度计零偏 50 μg')]:
    ax.plot(t, hp(z[key + '_plain']), color=C[1], label='单向连续，直接起转')
    ax.plot(t, hp(z[key + '_dsh']), color=C[0], lw=1.4, label='单向连续，倍速半周起转')
    ax.plot(t, hp(z[key + '_r360']), color=C[2], ls='--', label='往复±360°，直接起转')
    ax.set_ylabel('水平位置误差/m'); ax.set_title(ttl, fontsize=9, loc='left')
    ax.set_xlim(0, 24); ax.set_yscale('log'); ax.set_ylim(1e-3, 30); logfmt(ax)
axs[0].legend(loc='lower left', bbox_to_anchor=(0, 1.08), fontsize=8, ncol=3)
axs[1].set_xlabel('时间/h')
plt.tight_layout()
fig.savefig(os.path.join(FIG, 'fig3_timeseries.png'))

# 图4 变速事件：单次切换与成对切换
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.5), sharey=False)
for ax, key, ttl in [(axs[0], 'g', '(a) 陀螺漂移 0.01 (°)/h'), (axs[1], 'a', '(b) 加速度计零偏 50 μg')]:
    ax.plot(t, hp(z[key + '_sw1']), color=C[1], label='单次切换 Ω→Ω/2')
    ax.plot(t, hp(z[key + '_sw2']), color=C[0], lw=1.4, label='成对切换 Ω→2Ω/3→Ω/2')
    ax.axvline(30 * 60 / 3600 + 0.0042, color=C[6], lw=0.6, ls=':')
    ax.set_xlabel('时间/h'); ax.set_xlim(0, 24); ax.set_yscale('log'); ax.set_ylim(1e-3, 30); logfmt(ax); ax.set_title(ttl, fontsize=9, loc='left')
axs[0].set_ylabel('水平位置误差/m')
plt.tight_layout(rect=(0, 0, 1, 0.9))
fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', fontsize=8, ncol=2)
fig.savefig(os.path.join(FIG, 'fig4_rate_switch.png'))
print('ok')
