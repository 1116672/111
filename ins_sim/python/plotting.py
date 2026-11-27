# -*- coding: utf-8 -*-
"""画图：姿态、速度、位置、综合位置误差（1 海里判据）、零偏估计、轨迹"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

import config as C
from ins_core import DEG, UG, DPH

# 中文字体：按顺序找系统里第一个可用的
_CJK = ['SimHei', 'Microsoft YaHei', 'PingFang SC', 'Noto Sans CJK SC',
        'Source Han Sans SC', 'WenQuanYi Zen Hei', 'WenQuanYi Micro Hei', 'Arial Unicode MS']
_have = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams['font.sans-serif'] = [f for f in _CJK if f in _have] + ['DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams.update({'figure.dpi': 110, 'savefig.dpi': 150, 'axes.grid': True,
                     'grid.alpha': 0.3, 'font.size': 9.5, 'axes.titlesize': 10.5,
                     'lines.linewidth': 1.0})

C_NAV = '#1f5fa8'
C_ERR = '#c0392b'
C_SIG = '#7f8c8d'
C_REF = '#e67e22'


def _days(r):
    return r['t'] / 86400.0


def _save(fig, outdir, fname):
    p = os.path.join(outdir, fname)
    fig.savefig(p, bbox_inches='tight')
    plt.close(fig)
    return p


def plot_all(r, outdir):
    os.makedirs(outdir, exist_ok=True)
    d = _days(r)
    e = r['err']
    std = r['std']
    tr = r['traj']
    files = []
    tag = r['title']

    # ---------- 1 姿态 ----------
    fig, ax = plt.subplots(3, 2, figsize=(11, 7.2), sharex=True)
    names = ['俯仰角', '横滚角', '航向角']
    sig = std[:, 0:3] / (DEG / 3600)
    for i in range(3):
        ax[i, 0].plot(d, r['att'][:, i] / DEG, color=C_NAV)
        ax[i, 0].set_ylabel(f'{names[i]} (°)')
        ax[i, 0].ticklabel_format(axis='y', useOffset=False)
        ax[i, 1].plot(d, e['att'][:, i], color=C_ERR, label='误差')
        ax[i, 1].plot(d, 3 * sig[:, i], color=C_SIG, ls='--', lw=0.8, label='±3σ (P阵)')
        ax[i, 1].plot(d, -3 * sig[:, i], color=C_SIG, ls='--', lw=0.8)
        ax[i, 1].set_ylabel(f'{names[i]}误差 (″)')
    ax[0, 0].set_title('导航解算姿态')
    ax[0, 1].set_title('姿态误差（解算 − 真值）')
    ax[0, 1].legend(loc='upper right', fontsize=8)
    ax[2, 0].set_xlabel('时间 (天)'); ax[2, 1].set_xlabel('时间 (天)')
    fig.suptitle(f'{tag} — 姿态', fontsize=12)
    fig.tight_layout()
    files.append(_save(fig, outdir, '1_attitude.png'))

    # ---------- 2 速度 ----------
    fig, ax = plt.subplots(3, 2, figsize=(11, 7.2), sharex=True)
    names = ['东向速度', '北向速度', '天向速度']
    for i in range(3):
        ax[i, 0].plot(d, r['vn'][:, i], color=C_NAV)
        ax[i, 0].axhline(tr.vn[i], color=C_REF, ls=':', lw=1, label='真值')
        ax[i, 0].set_ylabel(f'{names[i]} (m/s)')
        ax[i, 0].ticklabel_format(axis='y', useOffset=False)
        ax[i, 1].plot(d, e['vel'][:, i], color=C_ERR, lw=0.6, label='误差')
        ax[i, 1].plot(d, 3 * std[:, 3 + i], color=C_SIG, ls='--', lw=0.8, label='±3σ')
        ax[i, 1].plot(d, -3 * std[:, 3 + i], color=C_SIG, ls='--', lw=0.8)
        ax[i, 1].set_ylabel(f'{names[i]}误差 (m/s)')
    ax[0, 0].legend(loc='upper right', fontsize=8)
    ax[0, 1].legend(loc='upper right', fontsize=8)
    ax[0, 0].set_title('导航解算速度')
    ax[0, 1].set_title('速度误差（解算 − 真值）')
    ax[2, 0].set_xlabel('时间 (天)'); ax[2, 1].set_xlabel('时间 (天)')
    fig.suptitle(f'{tag} — 速度', fontsize=12)
    fig.tight_layout()
    files.append(_save(fig, outdir, '2_velocity.png'))

    # ---------- 3 位置 ----------
    fig, ax = plt.subplots(3, 2, figsize=(11, 7.2), sharex=True)
    ax[0, 0].plot(d, r['pos'][:, 0] / DEG, color=C_NAV)
    ax[0, 0].set_ylabel('纬度 (°)')
    ax[0, 0].ticklabel_format(axis='y', useOffset=False)
    ax[1, 0].plot(d, r['pos'][:, 1] / DEG, color=C_NAV, label='解算')
    ax[1, 0].plot(d, r['ptrue'][:, 1] / DEG, color=C_REF, ls=':', lw=1.2, label='真值')
    ax[1, 0].set_ylabel('经度 (°，未折算到±180°)')
    ax[1, 0].legend(loc='upper left', fontsize=8)
    ax[2, 0].plot(d, r['pos'][:, 2], color=C_NAV)
    ax[2, 0].set_ylabel('高度 (m)')
    ax[2, 0].ticklabel_format(axis='y', useOffset=False)
    names = ['东向位置误差', '北向位置误差', '天向位置误差']
    sE = std[:, 7] * tr.RNh * np.cos(tr.L)
    sN = std[:, 6] * tr.RMh
    sU = std[:, 8]
    for i, s in enumerate([sE, sN, sU]):
        ax[i, 1].plot(d, e['pos'][:, i], color=C_ERR)
        ax[i, 1].plot(d, 3 * s, color=C_SIG, ls='--', lw=0.8, label='±3σ')
        ax[i, 1].plot(d, -3 * s, color=C_SIG, ls='--', lw=0.8)
        ax[i, 1].set_ylabel(f'{names[i]} (m)')
    ax[0, 1].legend(loc='upper left', fontsize=8)
    ax[0, 0].set_title('导航解算位置')
    ax[0, 1].set_title('位置误差（解算 − 真值）')
    ax[2, 0].set_xlabel('时间 (天)'); ax[2, 1].set_xlabel('时间 (天)')
    fig.suptitle(f'{tag} — 位置', fontsize=12)
    fig.tight_layout()
    files.append(_save(fig, outdir, '3_position.png'))

    # ---------- 4 综合位置误差 vs 1 海里 ----------
    fig, ax = plt.subplots(figsize=(10, 4.6))
    hor = r['hor']
    ax.plot(d, hor, color=C_ERR, lw=1.4, label='综合（水平）位置误差 √(δE²+δN²)')
    ax.axhline(C.NMI, color='k', ls='--', lw=1.2, label=f'1 海里 = {C.NMI:.0f} m')
    ax.fill_between(d, C.NMI, max(hor.max(), C.NMI) * 1.08, color='#c0392b', alpha=0.06)
    i = int(np.argmax(hor))
    ok = hor.max() <= C.NMI
    ax.plot(d[i], hor[i], 'o', color=C_ERR)
    ax.annotate(f'最大 {hor[i]:.0f} m ({hor[i] / C.NMI:.3f} n mile)\n第 {d[i]:.1f} 天',
                (d[i], hor[i]), textcoords='offset points', xytext=(-150, -40 if ok else 10),
                fontsize=9, arrowprops=dict(arrowstyle='->', color='#555'))
    verdict = '结论：30 天内综合位置误差未超过 1 海里' if ok else '结论：综合位置误差超过 1 海里'
    verdict = verdict.replace('30', f'{C.SIM["days"]:g}')
    ax.text(0.01, 0.97, verdict, transform=ax.transAxes, va='top', fontsize=10.5,
            color=('#1e7d32' if ok else '#b71c1c'), weight='bold')
    ax.set_ylim(0, max(hor.max(), C.NMI) * 1.08)
    ax.set_xlim(0, d[-1])
    ax.set_xlabel('时间 (天)')
    ax.set_ylabel('位置误差 (m)')
    ax2 = ax.secondary_yaxis('right', functions=(lambda x: x / C.NMI, lambda x: x * C.NMI))
    ax2.set_ylabel('海里 (n mile)')
    ax.legend(loc='lower right', fontsize=9)
    ax.set_title(f'{tag} — 综合位置误差与 1 海里判据')
    fig.tight_layout()
    files.append(_save(fig, outdir, '4_horizontal_error_1nmi.png'))

    # ---------- 5 零偏估计 ----------
    fig, ax = plt.subplots(2, 3, figsize=(11, 5.6), sharex=True)
    lab = ['x', 'y', 'z']
    for i in range(3):
        ax[0, i].plot(d, r['bias'][:, i] / UG, color=C_NAV, label='估计值')
        ax[0, i].axhline(r['imu']['acc_bias'][i] / UG, color=C_REF, ls='--', lw=1, label='注入零偏')
        ax[0, i].axhline(r['eq']['acc'][i] / UG, color='#16a085', ls=':', lw=1.3,
                         label='等效零偏(含安装/标度)')
        ax[0, i].set_title(f'加速度计零偏 ∇{lab[i]} (ug)')
        ax[1, i].plot(d, r['bias'][:, 3 + i] / DPH, color=C_NAV)
        ax[1, i].axhline(r['imu']['eps'][i] / DPH, color=C_REF, ls='--', lw=1)
        ax[1, i].axhline(r['eq']['gyro'][i] / DPH, color='#16a085', ls=':', lw=1.3)
        ax[1, i].set_title(f'陀螺零偏 ε{lab[i]} (°/h)')
        ax[1, i].set_xlabel('时间 (天)')
    ax[0, 0].legend(fontsize=7.5, loc='lower right')
    fig.suptitle(f'{tag} — 卡尔曼滤波零偏估计', fontsize=12)
    fig.tight_layout()
    files.append(_save(fig, outdir, '5_bias_estimate.png'))

    # ---------- 6 轨迹 ----------
    fig, ax = plt.subplots(figsize=(10, 3.6))
    ax.plot(r['ptrue'][:, 1] / DEG, r['ptrue'][:, 0] / DEG, color=C_REF, lw=2.5, label='真实轨迹')
    ax.plot(r['pos'][:, 1] / DEG, r['pos'][:, 0] / DEG, color=C_NAV, lw=1, label='组合导航轨迹')
    ax.set_xlabel('经度 (°，未折算)')
    ax.set_ylabel('纬度 (°)')
    ax.ticklabel_format(axis='y', useOffset=False)
    ax.legend(fontsize=9)
    ax.set_title(f'{tag} — 航迹（{r["traj"].ve * r["t"][-1] / 1000:.0f} km）')
    fig.tight_layout()
    files.append(_save(fig, outdir, '6_trajectory.png'))
    return files


def plot_compare(results, outdir, fname='compare_horizontal_error.png', title='综合位置误差对比'):
    os.makedirs(outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(10, 4.6))
    colors = ['#1f5fa8', '#c0392b', '#16a085', '#8e44ad']
    ymax = C.NMI
    for r, c in zip(results, colors):
        ax.plot(_days(r), r['hor'], color=c, lw=1.3,
                label=f"{r['title']}（最大 {r['hor'].max():.0f} m）")
        ymax = max(ymax, r['hor'].max())
    ax.axhline(C.NMI, color='k', ls='--', lw=1.2, label='1 海里')
    ax.set_ylim(0, ymax * 1.08)
    ax.set_xlim(0, _days(results[0])[-1])
    ax.set_xlabel('时间 (天)')
    ax.set_ylabel('综合位置误差 (m)')
    ax.legend(fontsize=8.5, loc='upper left')
    ax.set_title(title)
    fig.tight_layout()
    return _save(fig, outdir, fname)
