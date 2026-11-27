# -*- coding: utf-8 -*-
"""
程序 2：水下 惯导 / 测速 组合导航（15 维卡尔曼滤波，速度观测）

两种组合方案（按任务图片）：
    (1) prop : 螺旋桨转速测进速（精度 0.1 m/s）+ 洋流速度（精度 0.05 m/s），两个噪声叠加
               Ve~ = Ve + Nprop,e + Ncur,e ;  Vn~ = Nprop,n + Ncur,n
    (2) dvl  : DVL 测速，噪声 0.02 m/s
               Ve~ = Ve + Ndvl,e ;  Vn~ = Ndvl,n
可调参数全部在 config.py（UNDERWATER、IMU_ERR、INIT_ERR、SIM）。

用法：
    python underwater_ins.py                  # 两种方案都跑，并输出对比图
    python underwater_ins.py --mode dvl       # 只跑 DVL 方案
    python underwater_ins.py --days 10 --frame body
"""
import argparse
import os

import numpy as np

import config as C
from sim_common import EastTrajectory, run_case, colored_noise
from plotting import plot_all, plot_compare

TITLES = {'prop': '水下 惯导/水速计(螺旋桨+洋流)', 'dvl': '水下 惯导/DVL'}


def speed_measurement(traj, cfg, mode, frame):
    dt = C.SIM['kf_period']
    ax_fwd = 0 if frame == 'nav' else 1      # 东向（nav）或 前向（body）

    def meas_fn(t, rng, Cnb):
        n = t.size
        m = np.zeros((n, 3))
        if mode == 'prop':
            m[:, ax_fwd] = traj.ve
            m += colored_noise(rng, n, cfg['prop_noise_mps'], cfg['prop_tau_s'], dt)
            m += colored_noise(rng, n, cfg['current_noise_mps'], cfg['current_tau_s'], dt)
        else:
            m[:, ax_fwd] = traj.ve * (1.0 + cfg['dvl_scale_pct'] / 100.0)
            m += colored_noise(rng, n, cfg['dvl_noise_mps'], cfg['dvl_tau_s'], dt)
        # 天向：深度计/天向速度辅助
        m[:, 2] = cfg['vu_noise_mps'] * rng.standard_normal(n)
        return m

    if mode == 'prop':
        s = float(np.hypot(cfg['prop_noise_mps'], cfg['current_noise_mps']))
    else:
        s = cfg['dvl_noise_mps']
    r = [s, s, cfg['vu_noise_mps']]
    mask = [1, 1, 1 if cfg['use_vu'] else 0]
    return meas_fn, r, mask


def run_one(mode, frame, base_out):
    cfg = C.UNDERWATER
    traj = EastTrajectory(cfg['lat0_deg'], cfg['lon0_deg'], cfg['h0_m'], cfg['ve_mps'])
    meas_fn, r, mask = speed_measurement(traj, cfg, mode, frame)
    suffix = '' if frame == 'nav' else '_body'
    name = f'underwater_{mode}{suffix}'
    out = os.path.join(base_out, name)
    title = TITLES[mode] + ('' if frame == 'nav' else '（载体系观测）')
    res, s = run_case(name, traj, meas_fn, 0 if frame == 'nav' else 1, r, mask, out, title)
    plot_all(res, out)
    return res, s


def main(argv=None):
    ap = argparse.ArgumentParser(description='水下惯导/水速计/DVL 组合导航仿真')
    ap.add_argument('--mode', choices=['prop', 'dvl', 'both'], default='both')
    ap.add_argument('--days', type=float, default=None)
    ap.add_argument('--frame', choices=['nav', 'body'], default=None)
    ap.add_argument('--out', default=None)
    a = ap.parse_args(argv)
    if a.days is not None:
        C.SIM['days'] = a.days
    frame = a.frame or C.UNDERWATER['obs_frame']
    base = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
    modes = ['prop', 'dvl'] if a.mode == 'both' else [a.mode]
    out = [run_one(m, frame, base) for m in modes]
    if len(out) == 2:
        plot_compare([o[0] for o in out], os.path.join(base, 'underwater_compare'
                                                       + ('' if frame == 'nav' else '_body')),
                     title='水下两种组合方案综合位置误差对比')
    return out


if __name__ == '__main__':
    main()
