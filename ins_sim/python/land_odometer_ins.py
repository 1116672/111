# -*- coding: utf-8 -*-
"""
程序 1：陆上 惯导 / 里程计 组合导航（15 维卡尔曼滤波，速度观测）

里程计误差模型（按任务图片）：
    re(t)   = Ve · t                       真实东向位移（里程）
    δre(t)  = re(t) · 0.01%                里程误差
    re~(t)  = re(t) + δre(t)               里程计输出的带误差里程
    Ve~(t)  = [re~(t+Δt) − re~(t)]/Δt + Ne(t)   观测到的东向参考速度
    Vn~(t)  = Nn(t)                        观测到的北向参考速度（北向无位移，只有噪声）
可调参数全部在 config.py（LAND、IMU_ERR、INIT_ERR、SIM）。

用法：
    python land_odometer_ins.py                 # 按 config.py 运行
    python land_odometer_ins.py --days 10       # 临时改天数
    python land_odometer_ins.py --frame body    # 载体系里程计观测（扩展分析）
"""
import argparse
import os

import numpy as np

import config as C
from sim_common import EastTrajectory, run_case
from plotting import plot_all


def odometer_measurement(traj, cfg, frame):
    k = cfg['odo_scale_pct'] / 100.0
    dT = cfg['odo_dt']
    sn = cfg['odo_noise_mps']

    def meas_fn(t, rng, Cnb):
        re_tilde = lambda tt: traj.distance(tt) * (1.0 + k)           # re~ = re + δre
        Ve = (re_tilde(t + dT) - re_tilde(t)) / dT                     # 里程差分速度
        n = rng.standard_normal((t.size, 3))
        m = np.zeros((t.size, 3))
        if frame == 'nav':
            m[:, 0] = Ve + sn * n[:, 0]                    # Ve~ = Δre~/Δt + Ne
            m[:, 1] = sn * n[:, 1]                         # Vn~ = Nn
            m[:, 2] = cfg['vu_noise_mps'] * n[:, 2]        # Vu~（天向约束）
        else:  # body：x 右（侧向约束）, y 前（里程计）, z 上（天向约束）
            m[:, 0] = cfg['nhc_noise_mps'] * n[:, 0]
            m[:, 1] = Ve + sn * n[:, 1]
            m[:, 2] = cfg['vu_noise_mps'] * n[:, 2]
        return m
    if frame == 'nav':
        r = [sn, sn, cfg['vu_noise_mps']]
    else:
        r = [cfg['nhc_noise_mps'], sn, cfg['vu_noise_mps']]
    mask = [1, 1, 1 if cfg['use_vu'] else 0]
    return meas_fn, r, mask


def main(argv=None):
    ap = argparse.ArgumentParser(description='陆用惯导/里程计组合导航仿真')
    ap.add_argument('--days', type=float, default=None, help='仿真天数（默认取 config.SIM）')
    ap.add_argument('--frame', choices=['nav', 'body'], default=None, help='观测坐标系')
    ap.add_argument('--out', default=None, help='输出目录')
    a = ap.parse_args(argv)
    if a.days is not None:
        C.SIM['days'] = a.days
    cfg = dict(C.LAND)
    if a.frame:
        cfg['obs_frame'] = a.frame
    frame = cfg['obs_frame']
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results',
                                'land_odometer' + ('' if frame == 'nav' else '_body'))
    traj = EastTrajectory(cfg['lat0_deg'], cfg['lon0_deg'], cfg['h0_m'], cfg['ve_mps'])
    meas_fn, r, mask = odometer_measurement(traj, cfg, frame)
    title = '陆用 惯导/里程计' + ('' if frame == 'nav' else '（载体系观测）')
    res, s = run_case('land_odometer' + ('' if frame == 'nav' else '_body'), traj, meas_fn,
                      0 if frame == 'nav' else 1, r, mask, out, title)
    plot_all(res, out)
    return res, s


if __name__ == '__main__':
    main()
