import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

for f in font_manager.findSystemFonts():
    if 'wqy-zenhei' in f.lower():
        font_manager.fontManager.addfont(f)
plt.rcParams.update({
    'font.family': ['WenQuanYi Zen Hei'], 'axes.unicode_minus': False,
    'font.size': 9, 'axes.linewidth': 0.8, 'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.top': True, 'ytick.right': True, 'legend.frameon': False, 'lines.linewidth': 1.2,
    'savefig.dpi': 400, 'mathtext.fontset': 'dejavusans', 'savefig.bbox': 'tight', 'figure.dpi': 100,
})
C = ['#000000', '#c0392b', '#1f5fa8', '#16a085', '#8e44ad', '#d35400', '#7f8c8d']
import numpy as _np
from matplotlib.ticker import FuncFormatter as _FF


def logfmt(ax, axis='y'):
    f = _FF(lambda v, _: (r'$10^{%d}$' % int(round(_np.log10(v)))) if v > 0 else '')
    (ax.yaxis if axis == 'y' else ax.xaxis).set_major_formatter(f)
