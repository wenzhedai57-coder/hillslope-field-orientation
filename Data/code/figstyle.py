
# One look for every figure of the paper
import matplotlib as mpl, matplotlib.pyplot as plt, numpy as np
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm, ListedColormap
MM = 1 / 25.4
DOWN, CONT, ROAD, INK, MID, PALE = '#B5452C', '#1F6F8B', '#6B4E9B', '#222222', '#8A8A8A', '#D9D9D9'      # straight downhill, along the contour, road, text and whole sample, context, faint context
DIV = LinearSegmentedColormap.from_list('div', ['#7A2716', '#B5452C', '#DD8F74', '#F1D3C6', '#F5F3EF', '#C9DDE3', '#7FB2C2', '#1F6F8B', '#0E4256'])
BLUES = LinearSegmentedColormap.from_list('b', ['#EDF3F5', '#1F6F8B', '#0E4256']); REDS = LinearSegmentedColormap.from_list('r', ['#F7EDE8', '#DD8F74', '#B5452C', '#6A1F10'])
def style():
    mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans'], 'font.size': 7, 'axes.labelsize': 7, 'axes.titlesize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6, 'legend.fontsize': 6, 'axes.linewidth': .5, 'xtick.major.width': .5, 'ytick.major.width': .5, 'xtick.minor.width': .4, 'ytick.minor.width': .4, 'xtick.major.size': 2.2, 'ytick.major.size': 2.2, 'xtick.minor.size': 1.3, 'ytick.minor.size': 1.3, 'xtick.direction': 'out', 'ytick.direction': 'out', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlelocation': 'left', 'axes.titleweight': 'normal', 'legend.frameon': False, 'lines.linewidth': 1, 'lines.markersize': 3.5, 'patch.linewidth': .5, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'savefig.dpi': 450, 'figure.dpi': 150, 'axes.labelpad': 2.5, 'xtick.major.pad': 2, 'ytick.major.pad': 2, 'text.color': INK, 'axes.labelcolor': INK, 'axes.edgecolor': INK, 'xtick.color': INK, 'ytick.color': INK, 'savefig.bbox': 'standard'})
def letter(fig, ax, s, dx=-6, dy=2.5):
    """bold panel letter, dx and dy in mm from the top-left corner of the axes"""
    p = ax.get_position(); w, h = fig.get_size_inches(); fig.text(p.x0 + dx * MM / w, p.y1 + dy * MM / h, s, fontsize=8, fontweight='bold', ha='left', va='bottom')
def axmm(fig, x, y, w, h, **k):
    """axes placed in mm from the top-left corner of the page"""
    W, H = fig.get_size_inches(); return fig.add_axes([x * MM / W, 1 - (y + h) * MM / H, w * MM / W, h * MM / H], **k)
def newfig(wmm, hmm): return plt.figure(figsize=(wmm * MM, hmm * MM))
def cbar(fig, cax, cmap, bounds, label, ticks=None, extend='neither', fmt=None):
    n = BoundaryNorm(bounds, 256, extend=extend) if extend != 'neither' else BoundaryNorm(bounds, 256); cb = mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=n, orientation='horizontal', ticks=ticks if ticks is not None else bounds, extend=extend, spacing='proportional'); cb.outline.set_linewidth(.4); cb.ax.tick_params(length=1.8, width=.4, pad=1.5); cb.set_label(label, labelpad=2)
    if fmt: cb.ax.set_xticklabels([fmt(t) for t in (ticks if ticks is not None else bounds)])
    return n, cb
