#!/usr/bin/env python3
"""
make_figures.py  Figures of the report, drawn from the results of the MATLAB experiments.
MATLAB does the computation (CSV and .mat crops in results/); this script only draws and never
re-runs the method. Each panel is a separate PNG without title (results/<experiment>/panels/<name>_<i>.png).
Slices are shown in radiological view (transposed, as I(:,:,k)' in MATLAB).
Colours: red = expert, green = result, yellow + = seeds.
Usage (from the repository root, after main.m):
    python utils/make_figures.py                 every figure whose results exist
    python utils/make_figures.py pipeline cases  selected figures (keys of FIGURES)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
from scipy.ndimage import gaussian_filter
from skimage.measure import marching_cubes
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

RES = Path(__file__).resolve().parent.parent / 'results'
RED, GREEN, YELLOW, CYAN, MAGENTA = '#d62728', '#00c000', '#ffd700', '#00e5ff', '#ff00ff'
ORANGE, BLUE = '#d95319', '#3366e6'
DPI = 200


# ---------- helpers -------------------------------------------------------------------------------
def load_mat(path):
    return scipy.io.loadmat(path, squeeze_me=True, simplify_cells=True)


def gray(img):
    """Linear rescaling to [0, 1] between minimum and maximum (as mat2gray)."""
    img = np.asarray(img, dtype=float)
    lo, hi = img.min(), img.max()
    return np.zeros_like(img) if hi <= lo else (img - lo) / (hi - lo)


def image_axes(img, width=3.0):
    """Borderless figure with the shape of the image (already transposed for radiological view)."""
    h, w = img.shape
    fig = plt.figure(figsize=(width, width * h / w))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img, cmap='gray', vmin=0, vmax=1, interpolation='nearest')
    ax.set_axis_off()
    return fig, ax


def show_slice(img, scale=True):
    return image_axes((gray(img) if scale else np.asarray(img, dtype=float)).T)


def contour(ax, mask, color, lw=1.2):
    mask = np.asarray(mask, dtype=bool)
    if mask.any():
        ax.contour(mask.T.astype(float), levels=[0.5], colors=[color], linewidths=lw)


def seeds(ax, s, size=9):
    """Seeds [row column] as 1-based MATLAB indices: on screen x = first index, y = second."""
    s = np.atleast_2d(s)
    ax.plot(s[:, 0] - 1, s[:, 1] - 1, '+', color=YELLOW, markersize=size, markeredgewidth=1.8)


def save(fig, stem, i, plot=False):
    path = Path(f'{stem}_{i}.png')
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=DPI, bbox_inches='tight', pad_inches=0.05 if plot else 0)
    plt.close(fig)


def matlab_round(x):
    return np.floor(np.asarray(x) + 0.5).astype(int)


def box_stats(values, labels):
    """Box-plot statistics as MATLAB boxchart: quartiles as prctile ('hazen' method), whiskers
    to the last point within 1.5 IQR, outliers beyond."""
    stats = []
    for v, lab in zip(values, labels):
        v = np.asarray(v, dtype=float)
        v = v[~np.isnan(v)]
        q1, med, q3 = np.percentile(v, [25, 50, 75], method='hazen')
        iqr = q3 - q1
        inside = v[(v >= q1 - 1.5 * iqr) & (v <= q3 + 1.5 * iqr)]
        stats.append(dict(label=lab, med=med, q1=q1, q3=q3, whislo=inside.min(), whishi=inside.max(),
                          fliers=v[(v < q1 - 1.5 * iqr) | (v > q3 + 1.5 * iqr)]))
    return stats


def boxplot(ax, values, labels):
    ax.bxp(box_stats(values, labels), patch_artist=True, widths=0.5,
           boxprops=dict(facecolor='#c6dbef', edgecolor='#2b6cb0'), medianprops=dict(color='#2b6cb0', lw=2),
           flierprops=dict(marker='o', markersize=3, markeredgecolor='#2b6cb0'))


# ---------- figures -------------------------------------------------------------------------------
def fig_modalities():
    """Choice of the sequence: CNR of tumour against a 2-8 mm ring, per sequence (development set)."""
    d = pd.read_csv(RES / 'compareModalities/per_patient.csv', dtype={'patient': str})
    mods = list(dict.fromkeys(d.modality))
    fig, ax = plt.subplots(figsize=(5, 4))
    boxplot(ax, [d.cnr[d.modality == m] for m in mods], mods)
    ax.axhline(0, ls=':', color='k', lw=1)
    ax.set_ylabel('CNR (tumour vs 2-8 mm ring)')
    out = RES / 'compareModalities/boxplots.png'
    fig.savefig(out, dpi=DPI, bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)


def fig_ablation():
    """Ablation and start-slice robustness, for each split with results."""
    for split in ['dev', 'test']:
        base = RES / 'ablationRobustness' / split
        if not (base / 'robustness_start_slice_per_patient.csv').exists():
            continue
        A = pd.read_csv(base / 'ablation_per_patient.csv', dtype={'patient_id': str})
        stem = base / 'panels/ablation_robustness'
        fig, ax = plt.subplots(figsize=(4.5, 3.8))
        boxplot(ax, [A[f'v{v}'] for v in range(1, 7)],
                ['Otsu', '+ adaptive', '+ opening', '+ seeds', '+ unconstr.', '+ constr.'])
        ax.tick_params(axis='x', labelrotation=30)
        ax.set_ylabel('volume Dice')
        save(fig, stem, 1, plot=True)

        R = pd.read_csv(base / 'robustness_start_slice_per_patient.csv', dtype={'patient_id': str})
        cols = [c for c in R.columns if c.startswith('offset_')]
        off = np.array([int(c.removeprefix('offset_')) for c in cols])
        X = R[cols].to_numpy(dtype=float)
        q = np.nanpercentile(X, [25, 50, 75], axis=0, method='hazen')
        fig, ax = plt.subplots(figsize=(4.5, 3.8))
        ax.plot(off, q[1], 'o-', label='median')
        ax.plot(off, q[0], ':', color=ORANGE, label='quartiles (25th, 75th)')
        ax.plot(off, q[2], ':', color=ORANGE)
        ax.grid(True)
        ax.legend(loc='upper left')
        ax.set_xlabel('start slice offset from the largest-area slice')
        ax.set_ylabel('volume Dice')
        save(fig, stem, 2, plot=True)


def fig_test():
    """Test set: Dice distribution, Dice along the tumour, volumes, precision against recall."""
    base = RES / 'analyzeTest'
    P = pd.read_csv(base / 'per_patient.csv', dtype={'patient_id': str})
    pos = pd.read_csv(base / 'dice_by_position.csv')
    V = pd.read_csv(base / 'volumes.csv', dtype={'patient_id': str})

    stem = base / 'panels/test_distribution'
    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    ax.hist(P.dice3d, bins=np.arange(0, 1.0001, 0.05), edgecolor='white')
    ax.set_xlabel('volume Dice')
    ax.set_ylabel('patients')
    save(fig, stem, 1, plot=True)
    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    ax.plot(range(1, 6), pos.dice_slice_mediana, 'o-')
    ax.set_xticks(range(1, 6), pos.posizione_nel_tumore)
    ax.set_ylim(0, 1)
    ax.grid(True)
    ax.set_xlabel('position along the tumour')
    ax.set_ylabel('slice Dice (median)')
    save(fig, stem, 2, plot=True)

    stem = base / 'panels/volumes_precision_recall'
    ve, vp = V.volume_esperto_cm3.to_numpy(), V.volume_stimato_cm3.to_numpy()
    fig, ax = plt.subplots(figsize=(4, 4))
    lim = [0.1, max(ve.max(), vp.max()) * 1.2]
    ax.loglog(ve, np.maximum(vp, 0.1), '.', markersize=5)
    ax.loglog(lim, lim, 'k--', lw=1)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_aspect('equal')
    ax.grid(True, which='major')
    ax.set_xlabel('expert volume (cm$^3$)')
    ax.set_ylabel('estimated volume (cm$^3$)')
    save(fig, stem, 1, plot=True)
    rec, prec = P.recall_voxel.to_numpy(), P.precisione_voxel.to_numpy()
    fig, ax = plt.subplots(figsize=(4, 4))
    ax.plot(rec, prec, '.', markersize=5)
    ax.plot([0, 1], [0, 1], 'k--', lw=1)
    ax.plot(np.median(rec), np.nanmedian(prec), '*', color='r', markersize=14)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect('equal')
    ax.grid(True)
    ax.set_xlabel('voxel recall')
    ax.set_ylabel('voxel precision')
    save(fig, stem, 2, plot=True)


def load_cases():
    c = load_mat(RES / 'analyzeTest/cases_best_median_worst.mat')['cases']
    return c if isinstance(c, list) else [c]


def fig_cases():
    """Best, median and worst case: five slices each along the tumour, including the start slice
    (panels 1-5, 6-10, 11-15)."""
    stem = RES / 'analyzeTest/panels/cases_best_median_worst'
    for c, case in enumerate(load_cases()):
        ref, mask, img = case['ref'].astype(bool), case['mask'].astype(bool), case['img']
        z0, k0 = int(case['z0']), int(case['k0'])
        ks = z0 + np.flatnonzero(ref.any(axis=(0, 1)))               # tumour slices (MATLAB indices)
        kk = np.unique(matlab_round(np.linspace(ks[0], ks[-1], 5)))
        kk[np.abs(kk - k0) == np.abs(kk - k0).min()] = k0              # include the start slice
        for j, k in enumerate(kk):
            fig, ax = show_slice(img[:, :, k - z0])
            contour(ax, ref[:, :, k - z0], RED)
            contour(ax, mask[:, :, k - z0], GREEN)
            save(fig, stem, 5 * c + j + 1)


def surface(ax, M, sp, color, alpha):
    """Marching-cubes surface, smoothed for display only (3x3x3 Gaussian as smooth3).
    Axes in mm: x = columns, y = rows, z = slices."""
    if not M.any():
        ax.text2D(0.5, 0.5, 'no segmentation', transform=ax.transAxes, ha='center')
        return
    V = gaussian_filter(np.pad(M.astype(float), 1), sigma=0.65, truncate=1 / 0.65, mode='nearest')
    verts, faces, _, _ = marching_cubes(V, 0.5)
    x, y, z = verts[:, 1] * sp[1], verts[:, 0] * sp[0], verts[:, 2] * sp[2]
    ax.plot_trisurf(x, y, faces, z, color=color, alpha=alpha, shade=True, linewidth=0, antialiased=True)


def fig_render3d():
    """3D reconstruction of the same three cases: result, expert, overlay with the start-slice plane
    (panels 1-3, 4-6, 7-9)."""
    stem = RES / 'analyzeTest/panels/render3d_best_median_worst'
    for c, case in enumerate(load_cases()):
        ref, mask, sp = case['ref'].astype(bool), case['mask'].astype(bool), np.asarray(case['sp'], dtype=float)
        x, y, _ = np.nonzero(ref | mask)
        rx = slice(max(x.min() - 3, 0), x.max() + 4)
        ry = slice(max(y.min() - 3, 0), y.max() + 4)
        S, M = ref[rx, ry, :], mask[rx, ry, :]
        ny, nx = S.shape[:2]
        zp = (int(case['k0']) - int(case['z0']) + 1) * sp[2]
        for j, layers in enumerate([[(M, GREEN, 1)], [(S, '#c7c7cc', 1)], [(S, RED, 0.25), (M, GREEN, 0.85)]]):
            fig = plt.figure(figsize=(4, 4))
            ax = fig.add_subplot(projection='3d')
            for vol, col, a in layers:
                surface(ax, vol, sp, col, a)
            if j == 2:
                ax.plot_surface(np.array([[0, nx], [0, nx]]) * sp[1], np.array([[0, 0], [ny, ny]]) * sp[0],
                                np.full((2, 2), zp), color=BLUE, alpha=0.12, edgecolor=BLUE)
            ax.set_box_aspect((nx * sp[1], ny * sp[0], S.shape[2] * sp[2]))
            ax.view_init(elev=25, azim=-127.5)                          # as view(-37.5, 25) in MATLAB
            ax.set_xlabel('x (mm)')
            ax.set_ylabel('y (mm)')
            ax.set_zlabel('z (mm)')
            save(fig, stem, 3 * c + j + 1, plot=True)


def fig_pipeline():
    """Fig. 2: steps on the start slice (panels 1-5) and one propagation step (panels 1-5)."""
    s = load_mat(RES / 'pipelineSteps/pipeline_steps.mat')
    b = {k: np.asarray(s[k]).astype(bool) for k in
         ['threshold', 'grown', 'mask', 'ref', 'prev', 'marker', 'candidate', 'band', 'accepted', 'nextRef']}
    stem = RES / 'pipelineSteps/panels/pipeline_steps'
    fig, ax = show_slice(s['context'])                                   # slice, ROI and seeds
    x0, x1, y0, y1 = np.asarray(s['roiBox'], dtype=float)
    ax.add_patch(Rectangle((x0 - 1.5, y0 - 1.5), x1 - x0 + 1, y1 - y0 + 1, fill=False, edgecolor=YELLOW, lw=1.2))
    seeds(ax, s['seedsContext'])
    save(fig, stem, 1)
    for i, img in enumerate([s['normalised'], b['threshold'], b['grown'] + 0.4 * (b['threshold'] & ~b['grown'])], 2):
        fig, ax = show_slice(img)
        seeds(ax, s['seedsRoi'])
        save(fig, stem, i)
    fig, ax = show_slice(s['slice'])
    contour(ax, b['ref'], RED)
    contour(ax, b['mask'], GREEN)
    save(fig, stem, 5)

    stem = RES / 'pipelineSteps/panels/propagation_step'
    layers = [[('prev', YELLOW)], [('marker', CYAN)], [('candidate', MAGENTA)], None, [('nextRef', RED), ('accepted', GREEN)]]
    for i, ly in enumerate(layers, 1):
        fig, ax = show_slice(s['nextSlice'])
        if ly is None:                                                   # 1 mm constraint (yellow) and what is kept
            contour(ax, b['band'], YELLOW, lw=1.6)
            contour(ax, b['candidate'] & b['band'], GREEN)
        else:
            for key, col in ly:
                contour(ax, b[key], col)
        save(fig, stem, i)


FIGURES = {'modalities': (fig_modalities, 'compareModalities/per_patient.csv'),
           'ablation': (fig_ablation, 'ablationRobustness'),
           'test': (fig_test, 'analyzeTest/per_patient.csv'),
           'cases': (fig_cases, 'analyzeTest/cases_best_median_worst.mat'),
           'render3d': (fig_render3d, 'analyzeTest/cases_best_median_worst.mat'),
           'pipeline': (fig_pipeline, 'pipelineSteps/pipeline_steps.mat')}

if __name__ == '__main__':
    for name in sys.argv[1:] or FIGURES:
        fn, needs = FIGURES[name]
        if not (RES / needs).exists():
            print(f'{name}: manca results/{needs}, saltata (eseguire prima main.m)')
            continue
        fn()
        print(f'{name}: fatto')
