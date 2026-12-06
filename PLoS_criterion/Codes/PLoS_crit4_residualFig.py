"""Step-by-step illustration of the partial Spearman correlations (analysis 3)
for each criterion source (c_SDT, c_NOM).

Inputs (from PLoS_criterion/Outputs):
  PLoS_crit_summary.csv       per-observer criterion values (notes column)
  PLoS_crit3_partialCorr.mat  per-observer asymmetry medians (res.S0.x_med, y_med)
Outputs (PLoS_criterion/Figures): cSDT_residual.png, cNOM_residual.png

Partial rho = Pearson r of rank residuals after regressing each variable on
rank(criterion difference); p from a Freedman-Lane permutation on ranks
(1e4 permutations). Tails follow analysis 3: gain one-tailed (positive),
additive noise two-tailed. For c_SDT the p values are taken from the MATLAB
analysis 3 (PLoS_crit3_partialCorr.mat); for c_NOM they are computed here.
"""
import csv, re, sys, os, numpy as np, scipy.io as sio
from scipy.stats import rankdata, pearsonr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

root = sys.argv[1] if len(sys.argv) > 1 else '.'
out_dir, fig_dir = os.path.join(root, 'Outputs'), os.path.join(root, 'Figures')
subj = ['YK','SP','SX','LS','RE','MD','HL','FH','HA','DT','DU','SR']
names = {'HVA': ('HM','VM'), 'VMA': ('LVM','UVM')}
ylab = {0: 'ORI gain', 1: 'additive noise'}   # short names used in every label (ORI = orientation)
# Location schematics of the paper (Figure 9), drawn at the left of each row
icon_dir = os.path.join(os.path.dirname(os.path.abspath(root)), 'Figures', 'Schematic', 'Size_sz100')
icons = {'HVA': 'L67-1ecc_full.png', 'VMA': 'L53-1ecc_full.png'}
import matplotlib.image as mpimg
tails = {0: 'right', 1: 'both'}

def load_crit(src):
    crit = {'HVA': {}, 'VMA': {}}
    for r in csv.DictReader(open(os.path.join(out_dir, 'PLoS_crit_summary.csv'))):
        if r['analysis'] == f'2_x_perObserver_{src}':
            v = [float(x) for x in re.findall(r'= (-?[\d.]+)', r['notes'])]
            crit['HVA' if 'HVA' in r['measure'] else 'VMA'][r['observer']] = v[0] - v[1]
    return crit

def resid(a, b):
    Z = np.c_[np.ones_like(b), b]
    return a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]

def partial_p(rx, ry, rz, tail, nPerm=10000, seed=1):
    ex = resid(rx, rz); Z = np.c_[np.ones_like(rz), rz]
    ry_hat = Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]; ey = ry - ry_hat
    obs = pearsonr(ex, ey)[0]; rng = np.random.default_rng(seed)
    perm = np.empty(nPerm)
    for i in range(nPerm):
        perm[i] = pearsonr(ex, resid(ry_hat + ey[rng.permutation(len(ey))], rz))[0]
    if tail == 'right': p = (np.sum(perm >= obs) + 1) / (nPerm + 1)
    else: p = (np.sum(np.abs(perm) >= abs(obs)) + 1) / (nPerm + 1)
    return obs, p

# Label colours: CS asymmetry and the measure's asymmetry keep one colour each across steps 0-3
C_CS, C_Y = '#d95f02', '#1b7837'
C_RES = '#b34a3c'   # residuals: bars in steps 1-2 and the dots of step 3
# Panel titles: first row only (they apply to every row), bold, raised above the axes
TITLE = dict(fontsize=11.5, fontweight='bold', pad=22)

def set_labels(ax, xl, yl, cx, cy):
    ax.set_xlabel(xl, fontsize=10, color=cx); ax.set_ylabel(yl, fontsize=10, color=cy)

def draw_asym(ax, x, y, S0, nBoot=10000, seed=2):
    """fxn_drawCorrAsym style without the observers' error bars: black observer dots, grey
    least-squares line with 68% bootstrap band, open square = group mean with 68% bootstrap
    bars, dashed zero lines, rho CI and permutation p (from MATLAB analysis 3) lower left.
    The band and the group mean bootstrap use numpy (seed 2), so they are close to but not
    bit-identical with MATLAB's; the statistics text is MATLAB's."""
    n = len(x); rng = np.random.default_rng(seed)
    ind = rng.integers(0, n, size=(nBoot, n))
    xl = np.linspace(x.min(), x.max(), 200)
    fits = np.full((nBoot, xl.size), np.nan)
    for i in range(nBoot):
        xi, yi = x[ind[i]], y[ind[i]]
        if np.unique(xi).size >= 2: fits[i] = np.polyval(np.polyfit(xi, yi, 1), xl)
    lo, hi = np.nanpercentile(fits, [16, 84], axis=0)
    gx, gy = x[ind].mean(1), y[ind].mean(1)
    ax.fill_between(xl, lo, hi, color='0.6', alpha=0.2, lw=0)
    ax.plot(xl, np.polyval(np.polyfit(x, y, 1), xl), color='k', lw=2)
    ax.axhline(0, color='0.5', ls='--', lw=1); ax.axvline(0, color='0.5', ls='--', lw=1)
    ax.plot(x, y, 'o', mfc='k', mec='w', ms=7, mew=1)
    mx, my = np.median(gx), np.median(gy)
    ex = np.abs(np.percentile(gx, [16, 84]) - mx)[:, None]; ey = np.abs(np.percentile(gy, [16, 84]) - my)[:, None]
    ax.errorbar(mx, my, xerr=ex, yerr=ey, fmt='none', ecolor='k', elinewidth=2.5, capsize=0)
    ax.plot(mx, my, 's', mfc='w', mec='k', ms=8, mew=1.5)
    yr = y.max() - y.min(); xr = max(x.max(), 0) - min(x.min(), 0)
    ax.set_ylim(min(y.min(), 0) - 0.45*yr, max(y.max(), 0) + 0.10*yr)
    ax.set_xlim(min(x.min(), 0) - 0.10*xr, max(x.max(), 0) + 0.10*xr)
    ax.text(0.03, 0.03, f'$\\rho_{{{S0.CI_level*100:.0f}}}$ = [{S0.rho_lb:+.2f}, {S0.rho_ub:+.2f}]\np = {S0.p:.3f}',
            transform=ax.transAxes, fontsize=10, va='bottom', ha='left')
    for sp in ('top', 'right'): ax.spines[sp].set_visible(True)
    ax.tick_params(labelsize=9)

m = sio.loadmat(os.path.join(out_dir, 'PLoS_crit3_partialCorr.mat'), squeeze_me=True, struct_as_record=False)
res = m['res']
for src, label, unit in [('cSDT', 'c$_{SDT}$', 'z units'), ('cNOM', 'c$_{NOM}$', 'a.u.')]:
    crit = load_crit(src)
    fig, axs = plt.subplots(4, 4, figsize=(15, 14.5)); row = 0; rowInfo = []
    for ia, asym in enumerate(['HVA', 'VMA']):
        z = np.array([crit[asym][s] for s in subj])
        for it in range(2):
            e = res[ia, it]; x, y = e.S0.x_med, e.S0.y_med
            rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
            ex, ey = resid(rx, rz), resid(ry, rz)
            rp, pp = partial_p(rx, ry, rz, tails[it])
            if src == 'cSDT': pp = e.SP.p   # use MATLAB analysis-3 p so values match Appendix E
            A, B = names[asym]
            xl_c = f'Criterion difference\n({label} {A} − {B}, {unit})'
            ycap = ylab[it][0].upper() + ylab[it][1:]
            rowInfo.append((asym, ylab[it]))
            # Step 0: the paper's asymmetry correlation, drawn as fxn_drawCorrAsym draws it
            # (without the observers' error bars); statistics from analysis 3 (MATLAB)
            draw_asym(axs[row, 0], x, y, e.S0)
            if row == 0: axs[row, 0].set_title('Step 0: original correlation', **TITLE)
            set_labels(axs[row, 0], f'{asym} of contrast sensitivity (%)', f'{asym} of {ylab[it]} (%)', C_CS, C_Y)
            # Steps 1-3 on ranks (partial Spearman)
            panels = [
                (rz, rx, None, 'Step 1: predict CS asymmetry\nfrom criterion; keep residual',
                 xl_c, f'CS {asym}', 'k', C_CS),
                (rz, ry, None, 'Step 2: predict gain or noise asymmetry\nfrom criterion; keep residual',
                 xl_c, f'{ycap} {asym}', 'k', C_Y),
                (ex, ey, f'$\\rho$ = {rp:.2f}\np = {pp:.3f}', 'Step 3: correlate residuals (partial correlation)',
                 f'CS {asym} not explained\nby criterion',
                 f'{ycap} {asym} not\nexplained by criterion', C_CS, C_Y)]
            for j, (px, py, txt, tt, xl, yl, cx, cy) in enumerate(panels, start=1):
                ax = axs[row, j]
                b = np.polyfit(px, py, 1); xx = np.linspace(px.min(), px.max(), 10)
                if j in (1, 2):
                    fit = np.polyval(b, px)
                    for k in range(len(px)):
                        ax.plot([px[k], px[k]], [fit[k], py[k]], color=C_RES, lw=1.2, zorder=1)
                ax.plot(xx, np.polyval(b, xx), color='k', lw=2, zorder=2)
                ax.scatter(px, py, s=46, color=C_RES if j == 3 else '#222', edgecolor='white', lw=1.2, zorder=3)
                if row == 0: ax.set_title(tt if j < 3 else 'Step 3: correlate residuals\n(partial correlation)', **TITLE)
                set_labels(ax, xl, yl, cx, cy)
                if j == 3:
                    ax.axhline(0, color='0.5', ls='--', lw=1, zorder=0); ax.axvline(0, color='0.5', ls='--', lw=1, zorder=0)
                    yr = py.max() - py.min(); ax.set_ylim(py.min() - 0.45*yr, py.max() + 0.10*yr)   # headroom for the text
                    ax.text(0.03, 0.03, f'partial {txt}', transform=ax.transAxes, fontsize=10, va='bottom', ha='left')
                for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
                ax.tick_params(labelsize=9)
            print(src, asym, ylab[it], f'partial={rp:.2f} p={pp:.3f} (saved cSDT partial={e.SP.rho_obs:.2f}, p={e.SP.p:.3f})')
            row += 1
    fig.suptitle(f'Partial Spearman correlation controlling for the {label} difference, step by step '
                 f'(n = 12 observers; steps 1–3 are on ranks)', fontsize=13)
    fig.tight_layout(rect=[0.10, 0, 1, 0.97], h_pad=2.2, w_pad=1.5)
    # Row labels: the asymmetry's location schematic with "CS vs <measure>" below it
    W, H = fig.get_size_inches(); wI = 0.065; hI = wI * W / H
    for r, (asym, meas) in enumerate(rowInfo):
        pz = axs[r, 0].get_position(); yc = pz.y0 + pz.height / 2
        axI = fig.add_axes([0.012, yc - hI / 2 + 0.02, wI, hI])
        axI.imshow(mpimg.imread(os.path.join(icon_dir, icons[asym]))); axI.axis('off')
        fig.text(0.012 + wI / 2, yc - hI / 2 + 0.012, f'CS vs\n{meas}', ha='center', va='top',
                 fontsize=11.5, fontweight='bold')
    fig.savefig(os.path.join(fig_dir, f'{src}_residual.png'), dpi=160); plt.close(fig)
