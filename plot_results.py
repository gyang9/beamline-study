#!/usr/bin/env python3
"""
Beamline Study: Plot energy and angular distributions.

Usage:
    python3 plot_results.py <energy_GeV> <material> <target_length_cm> <bfield_T> <det_distance_m>

Produces:
  - Target exit: energy spectrum + angular distribution (before magnet)
  - Detector: energy spectra at 11 transverse offsets (3x4)
  - Detector: angular distributions at 11 transverse offsets (3x4)
  - Individual figures for each offset
  - B-field proof: x-position distribution by charge sign at offset=0
"""

import sys
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

try:
    import pandas as pd
    HAS_PANDAS = True
except ImportError:
    HAS_PANDAS = False

# ---- Particle display config ----
PDG_LABELS = {
     2212: 'p',       -2212: r'$\bar{p}$',
      211: r'$\pi^+$',  -211: r'$\pi^-$', 111: r'$\pi^0$',
      321: r'$K^+$',    -321: r'$K^-$',
      -13: r'$\mu^+$',    13: r'$\mu^-$',
       11: r'$e^-$',     -11: r'$e^+$',
       22: r'$\gamma$',
     2112: 'n',       -2112: r'$\bar{n}$',
}

# PDG codes for charge classification
POSITIVE_PDGS = {2212, 211, 321, -13, -11}   # p, pi+, K+, mu+, e+
NEGATIVE_PDGS = {-2212, -211, -321, 13, 11}  # pbar, pi-, K-, mu-, e-
NEUTRAL_PDGS  = {111, 22, 2112, -2112}       # pi0, gamma, n, nbar

# 10 distinct (color, linestyle) pairs for the top particles
STYLE_CYCLE = [
    ('red',         '-'),
    ('blue',        '-'),
    ('green',       '-'),
    ('orange',      '-'),
    ('purple',      '-'),
    ('deepskyblue', '--'),
    ('darkred',     '--'),
    ('limegreen',   '--'),
    ('goldenrod',   '-.'),
    ('magenta',     '-.'),
]

MAX_PARTICLE_TYPES = 8  # show at most this many + "Other"


def _top_particles(pdg_array):
    """Return sorted list of (pdg_code, count) for top particle types."""
    unique, counts = np.unique(pdg_array, return_counts=True)
    order = np.argsort(-counts)
    return [(int(unique[i]), int(counts[i])) for i in order]


def _classify_charge(pdg):
    """Return +1, -1, or 0 for a PDG code based on charge."""
    if pdg in POSITIVE_PDGS:
        return +1
    elif pdg in NEGATIVE_PDGS:
        return -1
    elif pdg in NEUTRAL_PDGS:
        return 0
    else:
        # Nuclear fragments (PDG > 1e9) are positive; others unknown
        if abs(pdg) > 1000000000:
            return +1
        return 0  # default to neutral for unknowns


def load_csv(filename):
    """Load CSV. Returns dict with arrays or None."""
    if not os.path.isfile(filename):
        print(f"  [missing] {filename}")
        return None
    if HAS_PANDAS:
        df = pd.read_csv(filename)
        if df.empty:
            return None
        return {
            'pdg': df['pdg'].values,
            'KE_MeV': df['KE_MeV'].values,
            'x_mm': df['x_mm'].values,
            'px': df['px'].values,
            'py': df['py'].values,
            'pz': df['pz'].values,
        }
    else:
        data = np.genfromtxt(filename, delimiter=',', names=True,
                             dtype=None, encoding='utf-8')
        if data.size == 0:
            return None
        return {
            'pdg': data['pdg'],
            'KE_MeV': data['KE_MeV'],
            'x_mm': data['x_mm'].astype(float),
            'px': data['px'].astype(float),
            'py': data['py'].astype(float),
            'pz': data['pz'].astype(float),
        }


def _no_data(ax, title):
    ax.text(0.5, 0.5, 'No particles detected',
            ha='center', va='center', transform=ax.transAxes, fontsize=12)
    ax.set_title(title)


def plot_energy(ax, data, title):
    """Energy spectrum by particle type (top contributors + Other)."""
    if data is None or len(data['pdg']) == 0:
        _no_data(ax, title)
        ax.set_xlabel('Kinetic Energy [MeV]')
        ax.set_ylabel('Counts / bin')
        return

    pdg, KE = data['pdg'], data['KE_MeV']
    emax = max(KE.max() * 1.1, 100)
    bins = np.linspace(0, emax, 80)

    ranked = _top_particles(pdg)
    shown = ranked[:MAX_PARTICLE_TYPES]
    rest  = ranked[MAX_PARTICLE_TYPES:]

    for i, (p, n) in enumerate(shown):
        color, ls = STYLE_CYCLE[i % len(STYLE_CYCLE)]
        mask = pdg == p
        label = PDG_LABELS.get(p, f'PDG {p}')
        ax.hist(KE[mask], bins=bins, histtype='step', linewidth=1.6,
                color=color, linestyle=ls, label=f'{label} ({n})')

    if rest:
        other_mask = np.zeros(len(pdg), dtype=bool)
        n_other = 0
        for p, n in rest:
            other_mask |= (pdg == p)
            n_other += n
        ax.hist(KE[other_mask], bins=bins, histtype='step', linewidth=1.2,
                color='gray', linestyle=':', label=f'Other ({n_other})')

    ax.set_xlabel('Kinetic Energy [MeV]')
    ax.set_ylabel('Counts / bin')
    ax.set_title(title)
    ax.set_yscale('log')
    ax.set_ylim(bottom=0.5)
    ax.legend(fontsize=6, loc='upper right', ncol=2)


def plot_angle(ax, data, title):
    """Angular distribution (theta from beam axis) by particle type (top contributors + Other)."""
    if data is None or len(data['pdg']) == 0:
        _no_data(ax, title)
        ax.set_xlabel(r'$\theta$ [deg]')
        ax.set_ylabel('Counts / bin')
        return

    pdg = data['pdg']
    pz = np.clip(data['pz'], -1.0, 1.0)
    theta = np.degrees(np.arccos(pz))

    bins = np.linspace(0, 180, 90)

    ranked = _top_particles(pdg)
    shown = ranked[:MAX_PARTICLE_TYPES]
    rest  = ranked[MAX_PARTICLE_TYPES:]

    for i, (p, n) in enumerate(shown):
        color, ls = STYLE_CYCLE[i % len(STYLE_CYCLE)]
        mask = pdg == p
        label = PDG_LABELS.get(p, f'PDG {p}')
        ax.hist(theta[mask], bins=bins, histtype='step', linewidth=1.6,
                color=color, linestyle=ls, label=f'{label} ({n})')

    if rest:
        other_mask = np.zeros(len(pdg), dtype=bool)
        n_other = 0
        for p, n in rest:
            other_mask |= (pdg == p)
            n_other += n
        ax.hist(theta[other_mask], bins=bins, histtype='step', linewidth=1.2,
                color='gray', linestyle=':', label=f'Other ({n_other})')

    ax.set_xlabel(r'$\theta$ from beam axis [deg]')
    ax.set_ylabel('Counts / bin')
    ax.set_title(title)
    ax.set_yscale('log')
    ax.set_ylim(bottom=0.5)
    ax.legend(fontsize=6, loc='upper right', ncol=2)


def plot_bfield_proof(data, header, bfield, fname_out):
    """
    B-field proof: x-position distribution at detector (offset=0),
    separated by charge sign.

    With B in +y and beam in +z:
      F = q(v x B)  =>  positive charges bend to -x, negative to +x.
    This plot should show that asymmetry directly.
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    fig.suptitle(
        f'B-field Proof: Charge Separation at Detector (x=0)  --  '
        f'{header}, B={bfield} T\n'
        r'$\vec{B} = B_y\hat{y}$: positive charges $\rightarrow -x$, '
        r'negative charges $\rightarrow +x$',
        fontsize=12, y=1.0)

    if data is None or len(data['pdg']) == 0:
        for ax in axes:
            _no_data(ax, '')
        fig.savefig(fname_out, dpi=150, bbox_inches='tight')
        plt.close(fig)
        return

    pdg = data['pdg']
    x_mm = data['x_mm']

    # Classify each particle by charge
    charges = np.array([_classify_charge(int(p)) for p in pdg])

    mask_pos = charges > 0
    mask_neg = charges < 0
    mask_neu = charges == 0

    n_pos = mask_pos.sum()
    n_neg = mask_neg.sum()
    n_neu = mask_neu.sum()

    # ---- Left panel: x-position by charge sign ----
    ax = axes[0]
    xmin, xmax = x_mm.min(), x_mm.max()
    pad = max((xmax - xmin) * 0.05, 10)
    bins = np.linspace(xmin - pad, xmax + pad, 100)

    if n_pos > 0:
        ax.hist(x_mm[mask_pos], bins=bins, histtype='step', linewidth=2.0,
                color='red', label=f'q > 0 ({n_pos})')
    if n_neg > 0:
        ax.hist(x_mm[mask_neg], bins=bins, histtype='step', linewidth=2.0,
                color='blue', label=f'q < 0 ({n_neg})')
    if n_neu > 0:
        ax.hist(x_mm[mask_neu], bins=bins, histtype='step', linewidth=1.5,
                color='gray', linestyle='--', label=f'neutral ({n_neu})')

    ax.axvline(0, color='black', linestyle=':', linewidth=0.8, alpha=0.5)
    ax.set_xlabel('x position at detector [mm]')
    ax.set_ylabel('Counts / bin')
    ax.set_title('Hit x-position by charge sign')
    ax.set_yscale('log')
    ax.set_ylim(bottom=0.5)
    ax.legend(fontsize=9)

    # ---- Right panel: x-position by specific particle species ----
    ax2 = axes[1]
    ranked = _top_particles(pdg)
    shown = ranked[:6]
    for i, (p, n) in enumerate(shown):
        color, ls = STYLE_CYCLE[i % len(STYLE_CYCLE)]
        mask = pdg == p
        label = PDG_LABELS.get(p, f'PDG {p}')
        ax2.hist(x_mm[mask], bins=bins, histtype='step', linewidth=1.6,
                 color=color, linestyle=ls, label=f'{label} ({n})')

    ax2.axvline(0, color='black', linestyle=':', linewidth=0.8, alpha=0.5)
    ax2.set_xlabel('x position at detector [mm]')
    ax2.set_ylabel('Counts / bin')
    ax2.set_title('Hit x-position by particle species')
    ax2.set_yscale('log')
    ax2.set_ylim(bottom=0.5)
    ax2.legend(fontsize=8)

    plt.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(fname_out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'B-field proof figure: {fname_out}')


def load_neutrino_csv(filename):
    """Load neutrino CSV (has extra decay_z_mm column). Returns dict or None."""
    if not os.path.isfile(filename):
        print(f"  [missing] {filename}")
        return None
    if HAS_PANDAS:
        df = pd.read_csv(filename)
        if df.empty:
            return None
        d = {
            'pdg': df['pdg'].values,
            'KE_MeV': df['KE_MeV'].values,
            'x_mm': df['x_mm'].values,
            'y_mm': df['y_mm'].values,
            'px': df['px'].values,
            'py': df['py'].values,
            'pz': df['pz'].values,
            'decay_z_mm': df['decay_z_mm'].values,
        }
        if 'theta_mrad' in df.columns:
            d['theta_mrad'] = df['theta_mrad'].values
        return d
    else:
        data = np.genfromtxt(filename, delimiter=',', names=True,
                             dtype=None, encoding='utf-8')
        if data.size == 0:
            return None
        d = {
            'pdg': data['pdg'],
            'KE_MeV': data['KE_MeV'],
            'x_mm': data['x_mm'].astype(float),
            'y_mm': data['y_mm'].astype(float),
            'px': data['px'].astype(float),
            'py': data['py'].astype(float),
            'pz': data['pz'].astype(float),
            'decay_z_mm': data['decay_z_mm'].astype(float),
        }
        if 'theta_mrad' in data.dtype.names:
            d['theta_mrad'] = data['theta_mrad'].astype(float)
        return d


NU_LABELS = {
     14: r'$\nu_\mu$',    -14: r'$\bar{\nu}_\mu$',
     12: r'$\nu_e$',      -12: r'$\bar{\nu}_e$',
     16: r'$\nu_\tau$',   -16: r'$\bar{\nu}_\tau$',
}

NU_COLORS = {
     14: 'blue',     -14: 'deepskyblue',
     12: 'red',      -12: 'orange',
     16: 'green',    -16: 'limegreen',
}


def plot_neutrino_flux(data, header, n_events, fname_out):
    """
    Neutrino flux figure: energy spectrum, angular distribution,
    decay vertex z, and radial position at scorer.
    """
    fig, axes = plt.subplots(2, 2, figsize=(14, 11))
    fig.suptitle(
        f'Neutrino Production  --  {header}',
        fontsize=13, y=0.98)

    if data is None or len(data['pdg']) == 0:
        for row in axes:
            for ax in row:
                _no_data(ax, '')
        ax_info = axes[1][1]
        ax_info.clear()
        ax_info.text(0.5, 0.5,
                     f'No neutrinos detected in {n_events} events.\n'
                     'Try increasing statistics or decay pipe length.',
                     ha='center', va='center', transform=ax_info.transAxes,
                     fontsize=12)
        fig.savefig(fname_out, dpi=150, bbox_inches='tight')
        plt.close(fig)
        print(f'Neutrino flux figure: {fname_out}  (no data)')
        return

    pdg = data['pdg']
    KE = data['KE_MeV']
    pz = np.clip(data['pz'], -1.0, 1.0)
    theta_mrad = np.degrees(np.arccos(pz)) * 1000 / 57.2958  # convert deg to mrad
    # More directly: theta_rad = arccos(pz), theta_mrad = theta_rad * 1000
    theta_mrad = np.arccos(pz) * 1000.0
    decay_z_m = data['decay_z_mm'] / 1000.0
    r_mm = np.sqrt(data['x_mm']**2 + data['y_mm']**2)

    # Get unique flavors present
    flavors = sorted(set(int(p) for p in pdg), key=lambda x: (-abs(x), x))

    total = len(pdg)

    # ---- Top-left: Energy spectrum by flavor ----
    ax = axes[0][0]
    emax = max(KE.max() * 1.1, 100)
    ebins = np.linspace(0, emax, 60)
    for flav in flavors:
        mask = pdg == flav
        n = mask.sum()
        label = NU_LABELS.get(flav, f'PDG {flav}')
        color = NU_COLORS.get(flav, 'gray')
        ax.hist(KE[mask], bins=ebins, histtype='step', linewidth=2.0,
                color=color, label=f'{label} ({n})')
    ax.set_xlabel('Neutrino Energy [MeV]')
    ax.set_ylabel('Counts / bin')
    ax.set_title('Energy Spectrum')
    ax.set_yscale('log')
    ax.set_ylim(bottom=0.5)
    ax.legend(fontsize=9)

    # ---- Top-right: Angular distribution (mrad from beam) ----
    ax = axes[0][1]
    tmax = theta_mrad.max() * 1.05
    tbins = np.linspace(0, tmax, 60)
    for flav in flavors:
        mask = pdg == flav
        n = mask.sum()
        label = NU_LABELS.get(flav, f'PDG {flav}')
        color = NU_COLORS.get(flav, 'gray')
        ax.hist(theta_mrad[mask], bins=tbins, histtype='step', linewidth=2.0,
                color=color, label=f'{label} ({n})')
    ax.set_xlabel(r'$\theta$ from beam axis [mrad]')
    ax.set_ylabel('Counts / bin')
    ax.set_title('Angular Distribution')
    ax.set_yscale('log')
    ax.set_ylim(bottom=0.5)
    ax.legend(fontsize=9)

    # ---- Bottom-left: Decay vertex z ----
    ax = axes[1][0]
    zmin, zmax = decay_z_m.min(), decay_z_m.max()
    zbins = np.linspace(max(zmin, 0), zmax * 1.05, 60)
    for flav in flavors:
        mask = pdg == flav
        label = NU_LABELS.get(flav, f'PDG {flav}')
        color = NU_COLORS.get(flav, 'gray')
        ax.hist(decay_z_m[mask], bins=zbins, histtype='step', linewidth=2.0,
                color=color, label=label)
    ax.set_xlabel('Decay vertex z [m]')
    ax.set_ylabel('Counts / bin')
    ax.set_title('Parent Decay Position Along Beamline')
    ax.legend(fontsize=9)

    # ---- Bottom-right: Summary stats ----
    ax = axes[1][1]
    ax.axis('off')
    lines = [f'Total neutrinos: {total}  (from {n_events} beam events)']
    lines.append(f'Rate: {total/n_events:.4f} nu / beam event')
    lines.append('')
    for flav in flavors:
        mask = pdg == flav
        n = mask.sum()
        label = NU_LABELS.get(flav, f'PDG {flav}')
        mean_E = KE[mask].mean() if n > 0 else 0
        lines.append(f'{label:>20s}: {n:6d}  ({100*n/total:5.1f}%)  '
                      f'<E> = {mean_E:.0f} MeV')
    text = '\n'.join(lines)
    ax.text(0.05, 0.95, text, transform=ax.transAxes, fontsize=11,
            verticalalignment='top', fontfamily='monospace')
    ax.set_title('Summary')

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(fname_out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'Neutrino flux figure: {fname_out}')


# ---- Auto-detect offsets from CSV files ----

def detect_offsets(energy, material, target_len, bfield, det_dist):
    """Find detector offset CSV files and extract offset values."""
    import glob, re
    pattern = (f'beamline_E{energy}GeV_{material}'
               f'_L{target_len}cm_B{bfield}'
               f'T_D{det_dist}m_X*m.csv')
    files = glob.glob(pattern)
    offsets = []
    regex = re.compile(r'_X([+-]?\d+\.?\d*)m\.csv$')
    for f in files:
        m = regex.search(f)
        if m:
            val = float(m.group(1))
            offsets.append(int(val) if val == int(val) else val)
    offsets.sort()
    return offsets


# ---- Main ----

def main():
    if len(sys.argv) < 6:
        print("Usage: plot_results.py <energy_GeV> <material> "
              "<target_length_cm> <bfield_T> <det_distance_m>")
        sys.exit(1)

    energy     = sys.argv[1]
    material   = sys.argv[2]
    target_len = sys.argv[3]
    bfield     = sys.argv[4]
    det_dist   = sys.argv[5]

    # Auto-detect offsets from existing CSV files
    offsets = detect_offsets(energy, material, target_len, bfield, det_dist)
    n_offsets = len(offsets)
    if n_offsets == 0:
        print(f'No detector CSV files found for E={energy} GeV, {material}, '
              f'L={target_len} cm, B={bfield} T, D={det_dist} m')
        sys.exit(1)
    print(f'Found {n_offsets} offset(s): {offsets}')

    header = f'{energy} GeV p on {material}, L={target_len} cm'

    # ============================================================
    # 1) TARGET EXIT plots (energy + angle, before magnet)
    # ============================================================
    tgt_file = f'beamline_E{energy}GeV_{material}_L{target_len}cm_target.csv'
    tgt_data = load_csv(tgt_file)

    fig_t, (ax_e, ax_a) = plt.subplots(1, 2, figsize=(14, 5.5))
    fig_t.suptitle(f'Particles Exiting Target  —  {header}', fontsize=13, y=0.98)
    plot_energy(ax_e, tgt_data, 'Energy spectrum at target exit')
    plot_angle(ax_a, tgt_data, 'Angular distribution at target exit')
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    tgt_fig_name = f'beamline_E{energy}GeV_{material}_L{target_len}cm_target.png'
    fig_t.savefig(tgt_fig_name, dpi=150, bbox_inches='tight')
    plt.close(fig_t)
    print(f'Target exit figure: {tgt_fig_name}')

    # ============================================================
    # 2) DETECTOR energy spectra (grid, one per offset)
    # ============================================================
    if n_offsets > 1:
        ncols = min(4, n_offsets)
        nrows = (n_offsets + ncols - 1) // ncols

        fig_de, axes_de = plt.subplots(nrows, ncols, figsize=(6*ncols, 5*nrows))
        if nrows == 1 and ncols == 1:
            axes_de = np.array([[axes_de]])
        elif nrows == 1:
            axes_de = axes_de[np.newaxis, :]
        elif ncols == 1:
            axes_de = axes_de[:, np.newaxis]

        fig_de.suptitle(
            f'Detector Energy Spectra  —  {header}, B={bfield} T, '
            f'det {det_dist} m downstream', fontsize=13, y=0.98)

        for idx, off in enumerate(offsets):
            ax = axes_de[idx // ncols][idx % ncols]
            fname = (f'beamline_E{energy}GeV_{material}'
                     f'_L{target_len}cm_B{bfield}'
                     f'T_D{det_dist}m_X{off}m.csv')
            det_data = load_csv(fname)
            plot_energy(ax, det_data, f'x-offset = {off} m')

        for idx in range(n_offsets, nrows * ncols):
            axes_de[idx // ncols][idx % ncols].set_visible(False)

        plt.tight_layout(rect=[0, 0, 1, 0.95])
        de_name = f'beamline_scan_energy_E{energy}GeV_{material}_L{target_len}cm_B{bfield}T.png'
        fig_de.savefig(de_name, dpi=150, bbox_inches='tight')
        plt.close(fig_de)
        print(f'Detector energy scan: {de_name}')

        # ============================================================
        # 3) DETECTOR angular distributions (grid, one per offset)
        # ============================================================
        fig_da, axes_da = plt.subplots(nrows, ncols, figsize=(6*ncols, 5*nrows))
        if nrows == 1 and ncols == 1:
            axes_da = np.array([[axes_da]])
        elif nrows == 1:
            axes_da = axes_da[np.newaxis, :]
        elif ncols == 1:
            axes_da = axes_da[:, np.newaxis]

        fig_da.suptitle(
            f'Detector Angular Distributions  —  {header}, B={bfield} T, '
            f'det {det_dist} m downstream', fontsize=13, y=0.98)

        for idx, off in enumerate(offsets):
            ax = axes_da[idx // ncols][idx % ncols]
            fname = (f'beamline_E{energy}GeV_{material}'
                     f'_L{target_len}cm_B{bfield}'
                     f'T_D{det_dist}m_X{off}m.csv')
            det_data = load_csv(fname)
            plot_angle(ax, det_data, f'x-offset = {off} m')

        for idx in range(n_offsets, nrows * ncols):
            axes_da[idx // ncols][idx % ncols].set_visible(False)

        plt.tight_layout(rect=[0, 0, 1, 0.95])
        da_name = f'beamline_scan_angle_E{energy}GeV_{material}_L{target_len}cm_B{bfield}T.png'
        fig_da.savefig(da_name, dpi=150, bbox_inches='tight')
        plt.close(fig_da)
        print(f'Detector angle scan:  {da_name}')

    # ============================================================
    # 4) Individual figures (energy + angle per offset)
    # ============================================================
    for off in offsets:
        fname = (f'beamline_E{energy}GeV_{material}'
                 f'_L{target_len}cm_B{bfield}'
                 f'T_D{det_dist}m_X{off}m.csv')
        det_data = load_csv(fname)

        fig_i, (ax_ie, ax_ia) = plt.subplots(1, 2, figsize=(14, 5.5))
        fig_i.suptitle(f'Detector at x = {off} m  —  {header}, B={bfield} T',
                       fontsize=12, y=0.98)
        plot_energy(ax_ie, det_data, 'Energy spectrum')
        plot_angle(ax_ia, det_data, 'Angular distribution')
        plt.tight_layout(rect=[0, 0, 1, 0.93])

        ind_name = f'beamline_E{energy}GeV_{material}_B{bfield}T_offset_{off}m.png'
        fig_i.savefig(ind_name, dpi=150, bbox_inches='tight')
        plt.close(fig_i)
        print(f'  Individual: {ind_name}')

    # ============================================================
    # 5) B-FIELD PROOF: x-position by charge sign (closest to offset=0)
    # ============================================================
    best_off = min(offsets, key=lambda x: abs(x))
    det0_fname = (f'beamline_E{energy}GeV_{material}'
                  f'_L{target_len}cm_B{bfield}'
                  f'T_D{det_dist}m_X{best_off}m.csv')
    det0_data = load_csv(det0_fname)
    proof_name = f'beamline_bfield_proof_E{energy}GeV_{material}_B{bfield}T.png'
    plot_bfield_proof(det0_data, header, bfield, proof_name)

    # ============================================================
    # 6) NEUTRINO FLUX: energy, angle, decay vertex, summary
    # ============================================================
    nu_fname = f'beamline_E{energy}GeV_{material}_L{target_len}cm_neutrinos.csv'
    nu_data = load_neutrino_csv(nu_fname)
    # n_events for rate: count unique event IDs in target data
    n_evt_approx = 10000
    if tgt_data is not None:
        tgt_full = None
        if HAS_PANDAS:
            try:
                tgt_full = pd.read_csv(tgt_file)
                n_evt_approx = tgt_full['event'].nunique()
            except Exception:
                pass
    nu_fig_name = f'beamline_neutrino_flux_E{energy}GeV_{material}_L{target_len}cm.png'
    plot_neutrino_flux(nu_data, header, n_evt_approx, nu_fig_name)


if __name__ == '__main__':
    main()
