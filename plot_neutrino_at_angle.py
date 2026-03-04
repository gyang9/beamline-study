#!/usr/bin/env python3
"""
Neutrino flux at a given angle and distance.

Usage:
    python3 plot_neutrino_at_angle.py <neutrino_csv> <max_angle_mrad> <distance_m> [n_protons]

Example:
    python3 plot_neutrino_at_angle.py beamline_E2.5GeV_Be_L10cm_neutrinos.csv 50 100
    python3 plot_neutrino_at_angle.py beamline_E2.5GeV_Be_L10cm_neutrinos.csv 50 100 10000

Computes nu/cm^2/proton within a cone of half-angle <max_angle_mrad> at <distance_m>.
If n_protons is not given, it is estimated from max(event_id)+1 in the CSV.
Plots energy spectrum in nu/cm^2/MeV/proton, angular distribution, cumulative flux.
"""

import sys
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

NU_LABELS = {
     14: r'$\nu_\mu$',    -14: r'$\bar{\nu}_\mu$',
     12: r'$\nu_e$',      -12: r'$\bar{\nu}_e$',
     16: r'$\nu_\tau$',   -16: r'$\bar{\nu}_\tau$',
}
NU_COLORS = {
     14: 'blue',    -14: 'cyan',
     12: 'red',     -12: 'orange',
     16: 'green',   -16: 'lime',
}


def main():
    if len(sys.argv) < 4:
        print("Usage: plot_neutrino_at_angle.py <neutrino_csv> <max_angle_mrad> <distance_m> [n_protons]")
        print("\nComputes neutrino flux [nu/cm^2/proton] within a cone of")
        print("half-angle <max_angle_mrad> at distance <distance_m> from target.")
        print("If n_protons is omitted, estimated from max(event_id)+1 in the CSV.")
        sys.exit(1)

    csv_file = sys.argv[1]
    theta_max_mrad = float(sys.argv[2])
    distance_m = float(sys.argv[3])

    if not os.path.isfile(csv_file):
        print(f"File not found: {csv_file}")
        sys.exit(1)

    df = pd.read_csv(csv_file)
    if df.empty:
        print("No neutrinos in file.")
        sys.exit(1)

    # n_protons: use CLI arg if given, else estimate from max event ID
    if len(sys.argv) >= 5:
        n_protons = int(sys.argv[4])
        print(f"Loaded {len(df)} neutrinos, n_protons = {n_protons} (from CLI)")
    else:
        n_protons = df['event'].max() + 1
        print(f"Loaded {len(df)} neutrinos, n_protons = {n_protons} (estimated from max event ID)")

    # Compute theta if not in CSV (backward compat)
    if 'theta_mrad' not in df.columns:
        pz_clamp = df['pz'].clip(-1.0, 1.0)
        df['theta_mrad'] = np.arccos(pz_clamp) * 1000.0

    # ---- Selection: neutrinos within cone ----
    theta_max_rad = theta_max_mrad / 1000.0
    sel = df[df['theta_mrad'] <= theta_max_mrad]
    n_sel = len(sel)

    # ---- Flux calculation ----
    # Area of disk at distance d with radius r = d * tan(theta_max)
    distance_cm = distance_m * 100.0
    radius_cm = distance_cm * np.tan(theta_max_rad)
    area_cm2 = np.pi * radius_cm**2

    total_flux = n_sel / (n_protons * area_cm2) if area_cm2 > 0 else 0.0

    print(f"\nAngle cut    : theta < {theta_max_mrad} mrad")
    print(f"Distance     : {distance_m} m")
    print(f"Cone radius  : {radius_cm/100:.3f} m = {radius_cm:.1f} cm")
    print(f"Cone area    : {area_cm2:.2f} cm^2 = {area_cm2/1e4:.4f} m^2")
    print(f"Selected     : {n_sel} / {len(df)} neutrinos")
    print(f"Total flux   : {total_flux:.4e} nu/cm^2/proton")

    # ---- Flavors ----
    flavors = sorted(df['pdg'].unique(), key=lambda x: (-abs(x), x))
    flavors_sel = sorted(sel['pdg'].unique(), key=lambda x: (-abs(x), x)) if n_sel > 0 else []

    print(f"\nFlux by flavor:")
    for flav in flavors:
        n_f = (sel['pdg'] == flav).sum()
        flux_f = n_f / (n_protons * area_cm2) if area_cm2 > 0 else 0.0
        label = NU_LABELS.get(flav, f'PDG {flav}')
        print(f"  {label:>20s}: {n_f:6d}  flux = {flux_f:.4e} nu/cm^2/proton")

    # ---- Plotting ----
    fig, axes = plt.subplots(2, 2, figsize=(14, 11))
    basename = os.path.splitext(os.path.basename(csv_file))[0]
    fig.suptitle(
        f'Neutrino Flux within {theta_max_mrad} mrad at {distance_m} m\n'
        f'{basename}',
        fontsize=13, y=0.98)

    # ---- Top-left: Energy spectrum in flux units [nu/cm^2/MeV/proton] ----
    ax = axes[0][0]
    if n_sel > 0:
        emax = sel['KE_MeV'].max() * 1.1
        ebins = np.linspace(0, max(emax, 50), 50)
        bin_width = ebins[1] - ebins[0]
        flux_scale = 1.0 / (n_protons * area_cm2 * bin_width) if area_cm2 > 0 else 0

        for flav in flavors_sel:
            mask = sel['pdg'] == flav
            n_f = mask.sum()
            label = NU_LABELS.get(flav, f'PDG {flav}')
            color = NU_COLORS.get(flav, 'gray')
            ax.hist(sel.loc[mask, 'KE_MeV'], bins=ebins, weights=np.full(n_f, flux_scale),
                    histtype='step', linewidth=2.0, color=color,
                    label=f'{label} ({n_f})')
        ax.legend(fontsize=9)
        ax.set_yscale('log')
        ax.set_ylim(bottom=flux_scale * 0.3)
    else:
        ax.text(0.5, 0.5, 'No neutrinos in cone', ha='center', va='center',
                transform=ax.transAxes, fontsize=12)
    ax.set_xlabel('Neutrino Energy [MeV]')
    ax.set_ylabel(r'$\nu$ / cm$^2$ / MeV / proton')
    ax.set_title('Energy Spectrum (flux units)')

    # ---- Top-right: Angular distribution of ALL neutrinos, cone highlighted ----
    ax = axes[0][1]
    all_theta = df['theta_mrad'].values
    tmax = min(all_theta.max() * 1.05, 3200)
    tbins = np.linspace(0, tmax, 80)
    for flav in flavors:
        mask = df['pdg'] == flav
        label = NU_LABELS.get(flav, f'PDG {flav}')
        color = NU_COLORS.get(flav, 'gray')
        ax.hist(all_theta[mask], bins=tbins, histtype='step', linewidth=1.5,
                color=color, label=label)
    ax.axvline(theta_max_mrad, color='red', linestyle='--', linewidth=2,
               label=f'cut = {theta_max_mrad} mrad')
    ax.set_xlabel(r'$\theta$ from beam axis [mrad]')
    ax.set_ylabel('Counts / bin')
    ax.set_title('Angular Distribution (all neutrinos)')
    ax.set_yscale('log')
    ax.set_ylim(bottom=0.5)
    ax.legend(fontsize=8)

    # ---- Bottom-left: Cumulative flux vs cone angle ----
    ax = axes[1][0]
    angle_scan = np.linspace(1, min(tmax, 500), 200)
    cum_flux_total = np.zeros_like(angle_scan)
    for i, theta_cut in enumerate(angle_scan):
        n_in = (all_theta <= theta_cut).sum()
        r_cm = distance_cm * np.tan(theta_cut / 1000.0)
        a_cm2 = np.pi * r_cm**2
        cum_flux_total[i] = n_in / (n_protons * a_cm2) if a_cm2 > 0 else 0

    ax.plot(angle_scan, cum_flux_total, 'b-', linewidth=2, label='all flavors')

    # Per flavor
    for flav in flavors:
        flav_theta = all_theta[df['pdg'] == flav]
        cum_f = np.zeros_like(angle_scan)
        for i, theta_cut in enumerate(angle_scan):
            n_in = (flav_theta <= theta_cut).sum()
            r_cm = distance_cm * np.tan(theta_cut / 1000.0)
            a_cm2 = np.pi * r_cm**2
            cum_f[i] = n_in / (n_protons * a_cm2) if a_cm2 > 0 else 0
        label = NU_LABELS.get(flav, f'PDG {flav}')
        color = NU_COLORS.get(flav, 'gray')
        ax.plot(angle_scan, cum_f, color=color, linewidth=1.2, linestyle='--', label=label)

    ax.axvline(theta_max_mrad, color='red', linestyle=':', linewidth=1.5)
    ax.set_xlabel('Cone half-angle [mrad]')
    ax.set_ylabel(r'$\nu$ / cm$^2$ / proton')
    ax.set_title(f'Cumulative Flux vs Cone Angle (at {distance_m} m)')
    ax.set_yscale('log')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # ---- Bottom-right: Summary table ----
    ax = axes[1][1]
    ax.axis('off')
    lines = []
    lines.append(f'File: {os.path.basename(csv_file)}')
    lines.append(f'Protons on target : {n_protons}')
    lines.append(f'Total neutrinos   : {len(df)}')
    lines.append(f'Rate              : {len(df)/n_protons:.4f} nu/proton')
    lines.append('')
    lines.append(f'Angle cut         : theta < {theta_max_mrad} mrad')
    lines.append(f'Distance          : {distance_m} m')
    lines.append(f'Cone radius       : {radius_cm/100:.3f} m')
    lines.append(f'Cone area         : {area_cm2:.2f} cm^2')
    lines.append(f'Selected          : {n_sel} neutrinos')
    lines.append('')
    lines.append(f'TOTAL FLUX        : {total_flux:.4e} nu/cm^2/proton')
    lines.append('')
    for flav in flavors:
        n_f = (sel['pdg'] == flav).sum() if n_sel > 0 else 0
        flux_f = n_f / (n_protons * area_cm2) if area_cm2 > 0 else 0.0
        label = NU_LABELS.get(flav, f'PDG {flav}')
        mean_E = sel.loc[sel['pdg'] == flav, 'KE_MeV'].mean() if n_f > 0 else 0
        lines.append(f'{label:>12s}: {n_f:5d}  {flux_f:.3e} nu/cm2/p  <E>={mean_E:.0f} MeV')

    text = '\n'.join(lines)
    ax.text(0.05, 0.95, text, transform=ax.transAxes, fontsize=10,
            verticalalignment='top', fontfamily='monospace')
    ax.set_title('Summary')

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out_name = f'{basename}_angle{theta_max_mrad}mrad_d{distance_m}m.png'
    fig.savefig(out_name, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"\nFigure saved: {out_name}")


if __name__ == '__main__':
    main()
