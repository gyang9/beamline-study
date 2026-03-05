#!/usr/bin/env python3
"""
Neutrino flux on a circular detector at a given off-axis angle and distance.

Usage:
    python3 plot_neutrino_at_angle.py <neutrino_csv> <angle_mrad> <distance_m> <det_radius_cm> [n_protons]

Example:
    python3 plot_neutrino_at_angle.py beamline_E2.5GeV_Be_L10cm_neutrinos.csv 0 100 50
    python3 plot_neutrino_at_angle.py beamline_E2.5GeV_Be_L10cm_neutrinos.csv 50 100 50 5000

Places a circular detector of radius <det_radius_cm> centered at off-axis angle
<angle_mrad> at distance <distance_m> from the target. Computes flux in nu/cm^2/proton.

Exploits azimuthal symmetry: each neutrino is weighted by the fraction of the
azimuthal circle where it would land inside the detector.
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


def azimuthal_weight(r_hit, R_det, r_det):
    """
    Fraction of the azimuthal circle at radius r_hit that falls inside
    a circular detector of radius r_det centered at radius R_det from axis.

    Uses law of cosines: for a neutrino at (r_hit, phi) and detector center
    at (R_det, 0), the distance is sqrt(r_hit^2 + R_det^2 - 2*r_hit*R_det*cos(phi)).
    The neutrino hits if this distance <= r_det.
    """
    r_hit = np.asarray(r_hit, dtype=float)
    weights = np.zeros_like(r_hit)

    # Edge case: both on axis
    both_zero = (r_hit == 0) & (R_det == 0)
    weights[both_zero] = 1.0  # detector covers the axis point

    if R_det == 0:
        # Detector centered on axis: neutrino hits if r_hit < r_det
        on_axis = ~both_zero
        weights[on_axis & (r_hit < r_det)] = 1.0
        return weights

    # Neutrino on axis: hits if R_det < r_det
    nu_on_axis = (r_hit == 0) & ~both_zero
    weights[nu_on_axis] = 1.0 if R_det < r_det else 0.0

    # General case
    general = (r_hit > 0) & (R_det > 0)
    rh = r_hit[general]
    if len(rh) == 0:
        return weights

    cos_alpha = (rh**2 + R_det**2 - r_det**2) / (2 * rh * R_det)

    w = np.zeros_like(rh)
    w[cos_alpha <= -1] = 1.0             # fully inside
    w[cos_alpha >= 1] = 0.0              # fully outside
    between = (cos_alpha > -1) & (cos_alpha < 1)
    w[between] = np.arccos(cos_alpha[between]) / np.pi

    weights[general] = w
    return weights


def main():
    if len(sys.argv) < 5:
        print("Usage: plot_neutrino_at_angle.py <neutrino_csv> <angle_mrad> <distance_m> <det_radius_cm> [n_protons]")
        print("\nPlaces a circular detector of radius <det_radius_cm> at off-axis")
        print("angle <angle_mrad> at distance <distance_m> from target.")
        print("Computes neutrino flux [nu/cm^2/proton] using azimuthal symmetry.")
        print("If n_protons is omitted, estimated from max(event_id)+1 in the CSV.")
        sys.exit(1)

    csv_file = sys.argv[1]
    angle_mrad = float(sys.argv[2])
    distance_m = float(sys.argv[3])
    det_radius_cm = float(sys.argv[4])

    if not os.path.isfile(csv_file):
        print(f"File not found: {csv_file}")
        sys.exit(1)

    df = pd.read_csv(csv_file)
    if df.empty:
        print("No neutrinos in file.")
        sys.exit(1)

    # n_protons
    if len(sys.argv) >= 6:
        n_protons = int(sys.argv[5])
        print(f"Loaded {len(df)} neutrinos, n_protons = {n_protons} (from CLI)")
    else:
        n_protons = df['event'].max() + 1
        print(f"Loaded {len(df)} neutrinos, n_protons = {n_protons} (estimated from max event ID)")

    # Compute theta if not in CSV (backward compat)
    if 'theta_mrad' not in df.columns:
        pz_clamp = df['pz'].clip(-1.0, 1.0)
        df['theta_mrad'] = np.arccos(pz_clamp) * 1000.0

    # ---- Geometry ----
    angle_rad = angle_mrad / 1000.0
    distance_cm = distance_m * 100.0
    R_det_cm = distance_cm * np.tan(angle_rad)  # detector center distance from axis
    det_area_cm2 = np.pi * det_radius_cm**2

    # ---- Compute landing radius for each forward neutrino ----
    fwd = df[df['pz'] > 0].copy()
    n_fwd = len(fwd)

    if n_fwd == 0:
        print("No forward-going neutrinos.")
        sys.exit(1)

    # Neutrino starts at (x0, y0, z0) in mm, travels in direction (px, py, pz)
    # At detector plane z = distance_cm * 10 mm:
    # t = (z_plane - z0) / pz, then x_hit = x0 + px*t, y_hit = y0 + py*t
    # Work in cm:
    x0_cm = fwd['x_mm'].values / 10.0
    y0_cm = fwd['y_mm'].values / 10.0
    z0_cm = fwd['z_mm'].values / 10.0
    px = fwd['px'].values
    py = fwd['py'].values
    pz = fwd['pz'].values

    t = (distance_cm - z0_cm) / pz
    # Only keep neutrinos where detector plane is downstream of creation vertex
    valid = t > 0
    x_hit = x0_cm + px * t
    y_hit = y0_cm + py * t
    r_hit = np.sqrt(x_hit**2 + y_hit**2)

    # Zero out invalid entries
    r_hit[~valid] = np.inf

    # ---- Azimuthal weights ----
    weights = azimuthal_weight(r_hit, R_det_cm, det_radius_cm)
    weights[~valid] = 0.0

    # Store weights back into fwd dataframe
    fwd = fwd.copy()
    fwd['weight'] = weights

    N_eff = weights.sum()
    total_flux = N_eff / (n_protons * det_area_cm2) if det_area_cm2 > 0 else 0.0

    # Angular range the detector covers
    theta_min_det = np.degrees(np.arctan((R_det_cm - det_radius_cm) / distance_cm)) * 1000 / np.degrees(1)  # mrad
    theta_max_det = np.degrees(np.arctan((R_det_cm + det_radius_cm) / distance_cm)) * 1000 / np.degrees(1)
    # Simpler:
    theta_min_det_mrad = np.arctan(max(0, R_det_cm - det_radius_cm) / distance_cm) * 1000
    theta_max_det_mrad = np.arctan((R_det_cm + det_radius_cm) / distance_cm) * 1000

    print(f"\nDetector setup:")
    print(f"  Off-axis angle  : {angle_mrad} mrad ({np.degrees(angle_rad):.2f} deg)")
    print(f"  Distance        : {distance_m} m")
    print(f"  Det radius      : {det_radius_cm} cm")
    print(f"  Det area        : {det_area_cm2:.2f} cm^2 = {det_area_cm2/1e4:.6f} m^2")
    print(f"  Det center R    : {R_det_cm:.2f} cm = {R_det_cm/100:.4f} m from axis")
    print(f"  Angular coverage: {theta_min_det_mrad:.1f} - {theta_max_det_mrad:.1f} mrad")
    print(f"  Forward nu      : {n_fwd} / {len(df)}")
    print(f"  Effective count  : {N_eff:.2f} (azimuthal-weighted)")
    print(f"  FLUX            : {total_flux:.4e} nu/cm^2/proton")

    # ---- Flavors ----
    flavors = sorted(df['pdg'].unique(), key=lambda x: (-abs(x), x))

    print(f"\nFlux by flavor:")
    for flav in flavors:
        mask = fwd['pdg'] == flav
        n_eff_f = fwd.loc[mask, 'weight'].sum()
        flux_f = n_eff_f / (n_protons * det_area_cm2) if det_area_cm2 > 0 else 0.0
        label = NU_LABELS.get(flav, f'PDG {flav}')
        print(f"  {label:>20s}: N_eff = {n_eff_f:8.2f}  flux = {flux_f:.4e} nu/cm^2/proton")

    # ---- Plotting ----
    fig, axes = plt.subplots(2, 2, figsize=(14, 11))
    basename = os.path.splitext(os.path.basename(csv_file))[0]
    fig.suptitle(
        f'Neutrino Flux: {det_radius_cm} cm det at {angle_mrad} mrad, {distance_m} m\n'
        f'{basename}',
        fontsize=13, y=0.98)

    # ---- Top-left: Energy spectrum in flux units ----
    ax = axes[0][0]
    has_signal = N_eff > 0
    if has_signal:
        weighted_energies = fwd.loc[fwd['weight'] > 0, 'KE_MeV'].values
        weighted_weights_all = fwd.loc[fwd['weight'] > 0, 'weight'].values
        emax = weighted_energies.max() * 1.1 if len(weighted_energies) > 0 else 500
        ebins = np.linspace(0, max(emax, 50), 50)
        bin_width = ebins[1] - ebins[0]
        flux_norm = 1.0 / (n_protons * det_area_cm2 * bin_width) if det_area_cm2 > 0 else 0

        for flav in flavors:
            mask = (fwd['pdg'] == flav) & (fwd['weight'] > 0)
            if mask.sum() == 0:
                continue
            energies = fwd.loc[mask, 'KE_MeV'].values
            w = fwd.loc[mask, 'weight'].values * flux_norm
            n_eff_f = fwd.loc[mask, 'weight'].sum()
            label = NU_LABELS.get(flav, f'PDG {flav}')
            color = NU_COLORS.get(flav, 'gray')
            ax.hist(energies, bins=ebins, weights=w,
                    histtype='step', linewidth=2.0, color=color,
                    label=f'{label} ({n_eff_f:.1f})')
        ax.legend(fontsize=9)
        ax.set_yscale('log')
    else:
        ax.text(0.5, 0.5, 'No neutrinos hit detector', ha='center', va='center',
                transform=ax.transAxes, fontsize=12)
    ax.set_xlabel('Neutrino Energy [MeV]')
    ax.set_ylabel(r'$\nu$ / cm$^2$ / MeV / proton')
    ax.set_title('Energy Spectrum (flux units)')

    # ---- Top-right: Angular distribution with detector range ----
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
    # Mark detector angular range
    ax.axvline(angle_mrad, color='red', linestyle='-', linewidth=2,
               label=f'det center = {angle_mrad} mrad')
    ax.axvline(theta_min_det_mrad, color='red', linestyle='--', linewidth=1.5, alpha=0.6)
    ax.axvline(theta_max_det_mrad, color='red', linestyle='--', linewidth=1.5, alpha=0.6)
    ax.axvspan(theta_min_det_mrad, theta_max_det_mrad, alpha=0.15, color='red',
               label=f'det range: {theta_min_det_mrad:.0f}-{theta_max_det_mrad:.0f} mrad')
    ax.set_xlabel(r'$\theta$ from beam axis [mrad]')
    ax.set_ylabel('Counts / bin')
    ax.set_title('Angular Distribution (all neutrinos)')
    ax.set_yscale('log')
    ax.set_ylim(bottom=0.5)
    ax.legend(fontsize=8)

    # ---- Bottom-left: Flux vs detector center angle (fixed radius and distance) ----
    ax = axes[1][0]
    angle_scan_mrad = np.linspace(0, min(tmax, 500), 200)

    # Precompute r_hit for all forward neutrinos (already have it)
    scan_flux_total = np.zeros_like(angle_scan_mrad)
    scan_flux_by_flav = {}
    for flav in flavors:
        scan_flux_by_flav[flav] = np.zeros_like(angle_scan_mrad)

    for i, a_mrad in enumerate(angle_scan_mrad):
        a_rad = a_mrad / 1000.0
        R_scan = distance_cm * np.tan(a_rad)
        w = azimuthal_weight(r_hit, R_scan, det_radius_cm)
        w[~valid] = 0.0
        scan_flux_total[i] = w.sum() / (n_protons * det_area_cm2) if det_area_cm2 > 0 else 0
        for flav in flavors:
            mask_f = (fwd['pdg'].values == flav)
            scan_flux_by_flav[flav][i] = w[mask_f].sum() / (n_protons * det_area_cm2) if det_area_cm2 > 0 else 0

    ax.plot(angle_scan_mrad, scan_flux_total, 'b-', linewidth=2, label='all flavors')
    for flav in flavors:
        label = NU_LABELS.get(flav, f'PDG {flav}')
        color = NU_COLORS.get(flav, 'gray')
        ax.plot(angle_scan_mrad, scan_flux_by_flav[flav], color=color,
                linewidth=1.2, linestyle='--', label=label)
    ax.axvline(angle_mrad, color='red', linestyle=':', linewidth=1.5)
    ax.set_xlabel('Detector center angle [mrad]')
    ax.set_ylabel(r'$\nu$ / cm$^2$ / proton')
    ax.set_title(f'Flux vs Off-Axis Angle (r={det_radius_cm} cm, d={distance_m} m)')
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
    lines.append(f'Forward neutrinos : {n_fwd}')
    lines.append(f'Rate              : {len(df)/n_protons:.4f} nu/proton')
    lines.append('')
    lines.append(f'Detector setup:')
    lines.append(f'  Off-axis angle  : {angle_mrad} mrad')
    lines.append(f'  Distance        : {distance_m} m')
    lines.append(f'  Det radius      : {det_radius_cm} cm')
    lines.append(f'  Det area        : {det_area_cm2:.2f} cm^2')
    lines.append(f'  Det center R    : {R_det_cm/100:.4f} m from axis')
    lines.append(f'  Theta range     : {theta_min_det_mrad:.1f} - {theta_max_det_mrad:.1f} mrad')
    lines.append('')
    lines.append(f'Effective count   : {N_eff:.2f}')
    lines.append(f'FLUX              : {total_flux:.4e} nu/cm^2/proton')
    lines.append('')
    for flav in flavors:
        mask = fwd['pdg'] == flav
        n_eff_f = fwd.loc[mask, 'weight'].sum()
        flux_f = n_eff_f / (n_protons * det_area_cm2) if det_area_cm2 > 0 else 0.0
        label = NU_LABELS.get(flav, f'PDG {flav}')
        w_mask = mask & (fwd['weight'] > 0)
        if w_mask.sum() > 0:
            mean_E = np.average(fwd.loc[w_mask, 'KE_MeV'], weights=fwd.loc[w_mask, 'weight'])
        else:
            mean_E = 0
        lines.append(f'{label:>12s}: {n_eff_f:7.2f}  {flux_f:.3e} nu/cm2/p  <E>={mean_E:.0f} MeV')

    text = '\n'.join(lines)
    ax.text(0.05, 0.95, text, transform=ax.transAxes, fontsize=9.5,
            verticalalignment='top', fontfamily='monospace')
    ax.set_title('Summary')

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out_name = f'{basename}_det{angle_mrad}mrad_d{distance_m}m_r{det_radius_cm}cm.png'
    fig.savefig(out_name, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"\nFigure saved: {out_name}")


if __name__ == '__main__':
    main()
