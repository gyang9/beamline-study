# Beamline Study Simulation

Geant4 Monte Carlo simulation of a proton (or other particle) beam hitting a Be/C target, with a magnetic dipole separator and downstream detector. Includes neutrino production scoring and flux analysis tools.

## Requirements

- Geant4 11.x (tested with 11.02) with visualization and UI enabled
- CMake >= 3.16
- Python 3 with `numpy`, `pandas`, `matplotlib`

## Build

```bash
mkdir -p build && cd build && cmake .. && make -j$(nproc)
```

## Geometry

```
Beam (+z) -->  [Target]  [Magnet bore + scintillator]  ...decay pipe (vacuum)...  [Detector]
                z=0-L     z=L to L+10cm                                           z=L+10cm+D
```

- **Target**: Cylindrical Be or C, radius 1 mm, configurable length
- **Magnet**: 1-inch bore, 12-inch OD plastic scintillator annulus, 10 cm long. Uniform dipole field B = (0, By, 0) inside bore only. Positive charges bend to -x, negative to +x.
- **Detector**: 24 x 8 x 48 cm plastic scintillator block, movable transversely for offset scans
- **Decay pipe**: Vacuum world volume (no physical walls). Configurable length (default 100 m)
- **Neutrino scorer**: Thin vacuum disk at end of decay pipe (vestigial — neutrinos are scored at creation point, not here)

## Physics

- Physics list: **FTFP_BERT** (Fritiof + Bertini cascade, standard EM, particle decays)
- Neutrinos are scored at their creation vertex (first tracking step), capturing 100% of production regardless of angular acceptance
- Recorded quantities: event ID, PDG code, particle name, kinetic energy, position (x, y, z), momentum direction (px, py, pz), and for neutrinos also decay vertex z and angle from beam axis (theta_mrad)

---

## Running the Simulation

### Full command

```
./build/beamline_sim <energy_GeV> <material> <target_length_cm> <det_distance_m> <bfield_T> \
                     [n_events] [particle] [decay_pipe_m] \
                     [scan_first_m] [scan_last_m] [scan_step_m] [--vis]
```

### Arguments

| Arg | Required | Default | Description |
|-----|----------|---------|-------------|
| energy_GeV | yes | — | Beam kinetic energy in GeV (e.g. `2.5`) |
| material | yes | — | Target material: `Be` or `C` |
| target_length_cm | yes | — | Target length in cm (e.g. `10`) |
| det_distance_m | yes | — | Distance from magnet exit to detector front face in meters (e.g. `1.0`) |
| bfield_T | yes | — | Dipole field strength in Tesla (e.g. `0.5`) |
| n_events | no | 10000 | Number of events per offset position |
| particle | no | proton | Geant4 particle name: `proton`, `pi+`, `pi-`, `kaon+`, `e-`, `mu-`, `neutron`, etc. |
| decay_pipe_m | no | 100 | Decay pipe length in meters |
| scan_first_m | no | -10 | First transverse detector offset in meters |
| scan_last_m | no | 10 | Last transverse detector offset in meters |
| scan_step_m | no | 2 | Offset step size in meters |
| --vis | no | — | Flag (can go anywhere in args). Opens interactive 3D event display instead of batch mode |

### Examples

```bash
# Default scan: offsets -10 to +10 m in steps of 2, 10k events per offset
./build/beamline_sim 2.5 Be 10 1.0 0.5

# 50k events, custom scan -5 to +5 m step 1
./build/beamline_sim 2.5 Be 10 1.0 0.5 50000 proton 100 -5 5 1

# Single point at offset=0 (no scan), 100k events
./build/beamline_sim 2.5 Be 10 1.0 0.5 100000 proton 100 0 0 1

# Pi- beam on carbon target, 20 cm long, no B-field
./build/beamline_sim 3.0 C 20 2.0 0.0 5000 pi-

# Interactive visualization (10 events)
./build/beamline_sim 2.5 Be 10 1.0 0.5 10 --vis
```

### Output files (batch mode)

| File pattern | Content |
|--------------|---------|
| `beamline_E{E}GeV_{mat}_L{L}cm_B{B}T_D{D}m_X{off}m.csv` | Detector hits at each offset position |
| `beamline_E{E}GeV_{mat}_L{L}cm_target.csv` | All particles exiting the target |
| `beamline_E{E}GeV_{mat}_L{L}cm_neutrinos.csv` | All neutrinos produced (scored at creation vertex) |

The target and neutrino files are recorded during the first offset run only (they are independent of detector position).

### CSV columns

**Detector and target CSVs:**
```
event, pdg, name, KE_MeV, x_mm, y_mm, z_mm, px, py, pz
```

**Neutrino CSV:**
```
event, pdg, name, KE_MeV, x_mm, y_mm, z_mm, px, py, pz, decay_z_mm, theta_mrad
```

- `px, py, pz` — unit momentum direction vector
- `theta_mrad` — angle from beam axis in milliradians: `acos(pz) * 1000`
- `decay_z_mm` — z-position of the decay vertex (same as `z_mm`)

---

## Convenience Script

Runs the simulation and then automatically calls `plot_results.py`:

```bash
./run_scan.sh <energy_GeV> <material> <target_length_cm> <det_distance_m> <bfield_T> \
              [n_events] [particle] [decay_pipe_m] [scan_first] [scan_last] [scan_step]
```

```bash
# Example
./run_scan.sh 2.5 Be 10 1.0 0.5 10000 proton 100 -5 5 1
```

---

## Analysis Scripts

### plot_results.py — Detector scan + target + neutrino overview

```
python3 plot_results.py <energy_GeV> <material> <target_length_cm> <bfield_T> <det_distance_m>
```

```bash
python3 plot_results.py 2.5 Be 10 0.5 1.0
```

Auto-detects which offset CSV files exist in the current directory.

**Output plots:**

| Output PNG | Content |
|------------|---------|
| `beamline_scan_energy_*.png` | Energy spectra at each offset (grid). Only if multiple offsets. |
| `beamline_scan_angle_*.png` | Angular distributions at each offset (grid). Only if multiple offsets. |
| `beamline_bfield_proof_*.png` | Charge separation proof (x-position distribution by charge sign) |
| `beamline_*_target.png` | Target-exit particle spectra (energy by species, angular distribution) |
| `beamline_neutrino_flux_*.png` | Neutrino production overview (energy spectrum, angular distribution, flavor breakdown) |

### plot_neutrino_at_angle.py — Neutrino flux and CC interactions on a circular detector

```
python3 plot_neutrino_at_angle.py <neutrino_csv> <angle_mrad> <distance_m> <det_radius_cm> <det_mass_ton> [n_protons]
```

| Arg | Required | Description |
|-----|----------|-------------|
| neutrino_csv | yes | The neutrino CSV file from the simulation |
| angle_mrad | yes | Off-axis angle of the detector center in milliradians |
| distance_m | yes | Distance from target to detector plane in meters |
| det_radius_cm | yes | Radius of the circular detector in cm |
| det_mass_ton | yes | Detector mass in metric tons (for CC interaction rate) |
| n_protons | no | Actual number of protons simulated. Usually not needed — if omitted, estimated automatically from `max(event_id) + 1` in the CSV, which is accurate for runs with >10k events |

```bash
# On-axis detector, 100 m away, 50 cm radius, 1 ton
python3 plot_neutrino_at_angle.py beamline_E2.5GeV_Be_L10cm_neutrinos.csv 0 100 50 1.0

# 50 mrad off-axis, 100 m, 50 cm radius, 0.5 ton, specifying proton count
python3 plot_neutrino_at_angle.py beamline_E2.5GeV_Be_L10cm_neutrinos.csv 50 100 50 0.5 10000000

# 200 mrad off-axis, 500 m, 1 m radius, 50 ton detector
python3 plot_neutrino_at_angle.py beamline_E2.5GeV_Be_L10cm_neutrinos.csv 200 500 100 50
```

**Output:** Two PNG figures per run:
- `{basename}_det{angle}mrad_d{dist}m_r{radius}cm.png` — Flux figure
- `{basename}_det{angle}mrad_d{dist}m_r{radius}cm_int{mass}ton.png` — Interaction figure

**Flux figure** (4 panels):
1. Energy spectrum by flavor in flux units (nu/cm²/MeV/proton)
2. Angular distribution of all neutrinos with the detector angular range highlighted
3. Flux vs off-axis angle (scanning the detector center angle at fixed radius and distance)
4. Summary table (detector geometry, effective counts, flux by flavor, weighted mean energy)

**Interaction figure** (4 panels):
1. CC interaction energy spectrum by flavor (interactions/MeV/proton)
2. Cumulative CC interactions vs energy
3. CC interactions vs off-axis angle (scanning detector center angle)
4. Interaction summary (detector mass, cross-sections, rate by flavor)

**Cross-sections** (linear DIS approximation, most accurate above ~1 GeV):
- nu CC: sigma = 0.67 × 10⁻³⁸ × E_GeV cm²/nucleon
- anti-nu CC: sigma = 0.34 × 10⁻³⁸ × E_GeV cm²/nucleon

**Flux calculation:** Places the detector center at transverse distance R = d × tan(angle) from the beam axis. Uses azimuthal symmetry to weight each neutrino by the fraction of the azimuthal circle where it would land inside the detector (law of cosines). Flux = N_eff / (N_protons × pi × r_det²) in units of nu/cm²/proton.

All parameters are purely post-processing — no re-simulation needed. You can analyze the same CSV at any angle, distance, or detector size.
