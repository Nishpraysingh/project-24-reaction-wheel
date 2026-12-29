# Reaction-Wheel Attitude Mechanism — Simulation & Interactive Web Lab

Single-axis Python/SciPy physics simulation, verification plots, and self-contained interactive browser simulator (1-axis PD/open-loop + 3-axis quaternion CubeSat mode) for **Project 24**.

## Contents

- [`web_sim/index.html`](web_sim/index.html) — Self-contained interactive HTML/Canvas simulator (zero external dependencies; works offline via double-click or local HTTP server).
  - **1-Axis Interactive Lab**: Real-time RK4 dynamics matching FBD 1–3, draggable target angle ring, PD & Open-Loop modes, torque/speed saturation handling, impulse/momentum-dump perturbations, and four synchronized live telemetry plots.
  - **3-Axis CubeSat (`X/Y/Z`)**: Quaternion Newton-Euler dynamics with `X`-roll, `Y`-pitch, and `Z`-yaw reaction wheels and orbitable 3D wireframe/wheel canvas.
  - **FBDs, Equations & Guide**: Signed governing equations and Blender CAD parameter reference.
- [`reaction_wheel_sim.py`](reaction_wheel_sim.py) — Standalone NumPy/SciPy/Matplotlib verification suite generating all six diagnostic PNG plots, CSV telemetry, and analytical ODE cross-checks.
- [`simulation_notes.md`](simulation_notes.md) — Automated verification metrics, physical interpretation, and plot captions.
- [`gain_table.md`](gain_table.md) / [`gain_table.csv`](gain_table.csv) — Underdamped (`ζ = 0.35`), critically damped (`ζ = 1.00`), and overdamped (`ζ = 1.80`) gain sweep metrics.
- [`nominal_slew_telemetry.csv`](nominal_slew_telemetry.csv) — Time-series telemetry for the nominal `45°` critically damped slew.
- Diagnostic plots:
  - `01_counter_rotation_open_loop.png`
  - `02_angular_momentum_conservation.png`
  - `03_pd_gain_sweep_damping.png`
  - `04_nominal_pd_slew_full_state.png`
  - `05_disturbance_rejection.png`
  - `06_step_response.png`

## Baseline Parameters (from Blender CAD)

- Spacecraft body inertia: `I_b = 0.00675000 kg·m²` (`I_xx = I_yy = 0.01096875 kg·m²`, `I_zz = 0.00675000 kg·m²`)
- Z reaction wheel inertia: `I_w = 0.00064248 kg·m²` (`I_w,x = I_w,y = 0.00005829 kg·m²`)
- Actuator limits: `τ_max = 0.030 N·m` (`30 mN·m`), `ω_w,max = 30.0 rad/s` (`286.5 RPM`)
- Nominal PD gains (`θ_ref = 45.0°`, `ζ = 1.00`): `K_p = 0.021870 N·m/rad`, `K_d = 0.024300 N·m·s/rad` (`2%` settling time `t_s = 3.244 s`, `max |ΔL_total| = 2.60e-18 N·m·s`)

## Quick Start

### Interactive Web Simulator
Open `web_sim/index.html` directly in a browser, or serve locally:
```bash
python3 -m http.server 8765 --bind 127.0.0.1 --directory web_sim
```

### Python Simulation & Plot Generation
Requires `numpy`, `scipy`, and `matplotlib`:
```bash
python3 reaction_wheel_sim.py
```
