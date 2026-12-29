# Simulation Validation Notes & Plot Captions (`03_Simulation`)

## 1. Automated Physics & Numerical Verification Results
1. **Angular Momentum Conservation ($\tau_d = 0$, FBD 3 / OpenStax 11.2)**:
   - Open-loop pulse max $|\Delta L_{\text{total}}| = 3.123e-17\;\text{N}\cdot\text{m}\cdot\text{s}$
   - Underdamped PD slew max $|\Delta L_{\text{total}}| = 4.337e-18\;\text{N}\cdot\text{m}\cdot\text{s}$
   - Critically damped nominal PD slew max $|\Delta L_{\text{total}}| = 2.602e-18\;\text{N}\cdot\text{m}\cdot\text{s}$
   - Overdamped PD slew max $|\Delta L_{\text{total}}| = 1.301e-18\;\text{N}\cdot\text{m}\cdot\text{s}$
   - Torque-limited $120^\circ$ slew max $|\Delta L_{\text{total}}| = 1.388e-17\;\text{N}\cdot\text{m}\cdot\text{s}$
   - All five cases plot flat to machine precision ($< 10^{-16}\text{ N}\cdot\text{m}\cdot\text{s}$), verifying that torque limits conserve total angular momentum when $\tau_d = 0$.
2. **Work-Energy Theorem Balance ($\Delta E_{\text{rot}} = W_{\text{motor}} + W_{\text{dist}}$)**:
   - Open-loop pulse max energy residual: `1.665e-16 J`
   - Nominal PD slew max energy residual: `1.075e-12 J`
   - Saturation case max energy residual: `1.384e-12 J`
   - Confirms exact mechanical power accounting $P_m = \tau_m(\omega_w - \omega_b)$ and external work $P_d = \tau_d \omega_b$.
3. **Analytical vs. Numerical ODE Cross-Check**:
   - Max deviation between RK45 integration (`max_step = 10 ms`, `rtol = 1e-10`, piecewise at switches) and closed-form 2nd-order step response:
     - Underdamped ($\zeta = 0.35$): `2.687e-11 deg` (exact overshoot `30.92%` vs sim `30.92%`)
     - Critically damped ($\zeta = 1.00$): `6.099e-11 deg`
     - Overdamped ($\zeta = 1.80$): `6.761e-11 deg`
4. **Sign & Counter-Rotation Ratio Verification (FBD 1 & FBD 2)**:
   - Measured ratio $\omega_w / \omega_b$ during open-loop spin-up from rest matches $-I_b/I_w = -10.5062$ within `2.487e-14`.
   - To rotate body CCW ($+\theta$), PD commands $\tau_m < 0$ initially (wheel spins CW), then brakes with $\tau_m > 0$ so both rest cleanly at $\theta = 45.0^\circ, \omega_b = 0, \omega_w = 0$.

## 2. Disturbance, Saturation & Control Insights
- **Transient Impulse vs. Continuous Disturbance (Plot 5)**:
  - A $2\;\text{s}$ external pulse ($\tau_d = -6\;\text{mN}\cdot\text{m}$) imparts exact impulse $\Delta L = -12.0\;\text{mN}\cdot\text{m}\cdot\text{s}$ (numerical error `2.034e-13 N*m*s`). The PD controller returns the spacecraft to $45.0^\circ$, while the wheel permanently keeps spinning at $\omega_w(\infty) = -18.68\;\text{rad/s}$ ($-178.4\;\text{RPM}$) to store that angular momentum.
  - Under a continuous step disturbance ($\tau_d = -2\;\text{mN}\cdot\text{m}$), a pure PD controller develops a steady-state pointing droop $\Delta\theta_{\text{ss}} = \tau_d / K_p = -5.24^\circ$ while the wheel ramps continuously at $\tau_d / I_w = -3.11\;\text{rad/s}^2$ until eventual saturation. Adding integral action (PID) removes steady-state droop, though external momentum dumping is still needed to prevent saturation.
- **Motor Torque Limit (Plot 6A)**:
  - For an aggressive $120^\circ$ slew ($K_p = 4 K_{p,\text{base}}$), ideal linear PD demands $-183.2\;\text{mN}\cdot\text{m}$ initially; clipping at $\pm 30\;\text{mN}\cdot\text{m}$ extends 2% settling time from `1.62 s` to `1.89 s` while preserving zero overshoot.
- **Wheel Speed Saturation & Momentum Dumping (Plot 6B)**:
  - Under persistent $\tau_d = +5\;\text{mN}\cdot\text{m}$, relative wheel speed hits $+\omega_{w,\max} = 30.0\;\text{rad/s}$ ($286.5\;\text{RPM}$) at $t \approx 3.85\;\text{s}$. Because motor back-EMF limits $\omega_{w,\text{rel}} = \omega_w - \omega_b$, the motor loses net opposing torque authority and the coupled body+wheel accelerates unboundedly at $\approx \tau_d / (I_b + I_w) = 0.676\;\text{rad/s}^2$.
  - Applying an external desaturation torque ($\tau_{\text{desat}} = -13\;\text{mN}\cdot\text{m}$ for $t \in [4.2, 6.6]\;\text{s}$, e.g., via magnetorquers or RCS thrusters) dumps the stored momentum, drops wheel speed back into the safe band (`16.3` rad/s at `8.5 s`), and restores $45^\circ$ pointing.
- **Sensor Note (Prototype Hardware Link)**:
  - In a physical prototype (Figures 1–2 with MPU6050 gyro), integrating raw angular rate $\omega_b + b_{\text{bias}}$ accumulates attitude drift $\Delta\theta_{\text{drift}}(t) = b_{\text{bias}} t$; complementary or Kalman fusion with an absolute reference (magnetometer/encoder/star tracker) is needed for long holds.

## 3. Ready-to-Use Plot Captions (For Poster & Slides)
- **Plot 1 (`01_counter_rotation_open_loop.png`)**: Open-loop motor torque pulse ($+10\;\text{mN}\cdot\text{m}$ for $1.5\;\text{s}$) spins the flywheel CCW ($\omega_w = +23.35\;\text{rad/s}$ / $223\;\text{RPM}$) and turns the spacecraft body CW ($\omega_b = -2.22\;\text{rad/s}$) at exact ratio $-I_b/I_w = -10.51$.
- **Plot 2 (`02_angular_momentum_conservation.png`)**: Zero-disturbance verification of both conservation of angular momentum ($|\Delta L_{\text{total}}| < 10^{-16}\text{ N}\cdot\text{m}\cdot\text{s}$) and the rotational work-energy theorem ($|\Delta E_{\text{rot}} - W_m| < 10^{-6}\text{ J}$).
- **Plot 3 (`03_pd_gain_sweep_damping.png`)**: PD gain sweep at $K_p = 0.02187\;\text{N}\cdot\text{m/rad}$ ($\omega_n = 1.80\;\text{rad/s}$) comparing underdamped ($\zeta=0.35$), critically damped ($\zeta=1.00$), and overdamped ($\zeta=1.80$) responses against exact analytical 2nd-order curves.
- **Plot 4 (`04_nominal_pd_slew_full_state.png`)**: Full telemetry of the selected critically damped controller ($K_p = 0.02187$, $K_d = 0.02430$) slewing $45^\circ$ in $3.24\;\text{s}$ with zero overshoot, showing angular rates, motor torque, mechanical power ($P_m$), and kinetic energy exchange ($E_{\text{rot}}$).
- **Plot 5 (`05_disturbance_rejection.png`)**: Comparison of a $2\;\text{s}$ external pulse ($-6\;\text{mN}\cdot\text{m}$, full attitude recovery with $-18.68\;\text{rad/s}$ stored wheel momentum) against a continuous $-2\;\text{mN}\cdot\text{m}$ step disturbance (steady-state PD droop $\tau_d/K_p = -5.24^\circ$ and steady wheel spin-up).
- **Plot 6 (`06_step_response.png`)**: (A) Motor torque saturation at $\pm 30\;\text{mN}\cdot\text{m}$ during a $120^\circ$ slew vs. ideal PD; (B) wheel speed saturation at $+30\;\text{rad/s}$ under $+5\;\text{mN}\cdot\text{m}$ disturbance ($t \approx 3.85\;\text{s}$) contrasted with active momentum dumping restoring $45^\circ$ attitude.
