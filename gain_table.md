# PD Controller Gain & Response Table (`03_Simulation`)

Source inertias: `02_CAD/cad_inertia_report.json (Blender mesh)` ($I_b = 0.00675000\;\text{kg}\cdot\text{m}^2$, $I_w = 0.00064248\;\text{kg}\cdot\text{m}^2$).
Target step: $\theta_{\text{ref}} = 45.0^\circ$ ($\omega_n = 1.80\;\text{rad/s}$), actuator limits $\tau_{\max} = 0.030\;\text{N}\cdot\text{m}$, $\omega_{w,\max} = 30.0\;\text{rad/s}$ ($286.5\;\text{RPM}$).

| Case | $\zeta$ | $K_p$ ($\text{N}\cdot\text{m/rad}$) | $K_d$ ($\text{N}\cdot\text{m}\cdot\text{s/rad}$) | Sim / Exact $M_p$ (%) | Rise $t_r$ (s) | 2% Settle $t_s$ (s) | Peak $|\omega_w|$ (rad/s / RPM) | Peak $|\tau_m|$ (mN$\cdot$m) | Peak $P_m$ (mW) | Peak $E_{\text{rot}}$ (mJ) | Impulse $\int|\tau_m|dt$ (mN$\cdot$m$\cdot$s) | Analytical Err (deg) | Max $|\Delta L_{\text{total}}|$ ($\text{N}\cdot\text{m}\cdot\text{s}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Underdamped (zeta = 0.35) | 0.35 | 0.021870 | 0.008505 | 30.92 / 30.92 | 0.772 | 6.104 | 9.44 / 90.1 | 17.18 | 68.8 | 31.35 | 17.45 | 2.69e-11 | 4.34e-18 |
| Critically damped (zeta = 1.00, nominal) | 1.00 | 0.021870 | 0.024300 | 0.00 / 0.00 | 1.868 | 3.244 | 5.46 / 52.2 | 17.18 | 32.2 | 10.50 | 7.02 | 6.10e-11 | 2.60e-18 |
| Overdamped (zeta = 1.80) | 1.80 | 0.021870 | 0.043740 | 0.00 / 0.00 | 4.052 | 7.344 | 3.54 / 33.8 | 17.18 | 18.9 | 4.40 | 4.51 | 6.76e-11 | 1.30e-18 |
