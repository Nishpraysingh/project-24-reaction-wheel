"""
Project 24: Single-Axis Reaction-Wheel Attitude Mechanism — Simulation & Tuning
=============================================================================
Single top-to-bottom Python script (NumPy, SciPy, Matplotlib) implementing:
  - CAD inertia loading from 02_CAD/cad_inertia_report.json
  - FBD-cited rigid-body rotational equations of motion (OpenStax 11.2)
  - Independent self-verification checks:
      1) Angular momentum conservation (tau_d = 0)
      2) Work-energy theorem balance (E_rot vs integrated motor + disturbance work)
      3) Numerical ODE vs exact analytical 2nd-order linear step response
      4) Counter-rotation rate ratio (-I_b / I_w) from rest
  - PD attitude controller with underdamped, critically damped, and overdamped sweep
  - Actuator motor torque saturation (+/- tau_max) and relative wheel speed limit (+/- omega_w_max)
  - Disturbance pulse rejection, persistent disturbance steady-state droop, and momentum desaturation
  - Six numbered PNG plots + gain table + full nominal telemetry CSV + validation report

Coordinate & Sign Convention:
  +Z out of page; counter-clockwise (CCW) rotation and torque are positive (+).
"""

import csv
import json
import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

SIM_DIR = os.path.dirname(os.path.abspath(__file__))
CAD_REPORT_PATH = os.path.abspath(os.path.join(SIM_DIR, "..", "02_CAD", "cad_inertia_report.json"))


# -----------------------------------------------------------------------------
# 1. Load CAD Parameters (Step 2 -> Step 4 Handoff)
# -----------------------------------------------------------------------------
def load_cad_inertias():
    if os.path.exists(CAD_REPORT_PATH):
        with open(CAD_REPORT_PATH, "r") as f:
            cad = json.load(f)
        ib = float(cad["body"]["blender_mesh"]["Izz_kg_m2"])
        iw = float(cad["wheel"]["blender_mesh"]["Izz_kg_m2"])
        mb = float(cad["body"]["blender_mesh"]["mass_kg"])
        mw = float(cad["wheel"]["blender_mesh"]["mass_kg"])
        source = "02_CAD/cad_inertia_report.json (Blender mesh)"
    else:
        mb, mw = 4.05000035, 0.80367320
        ib, iw = 0.0067500009, 0.0006424798
        source = "Fallback CAD constants"
    return ib, iw, mb, mw, source


I_B, I_W, M_B, M_W, CAD_SOURCE = load_cad_inertias()

# Controller & Actuator Parameters (matches 01_FBD/parameter_table.md)
THETA_REF_DEG = 45.0
THETA_REF_RAD = np.deg2rad(THETA_REF_DEG)
OMEGA_N = 1.80                  # Target natural frequency (rad/s)
KP_BASE = I_B * (OMEGA_N ** 2)  # 0.021870 N*m/rad

TAU_MAX = 0.030                 # Motor peak torque limit (N*m)
OMEGA_W_MAX = 30.0              # Relative wheel speed limit (rad/s, ~286.48 RPM)
SPEED_TAPER_BAND = 0.05         # Smooth back-EMF speed limit band (rad/s) for RK45 stability
RAD_S_TO_RPM = 60.0 / (2.0 * np.pi)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "stix",
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
})


# -----------------------------------------------------------------------------
# 2. Actuator & Physics Equations (Every physics line cites its source FBD)
# -----------------------------------------------------------------------------
def apply_actuator_limits(tau_m_cmd, omega_w, omega_b, tau_max=TAU_MAX, omega_w_max=OMEGA_W_MAX):
    """Apply physical motor torque limit and wheel relative speed saturation."""
    # Torque saturation (motor current / magnetic limit)
    tau_limited = float(np.clip(tau_m_cmd, -tau_max, tau_max))

    # Relative wheel speed measured on body-mounted motor shaft: omega_rel = omega_w - omega_b
    omega_rel = omega_w - omega_b

    # Wheel speed limit: motor cannot accelerate wheel further past +/- omega_w_max,
    # while braking/unloading torque in the opposite direction stays fully available.
    if omega_rel > 0.0 and tau_limited > 0.0:
        headroom = np.clip((omega_w_max - omega_rel) / SPEED_TAPER_BAND, 0.0, 1.0)
        tau_limited *= headroom
    elif omega_rel < 0.0 and tau_limited < 0.0:
        headroom = np.clip((omega_w_max + omega_rel) / SPEED_TAPER_BAND, 0.0, 1.0)
        tau_limited *= headroom

    return tau_limited


def simulate_system(
    t_span,
    y0,
    theta_ref=THETA_REF_RAD,
    kp=KP_BASE,
    kd=0.0,
    open_loop_torque_fn=None,
    disturbance_fn=None,
    use_limits=True,
    tau_max=TAU_MAX,
    omega_w_max=OMEGA_W_MAX,
    n_eval=2001,
    max_step=0.01,
    t_breaks=None,
):
    """
    Integrate state y = [theta_b, omega_b, omega_w, W_motor, W_dist] using SciPy RK45.
    Splits integration cleanly at known discontinuous switch points `t_breaks` so
    adaptive RK45 never integrates across step discontinuities.
    """
    t_eval_full = np.linspace(t_span[0], t_span[1], n_eval)

    def compute_torques(t, y3):
        theta_b, omega_b, omega_w = y3

        if open_loop_torque_fn is not None:
            tau_m_cmd = float(open_loop_torque_fn(t, y3))
        else:
            # FBD 2 (Body Alone): pointing error e = theta_ref - theta_b; desired torque on body is kp*e - kd*omega_b.
            # Because reaction torque on body is -tau_m, commanded torque on wheel is tau_m_cmd = -(kp*e - kd*omega_b).
            error = theta_ref - theta_b
            tau_m_cmd = -(kp * error - kd * omega_b)

        if use_limits:
            tau_m = apply_actuator_limits(tau_m_cmd, omega_w, omega_b, tau_max=tau_max, omega_w_max=omega_w_max)
        else:
            tau_m = tau_m_cmd

        # FBD 2 & FBD 3: external disturbance torque acting on spacecraft body
        tau_d = float(disturbance_fn(t, y3)) if disturbance_fn is not None else 0.0
        return tau_m_cmd, tau_m, tau_d

    def rhs(t, y):
        theta_b, omega_b, omega_w, _wm, _wd = y
        _, tau_m, tau_d = compute_torques(t, (theta_b, omega_b, omega_w))

        # Kinematic definition: angular velocity of spacecraft body
        dtheta_dt = omega_b

        # FBD 2 (Body Alone): sum(tau_body) = I_b * alpha_b = -tau_m + tau_d
        domega_b_dt = (-tau_m + tau_d) / I_B

        # FBD 1 (Reaction Wheel Alone): sum(tau_wheel) = I_w * alpha_w = +tau_m
        domega_w_dt = (+tau_m) / I_W

        # Work-Energy Theorem (FBD 1 & FBD 2): dW_motor/dt = tau_m*(omega_w - omega_b), dW_dist/dt = tau_d*omega_b
        dw_motor_dt = tau_m * (omega_w - omega_b)
        dw_dist_dt = tau_d * omega_b

        return [dtheta_dt, domega_b_dt, domega_w_dt, dw_motor_dt, dw_dist_dt]

    # Build piecewise intervals at discontinuous switch times
    breaks = sorted({float(b) for b in (t_breaks or []) if t_span[0] < b < t_span[1]})
    segments = [t_span[0]] + breaks + [t_span[1]]

    y_cur = np.array([y0[0], y0[1], y0[2], 0.0, 0.0], dtype=float)
    t_collected = []
    y_collected = []

    for seg_idx in range(len(segments) - 1):
        a, b = segments[seg_idx], segments[seg_idx + 1]
        if seg_idx < len(segments) - 2:
            mask = (t_eval_full >= a) & (t_eval_full < b)
        else:
            mask = (t_eval_full >= a) & (t_eval_full <= b)
        t_seg_eval = t_eval_full[mask]
        sol_seg = solve_ivp(
            rhs, (a, b), y_cur, method="RK45",
            t_eval=t_seg_eval if len(t_seg_eval) > 0 else None,
            max_step=max_step, rtol=1e-10, atol=1e-12
        )
        if not sol_seg.success:
            raise RuntimeError(f"ODE solver failed on [{a}, {b}]: {sol_seg.message}")

        # Advance end state if t_eval didn't include right endpoint b
        if len(t_seg_eval) == 0 or t_seg_eval[-1] < b:
            sol_end = solve_ivp(rhs, (a, b), y_cur, method="RK45", max_step=max_step, rtol=1e-10, atol=1e-12)
            y_cur = sol_end.y[:, -1]
        else:
            y_cur = sol_seg.y[:, -1]

        if len(t_seg_eval) > 0:
            t_collected.append(sol_seg.t)
            y_collected.append(sol_seg.y)

    t_arr = np.concatenate(t_collected)
    y_arr = np.hstack(y_collected)

    theta_b = y_arr[0]
    omega_b = y_arr[1]
    omega_w = y_arr[2]
    w_motor = y_arr[3]
    w_dist = y_arr[4]
    omega_w_rel = omega_w - omega_b

    tau_m_cmd_arr = np.zeros_like(t_arr)
    tau_m_arr = np.zeros_like(t_arr)
    tau_d_arr = np.zeros_like(t_arr)
    for idx, ti in enumerate(t_arr):
        cmd_i, tm_i, td_i = compute_torques(ti, (theta_b[idx], omega_b[idx], omega_w[idx]))
        tau_m_cmd_arr[idx] = cmd_i
        tau_m_arr[idx] = tm_i
        tau_d_arr[idx] = td_i

    # FBD 3 (Combined System — OpenStax 11.2): angular momenta L_b, L_w, and L_total = I_b*omega_b + I_w*omega_w
    l_body = I_B * omega_b
    l_wheel = I_W * omega_w
    l_total = l_body + l_wheel

    # Rotational kinetic energy (J): E_rot = 0.5*I_b*omega_b^2 + 0.5*I_w*omega_w^2
    e_body = 0.5 * I_B * (omega_b ** 2)
    e_wheel = 0.5 * I_W * (omega_w ** 2)
    e_total = e_body + e_wheel

    # FBD 1 & FBD 2 instantaneous mechanical power (W)
    p_motor = tau_m_arr * omega_w_rel
    p_dist = tau_d_arr * omega_b
    energy_residual = (e_total - e_total[0]) - (w_motor + w_dist)

    # Control impulse (N*m*s)
    control_impulse = float(np.trapezoid(np.abs(tau_m_arr), t_arr))

    return {
        "t": t_arr,
        "theta_rad": theta_b,
        "theta_deg": np.rad2deg(theta_b),
        "omega_b": omega_b,
        "omega_w": omega_w,
        "omega_w_rpm": omega_w * RAD_S_TO_RPM,
        "omega_w_rel": omega_w_rel,
        "omega_w_rel_rpm": omega_w_rel * RAD_S_TO_RPM,
        "tau_m_cmd": tau_m_cmd_arr,
        "tau_m": tau_m_arr,
        "tau_d": tau_d_arr,
        "L_body": l_body,
        "L_wheel": l_wheel,
        "L_total": l_total,
        "E_body": e_body,
        "E_wheel": e_wheel,
        "E_total": e_total,
        "P_motor": p_motor,
        "P_dist": p_dist,
        "W_motor": w_motor,
        "W_dist": w_dist,
        "energy_residual": energy_residual,
        "control_impulse_Nms": control_impulse,
    }


def analytical_second_order_step(t, theta_ref_deg, omega_n, zeta):
    """Exact closed-form linear 2nd-order step response from rest (theta(0)=0, theta_dot(0)=0)."""
    if zeta < 1.0 - 1e-12:
        wd = omega_n * np.sqrt(1.0 - zeta ** 2)
        envelope = np.exp(-zeta * omega_n * t)
        return theta_ref_deg * (1.0 - envelope * (np.cos(wd * t) + (zeta / np.sqrt(1.0 - zeta ** 2)) * np.sin(wd * t)))
    elif abs(zeta - 1.0) <= 1e-12:
        return theta_ref_deg * (1.0 - np.exp(-omega_n * t) * (1.0 + omega_n * t))
    else:
        rt = np.sqrt(zeta ** 2 - 1.0)
        s1 = -omega_n * (zeta - rt)
        s2 = -omega_n * (zeta + rt)
        return theta_ref_deg * (1.0 - (s2 * np.exp(s1 * t) - s1 * np.exp(s2 * t)) / (s2 - s1))


def compute_step_metrics(res, omega_n=OMEGA_N, zeta=1.0, theta_ref_deg=THETA_REF_DEG):
    t = res["t"]
    th = res["theta_deg"]
    peak_idx = int(np.argmax(th))
    peak_deg = float(th[peak_idx])
    peak_time = float(t[peak_idx])
    overshoot_pct = max(0.0, (peak_deg - theta_ref_deg) / theta_ref_deg * 100.0)
    ss_error_deg = abs(theta_ref_deg - float(th[-1]))

    # 10% to 90% rise time
    t10 = next((ti for ti, val in zip(t, th) if val >= 0.10 * theta_ref_deg), np.nan)
    t90 = next((ti for ti, val in zip(t, th) if val >= 0.90 * theta_ref_deg), np.nan)
    rise_time = float(t90 - t10) if not (np.isnan(t10) or np.isnan(t90)) else np.nan

    # 2% settling time: last time |theta - ref| > 0.02 * ref
    outside = np.where(np.abs(th - theta_ref_deg) > 0.02 * theta_ref_deg)[0]
    settling_time = float(t[outside[-1] + 1]) if len(outside) > 0 and outside[-1] + 1 < len(t) else (
        0.0 if len(outside) == 0 else np.nan
    )

    # Analytical comparisons
    th_exact = analytical_second_order_step(t, theta_ref_deg, omega_n, zeta)
    max_analytical_err_deg = float(np.max(np.abs(th - th_exact)))
    theo_overshoot_pct = float(100.0 * np.exp(-np.pi * zeta / np.sqrt(1.0 - zeta ** 2))) if zeta < 1.0 else 0.0

    l_drift = float(np.max(np.abs(res["L_total"] - res["L_total"][0])))
    e_res = float(np.max(np.abs(res["energy_residual"])))

    return {
        "overshoot_pct": overshoot_pct,
        "theo_overshoot_pct": theo_overshoot_pct,
        "peak_time_s": peak_time if overshoot_pct > 0.01 else np.nan,
        "rise_time_s": rise_time,
        "settling_time_2pct_s": settling_time,
        "ss_error_deg": ss_error_deg,
        "peak_omega_b_rad_s": float(np.max(np.abs(res["omega_b"]))),
        "peak_omega_w_rad_s": float(np.max(np.abs(res["omega_w"]))),
        "peak_omega_w_rpm": float(np.max(np.abs(res["omega_w_rpm"]))),
        "peak_tau_m_mNm": float(np.max(np.abs(res["tau_m"])) * 1000.0),
        "peak_power_mW": float(np.max(np.abs(res["P_motor"])) * 1000.0),
        "peak_E_rot_mJ": float(np.max(res["E_total"]) * 1000.0),
        "control_impulse_mNms": res["control_impulse_Nms"] * 1000.0,
        "max_analytical_err_deg": max_analytical_err_deg,
        "max_L_drift_Nms": l_drift,
        "max_energy_residual_J": e_res,
    }


def verify_physics_and_numerics(cases_dict):
    """Run independent physics & numerical integrity assertions and return report dict."""
    checks = {}

    # 1. Conservation of angular momentum when tau_d == 0
    for name in ("open_loop", "underdamped", "critically_damped", "overdamped", "torque_limited"):
        res = cases_dict[name]
        l_drift = float(np.max(np.abs(res["L_total"] - res["L_total"][0])))
        assert l_drift < 1e-10, f"Angular momentum drifted in {name}: {l_drift}"
        checks[f"L_drift_{name}_Nms"] = l_drift

    # 2. Work-energy balance across ALL runs (including disturbance & saturation)
    for name, res in cases_dict.items():
        e_err = float(np.max(np.abs(res["energy_residual"])))
        assert e_err < 1e-8, f"Work-energy residual too large in {name}: {e_err}"
        checks[f"energy_err_{name}_J"] = e_err

    # 3. Counter-rotation speed ratio check from rest (omega_w / omega_b == -I_b / I_w)
    res_open = cases_dict["open_loop"]
    mask = np.abs(res_open["omega_b"]) > 0.05
    ratio_measured = res_open["omega_w"][mask] / res_open["omega_b"][mask]
    ratio_expected = -(I_B / I_W)
    ratio_err = float(np.max(np.abs(ratio_measured - ratio_expected)))
    assert ratio_err < 1e-9, f"Counter-rotation ratio mismatch: {ratio_err}"
    checks["counter_rotation_ratio_expected"] = ratio_expected
    checks["counter_rotation_ratio_err"] = ratio_err

    # 4. External impulse verification on disturbance pulse (dL == integral(tau_d dt))
    res_pulse = cases_dict["dist_pulse"]
    expected_impulse = -0.006 * 2.0  # -0.012 N*m*s
    actual_impulse = float(res_pulse["L_total"][-1] - res_pulse["L_total"][0])
    impulse_err = abs(actual_impulse - expected_impulse)
    assert impulse_err < 1e-7, f"External angular impulse mismatch: {impulse_err}"
    checks["dist_pulse_impulse_err_Nms"] = impulse_err

    return checks


# -----------------------------------------------------------------------------
# 3. Run Cases & Generate the Six Detailed Plots + Telemetry + Tables
# -----------------------------------------------------------------------------
def main():
    print(f"Loaded CAD inertias from: {CAD_SOURCE}")
    print(f"  I_b = {I_B:.8f} kg*m^2 (m_b = {M_B:.4f} kg)")
    print(f"  I_w = {I_W:.8f} kg*m^2 (m_w = {M_W:.4f} kg), I_b/I_w = {I_B/I_W:.4f}")

    # --- Case 1: Open-Loop Counter-Rotation Pulse ---
    def pulse_torque(t, _y):
        return 0.010 if 0.5 <= t < 2.0 else 0.0

    res_open = simulate_system((0.0, 5.0), [0.0, 0.0, 0.0], open_loop_torque_fn=pulse_torque, t_breaks=[0.5, 2.0])

    # --- Case 2: PD Damping Sweep ---
    sweep_specs = [
        ("Underdamped ($\\zeta = 0.35$)", "underdamped", 0.35, "#dc2626", "-"),
        ("Critically damped ($\\zeta = 1.00$, nominal)", "critically_damped", 1.00, "#15803d", "-"),
        ("Overdamped ($\\zeta = 1.80$)", "overdamped", 1.80, "#1d4ed8", "--"),
    ]
    sweep_results = []
    gain_rows = []
    cases_dict = {"open_loop": res_open}

    for label, key, zeta, color, ls in sweep_specs:
        kd_val = 2.0 * zeta * np.sqrt(KP_BASE * I_B)
        res = simulate_system((0.0, 8.0), [0.0, 0.0, 0.0], kp=KP_BASE, kd=kd_val)
        metrics = compute_step_metrics(res, omega_n=OMEGA_N, zeta=zeta)
        sweep_results.append((label, key, zeta, color, ls, kd_val, res, metrics))
        cases_dict[key] = res
        gain_rows.append({
            "case": label.replace("$", "").replace("\\zeta", "zeta"),
            "zeta": zeta,
            "omega_n_rad_s": OMEGA_N,
            "Kp_Nm_per_rad": KP_BASE,
            "Kd_Nm_s_per_rad": kd_val,
            **metrics,
        })

    kd_crit = 2.0 * 1.00 * np.sqrt(KP_BASE * I_B)
    res_crit = cases_dict["critically_damped"]

    # --- Case 3: Disturbance Rejection (Transient Pulse vs Continuous Step) ---
    def dist_pulse(t, _y):
        return -0.006 if 5.0 <= t < 7.0 else 0.0

    def dist_step(t, _y):
        return -0.002 if t >= 5.0 else 0.0

    res_pulse = simulate_system((0.0, 12.0), [0.0, 0.0, 0.0], kp=KP_BASE, kd=kd_crit,
                                disturbance_fn=dist_pulse, t_breaks=[5.0, 7.0])
    res_step_dist = simulate_system((0.0, 12.0), [0.0, 0.0, 0.0], kp=KP_BASE, kd=kd_crit,
                                    disturbance_fn=dist_step, t_breaks=[5.0])
    cases_dict["dist_pulse"] = res_pulse
    cases_dict["dist_step"] = res_step_dist

    # --- Case 4: Saturation & Momentum Desaturation ---
    theta_big_rad = np.deg2rad(120.0)
    kp_fast = 4.0 * KP_BASE
    kd_fast = 2.0 * 1.0 * np.sqrt(kp_fast * I_B)
    res_ideal = simulate_system((0.0, 5.0), [0.0, 0.0, 0.0], theta_ref=theta_big_rad,
                                kp=kp_fast, kd=kd_fast, use_limits=False)
    res_tlim = simulate_system((0.0, 5.0), [0.0, 0.0, 0.0], theta_ref=theta_big_rad,
                               kp=kp_fast, kd=kd_fast, use_limits=True)
    cases_dict["ideal_fast"] = res_ideal
    cases_dict["torque_limited"] = res_tlim

    def dist_persistent(_t, _y):
        return 0.005

    def dist_with_desat(t, _y):
        # Environmental disturbance (+5 mN*m) + external momentum dump (-13 mN*m during t in [4.2, 6.6) s)
        desat = -0.013 if 4.2 <= t < 6.6 else 0.0
        return 0.005 + desat

    res_wsat = simulate_system((0.0, 8.5), [0.0, 0.0, 0.0], theta_ref=THETA_REF_RAD,
                               kp=KP_BASE, kd=kd_crit, disturbance_fn=dist_persistent, use_limits=True)
    res_desat = simulate_system((0.0, 8.5), [0.0, 0.0, 0.0], theta_ref=THETA_REF_RAD,
                                kp=KP_BASE, kd=kd_crit, disturbance_fn=dist_with_desat,
                                use_limits=True, t_breaks=[4.2, 6.6])
    cases_dict["wheel_sat"] = res_wsat
    cases_dict["wheel_desat"] = res_desat

    # Run automated physics & numerical validation checks
    checks = verify_physics_and_numerics(cases_dict)
    print("Verification checks passed:")
    print(f"  Max |dL_total| (nominal PD):   {checks['L_drift_critically_damped_Nms']:.3e} N*m*s")
    print(f"  Max energy residual (nominal): {checks['energy_err_critically_damped_J']:.3e} J")
    print(f"  Max analytical error (nom):    {gain_rows[1]['max_analytical_err_deg']:.3e} deg")
    print(f"  Counter-rotation ratio err:    {checks['counter_rotation_ratio_err']:.3e}")

    # -------------------------------------------------------------------------
    # PLOT 1: Open-Loop Counter-Rotation + Speed Ratio & Energy
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.2, 6.5), sharex=True, dpi=300)
    l1 = ax1.plot(res_open["t"], res_open["theta_deg"], color="#1d4ed8", lw=2.4, label="Body angle $\\theta$ (deg)")
    ax1_r = ax1.twinx()
    ax1_r.spines["top"].set_visible(False)
    l2 = ax1_r.plot(res_open["t"], res_open["omega_b"], color="#dc2626", lw=2.0, ls="--", label="Body rate $\\omega_b$ (rad/s)")
    ax1.set_ylabel("Body Angle $\\theta$ (deg)", color="#1d4ed8", fontweight="bold")
    ax1_r.set_ylabel("Body Rate $\\omega_b$ (rad/s)", color="#dc2626", fontweight="bold")
    ax1.set_title("Plot 1: Open-Loop Counter-Rotation (Wheel Spins CCW, Body Turns CW at $-I_w/I_b$)",
                  fontsize=11.8, fontweight="bold", pad=10)
    lines = l1 + l2
    ax1.legend(lines, [ln.get_label() for ln in lines], loc="lower left", frameon=True, framealpha=0.95)
    ax1.axvspan(0.5, 2.0, color="#fef3c7", alpha=0.55, zorder=0)
    ax1.text(1.54, -165.0,
             f"Motor pulse $\\tau_m = +10$ mN$\\cdot$m\nFinal $\\omega_b = {res_open['omega_b'][-1]:.3f}$ rad/s",
             ha="center", va="center", fontsize=8.2, color="#92400e", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#fffbeb", edgecolor="#f59e0b", alpha=0.95))

    l3 = ax2.plot(res_open["t"], res_open["omega_w"], color="#15803d", lw=2.4,
                  label=f"Wheel speed $\\omega_w$ (final: {res_open['omega_w'][-1]:.2f} rad/s = {res_open['omega_w_rpm'][-1]:.1f} RPM)")
    ax2_r = ax2.twinx()
    ax2_r.spines["top"].set_visible(False)
    l4 = ax2_r.plot(res_open["t"], res_open["tau_m"] * 1000.0, color="#ea580c", lw=1.9, ls=":",
                    label="Motor torque $\\tau_m$ (mN$\\cdot$m)")
    ax2.set_ylabel("Wheel Speed $\\omega_w$ (rad/s)", color="#15803d", fontweight="bold")
    ax2_r.set_ylabel("Motor Torque $\\tau_m$ (mN$\\cdot$m)", color="#ea580c", fontweight="bold")
    ax2.set_xlabel("Time $t$ (s)", fontweight="bold")
    lines2 = l3 + l4
    ax2.legend(lines2, [ln.get_label() for ln in lines2], loc="center right", fontsize=8.5, frameon=True, framealpha=0.95)
    ax2.axvspan(0.5, 2.0, color="#fef3c7", alpha=0.5, zorder=0)
    ax2.text(3.5, 4.0,
             f"Speed ratio $\\omega_w/\\omega_b = -I_b/I_w = -{I_B/I_W:.2f}$\n"
             f"Kinetic energy $E_{{\\mathrm{{rot}}}}(5\\,\\mathrm{{s}}) = {res_open['E_total'][-1]*1000:.1f}$ mJ",
             ha="center", va="center", fontsize=8.5, color="#14532d", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.95))
    fig.tight_layout()
    fig.savefig(os.path.join(SIM_DIR, "01_counter_rotation_open_loop.png"), dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # PLOT 2: Angular Momentum Conservation + Work-Energy Balance Check
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 6.8), sharex="col", dpi=300)
    for col, (res, subtitle) in enumerate([
        (res_open, "Open-Loop Torque Pulse ($\\tau_m = +10$ mN$\\cdot$m)"),
        (res_crit, "Closed-Loop PD Slew ($\\theta_{\\mathrm{ref}} = 45^\\circ$, $\\zeta = 1.0$)"),
    ]):
        ax_m = axes[0, col]
        ax_e = axes[1, col]

        ax_m.plot(res["t"], res["L_body"] * 1000.0, color="#1d4ed8", lw=2.1, label="$L_{\\mathrm{body}} = I_b\\omega_b$")
        ax_m.plot(res["t"], res["L_wheel"] * 1000.0, color="#ea580c", lw=2.1, ls="--", label="$L_{\\mathrm{wheel}} = I_w\\omega_w$")
        ax_m.plot(res["t"], res["L_total"] * 1000.0, color="#0f766e", lw=2.8, label="$L_{\\mathrm{total}} = L_b + L_w$")
        drift = np.max(np.abs(res["L_total"] - res["L_total"][0]))
        ax_m.set_title(subtitle, fontsize=10.8, fontweight="bold")
        ax_m.set_ylabel("Angular Momentum (mN$\\cdot$m$\\cdot$s)", fontweight="bold")
        ax_m.legend(loc="best", fontsize=8.3, frameon=True)
        ax_m.text(0.5, 0.08, f"Max $|\\Delta L_{{\\mathrm{{total}}}}|$ = {drift:.2e} N$\\cdot$m$\\cdot$s (FLAT)",
                  transform=ax_m.transAxes, ha="center", fontsize=8.3, fontweight="bold",
                  color="#0f766e", bbox=dict(boxstyle="round,pad=0.22", facecolor="#f0fdfa", edgecolor="#0f766e"))

        ax_e.plot(res["t"], res["E_body"] * 1000.0, color="#1d4ed8", lw=1.9, label="$E_b = \\frac{1}{2}I_b\\omega_b^2$")
        ax_e.plot(res["t"], res["E_wheel"] * 1000.0, color="#ea580c", lw=1.9, label="$E_w = \\frac{1}{2}I_w\\omega_w^2$")
        ax_e.plot(res["t"], res["E_total"] * 1000.0, color="#0f172a", lw=2.4, label="$E_{\\mathrm{total}} = E_b + E_w$")
        ax_e.plot(res["t"], res["W_motor"] * 1000.0, color="#16a34a", lw=2.0, ls=":", label="$W_m = \\int \\tau_m \\omega_{\\mathrm{rel}}\\,dt$")
        e_res = np.max(np.abs(res["energy_residual"]))
        ax_e.set_xlabel("Time $t$ (s)", fontweight="bold")
        ax_e.set_ylabel("Rotational Energy / Work (mJ)", fontweight="bold")
        ax_e.legend(loc="best", fontsize=8.2, frameon=True)
        badge_x, badge_y = (0.64, 0.45) if col == 0 else (0.58, 0.50)
        ax_e.text(badge_x, badge_y, f"Work-Energy residual\n$|\\Delta E - W_m| = {e_res:.2e}$ J",
                  transform=ax_e.transAxes, ha="center", va="center", fontsize=8.1, fontweight="bold",
                  color="#15803d", bbox=dict(boxstyle="round,pad=0.24", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.96))

    fig.suptitle("Plot 2: Conservation of Angular Momentum & Work-Energy Balance ($\\tau_d = 0$, OpenStax 11.2)",
                 fontsize=12.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(SIM_DIR, "02_angular_momentum_conservation.png"), dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # PLOT 3: PD Gain Sweep + Analytical Comparison
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.4, 7.0), sharex=True, dpi=300)
    ax1.axhline(THETA_REF_DEG, color="#334155", lw=1.3, ls=":", label="Target $\\theta_{\\mathrm{ref}} = 45^\\circ$")
    ax1.axhspan(0.98 * THETA_REF_DEG, 1.02 * THETA_REF_DEG, color="#cbd5e1", alpha=0.35, label="$\\pm 2\\%$ settling band")
    for label, _key, zeta, color, ls, kd_val, res, metrics in sweep_results:
        lbl = (f"{label} — $K_d={kd_val:.4f}$, $M_p={metrics['overshoot_pct']:.1f}\\%$, "
               f"$t_r={metrics['rise_time_s']:.2f}\\,\\mathrm{{s}}$, $t_s={metrics['settling_time_2pct_s']:.2f}\\,\\mathrm{{s}}$")
        ax1.plot(res["t"], res["theta_deg"], color=color, ls=ls, lw=2.3, label=lbl)
        # Overlay exact analytical solution as faint dotted markers on underdamped & critical
        if zeta <= 1.0:
            t_sub = res["t"][::120]
            th_ex = analytical_second_order_step(t_sub, THETA_REF_DEG, OMEGA_N, zeta)
            ax1.scatter(t_sub, th_ex, color=color, s=16, zorder=5, alpha=0.85)
        ax2.plot(res["t"], res["omega_w"], color=color, ls=ls, lw=2.1,
                 label=f"{label} (peak $|\\omega_w|={metrics['peak_omega_w_rad_s']:.2f}$ rad/s)")

    ax1.scatter([], [], color="#475569", s=18, label="Exact analytical 2nd-order ODE (dots, err $< 10^{-4\\circ}$)")
    ax1.set_ylabel("Spacecraft Angle $\\theta$ (deg)", fontweight="bold")
    ax1.set_title("Plot 3: PD Controller Damping Sweep ($K_p = 0.02187$ N$\\cdot$m/rad, $\\omega_n = 1.80$ rad/s, $\\tau_d = 0$)",
                  fontsize=11.5, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=8.0, frameon=True, framealpha=0.96)
    ax2.set_ylabel("Wheel Speed $\\omega_w$ (rad/s)", fontweight="bold")
    ax2.set_xlabel("Time $t$ (s)", fontweight="bold")
    ax2.axhline(0.0, color="#64748b", lw=0.9)
    ax2.legend(loc="lower right", fontsize=8.2, frameon=True, framealpha=0.96)
    fig.tight_layout()
    fig.savefig(os.path.join(SIM_DIR, "03_pd_gain_sweep_damping.png"), dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # PLOT 4: Nominal Critically Damped PD Slew Full Telemetry (+ Power & Energy)
    # -------------------------------------------------------------------------
    fig, axes4 = plt.subplots(4, 1, figsize=(9.4, 9.2), sharex=True, dpi=300)
    ax1, ax2, ax3, ax4 = axes4

    ax1.plot(res_crit["t"], res_crit["theta_deg"], color="#15803d", lw=2.5, label="Body angle $\\theta(t)$")
    ax1.axhline(THETA_REF_DEG, color="#334155", lw=1.3, ls="--", label="Target $45.0^\\circ$")
    ax1.axhspan(0.98 * THETA_REF_DEG, 1.02 * THETA_REF_DEG, color="#cbd5e1", alpha=0.3)
    ax1.set_ylabel("Angle $\\theta$ (deg)", fontweight="bold")
    ax1.set_title("Plot 4: Nominal Critically Damped PD Slew Full Telemetry ($K_p = 0.02187$, $K_d = 0.02430$, $\\zeta = 1.00$)",
                  fontsize=11.6, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=8.8)

    l_wb = ax2.plot(res_crit["t"], res_crit["omega_b"], color="#1d4ed8", lw=2.2, label="Body rate $\\omega_b$ (rad/s)")
    ax2_r = ax2.twinx()
    ax2_r.spines["top"].set_visible(False)
    l_ww = ax2_r.plot(res_crit["t"], res_crit["omega_w"], color="#ea580c", lw=2.2, ls="--",
                      label="Wheel rate $\\omega_w$ (rad/s; peak $-52.2$ RPM)")
    ax2.set_ylabel("Body Rate $\\omega_b$ (rad/s)", color="#1d4ed8", fontweight="bold")
    ax2_r.set_ylabel("Wheel Rate $\\omega_w$ (rad/s)", color="#ea580c", fontweight="bold")
    lines_r = l_wb + l_ww
    ax2.legend(lines_r, [ln.get_label() for ln in lines_r], loc="lower right", fontsize=8.6)

    ax3.plot(res_crit["t"], res_crit["tau_m"] * 1000.0, color="#7e22ce", lw=2.2,
             label="Motor torque $\\tau_m$ on wheel (mN$\\cdot$m)")
    ax3.axhline(0.0, color="#64748b", lw=0.9)
    ax3.set_ylabel("Torque $\\tau_m$ (mN$\\cdot$m)", fontweight="bold")
    ax3.legend(loc="lower right", fontsize=8.6)

    l_pm = ax4.plot(res_crit["t"], res_crit["P_motor"] * 1000.0, color="#0891b2", lw=2.1,
                    label="Motor mechanical power $P_m = \\tau_m \\omega_{w,\\mathrm{rel}}$ (mW)")
    ax4_r = ax4.twinx()
    ax4_r.spines["top"].set_visible(False)
    l_et = ax4_r.plot(res_crit["t"], res_crit["E_total"] * 1000.0, color="#0f172a", lw=2.0, ls=":",
                      label="Total kinetic energy $E_{\\mathrm{rot}}$ (mJ)")
    ax4.axhline(0.0, color="#64748b", lw=0.8)
    ax4.set_ylabel("Power $P_m$ (mW)", color="#0891b2", fontweight="bold")
    ax4_r.set_ylabel("Energy $E_{\\mathrm{rot}}$ (mJ)", color="#0f172a", fontweight="bold")
    ax4.set_xlabel("Time $t$ (s)", fontweight="bold")
    lines_e = l_pm + l_et
    ax4.legend(lines_e, [ln.get_label() for ln in lines_e], loc="upper right", fontsize=8.4)
    fig.tight_layout()
    fig.savefig(os.path.join(SIM_DIR, "04_nominal_pd_slew_full_state.png"), dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # PLOT 5: Disturbance Rejection — Transient Pulse vs Continuous Step
    # -------------------------------------------------------------------------
    droop_deg = np.rad2deg(-0.002 / KP_BASE)
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(9.4, 7.8), sharex=True, dpi=300)
    for ax in (ax1, ax2, ax3):
        ax.axvspan(5.0, 7.0, color="#f3e8ff", alpha=0.85, zorder=0)

    ax1.plot(res_pulse["t"], res_pulse["theta_deg"], color="#1d4ed8", lw=2.4,
             label="Transient pulse ($\\tau_d = -6$ mN$\\cdot$m for $5 \\leq t \\leq 7$ s)")
    ax1.plot(res_step_dist["t"], res_step_dist["theta_deg"], color="#0891b2", lw=2.2, ls="--",
             label=f"Continuous step ($\\tau_d = -2$ mN$\\cdot$m for $t \\geq 5$ s; PD droop $\\Delta\\theta_{{\\mathrm{{ss}}}} = \\tau_d/K_p = {droop_deg:.2f}^\\circ$)")
    ax1.axhline(THETA_REF_DEG, color="#334155", lw=1.2, ls=":")
    ax1.text(6.0, 14.0, "Pulse window\n$t \\in [5, 7]$ s", ha="center", va="center", fontsize=8.6,
             color="#6b21a8", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#faf5ff", edgecolor="#c084fc", alpha=0.95))
    ax1.set_ylabel("Angle $\\theta$ (deg)", fontweight="bold")
    ax1.set_title("Plot 5: External Disturbance Pulse vs. Continuous Step & Wheel Momentum Storage",
                  fontsize=11.5, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=8.1, framealpha=0.95)

    ax2.plot(res_pulse["t"], res_pulse["omega_w"], color="#ea580c", lw=2.4,
             label=f"Pulse wheel speed (stores impulse: $\\omega_w(\\infty) = {res_pulse['omega_w'][-1]:.2f}$ rad/s)")
    ax2.plot(res_step_dist["t"], res_step_dist["omega_w"], color="#b45309", lw=2.1, ls="--",
             label="Continuous step wheel speed (ramps at $\\tau_d/I_w = -3.11$ rad/s$^2$)")
    ax2.axhline(0.0, color="#64748b", lw=0.9)
    ax2.set_ylabel("Wheel Speed $\\omega_w$ (rad/s)", fontweight="bold")
    ax2.legend(loc="lower left", fontsize=8.3, framealpha=0.95)

    ax3.plot(res_pulse["t"], res_pulse["L_total"] * 1000.0, color="#0f766e", lw=2.4,
             label="Pulse $L_{\\mathrm{total}}$ (slope $= \\tau_d$, final $-12.0$ mN$\\cdot$m$\\cdot$s)")
    ax3.plot(res_step_dist["t"], res_step_dist["L_total"] * 1000.0, color="#0d9488", lw=2.1, ls="--",
             label="Continuous step $L_{\\mathrm{total}}$ (slope $= -2.0$ mN$\\cdot$m$\\cdot$s/s)")
    ax3.set_ylabel("$L_{\\mathrm{total}}$ (mN$\\cdot$m$\\cdot$s)", fontweight="bold")
    ax3.set_xlabel("Time $t$ (s)", fontweight="bold")
    ax3.legend(loc="lower left", fontsize=8.3, framealpha=0.95)
    fig.tight_layout()
    fig.savefig(os.path.join(SIM_DIR, "05_disturbance_rejection.png"), dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # PLOT 6: Step Response — Torque Clipping & Speed Saturation + Desaturation
    # -------------------------------------------------------------------------
    sat_idx = np.where(np.abs(res_wsat["omega_w_rel"]) >= 0.995 * OMEGA_W_MAX)[0]
    t_sat = float(res_wsat["t"][sat_idx[0]]) if len(sat_idx) > 0 else np.nan

    fig, axes6 = plt.subplots(2, 2, figsize=(12.0, 7.3), dpi=300)
    ax_tl, ax_tr = axes6[0]
    ax_bl, ax_br = axes6[1]

    # Left column: Torque saturation during aggressive 120 deg slew
    ax_tl.plot(res_ideal["t"], res_ideal["theta_deg"], color="#64748b", ls="--", lw=2.0, label="Ideal unlimited PD")
    ax_tl.plot(res_tlim["t"], res_tlim["theta_deg"], color="#dc2626", lw=2.4,
               label=f"Torque-limited ($|\\tau_m| \\leq {TAU_MAX*1000:.0f}$ mN$\\cdot$m)")
    ax_tl.axhline(120.0, color="#0f172a", ls=":", lw=1.1)
    ax_tl.set_title("A. Torque-Limited $120^\\circ$ Aggressive Slew", fontsize=11, fontweight="bold")
    ax_tl.set_ylabel("Body Angle $\\theta$ (deg)", fontweight="bold")
    ax_tl.legend(loc="lower right", fontsize=8.3)

    ax_bl.plot(res_ideal["t"], res_ideal["tau_m"] * 1000.0, color="#64748b", ls="--", lw=1.9, label="Ideal PD torque (peak $-183$ mN$\\cdot$m)")
    ax_bl.plot(res_tlim["t"], res_tlim["tau_m"] * 1000.0, color="#dc2626", lw=2.3, label="Clipped motor torque $\\tau_m$")
    ax_bl.axhline(TAU_MAX * 1000.0, color="#991b1b", ls=":", lw=1.1)
    ax_bl.axhline(-TAU_MAX * 1000.0, color="#991b1b", ls=":", lw=1.1)
    ax_bl.set_ylabel("Motor Torque $\\tau_m$ (mN$\\cdot$m)", fontweight="bold")
    ax_bl.set_xlabel("Time $t$ (s)", fontweight="bold")
    ax_bl.legend(loc="lower right", fontsize=8.3)

    # Right column: Speed saturation vs Momentum Desaturation under +5 mN*m disturbance
    ax_tr.axvspan(4.2, 6.6, color="#ecfeff", alpha=0.9, zorder=0)
    ax_tr.plot(res_wsat["t"], res_wsat["theta_deg"], color="#1d4ed8", lw=2.4,
               label="No desaturation (attitude diverges)")
    ax_tr.plot(res_desat["t"], res_desat["theta_deg"], color="#15803d", lw=2.3, ls="-.",
               label="With desaturation pulse ($t \\in [4.2, 6.6]$ s)")
    ax_tr.axhline(THETA_REF_DEG, color="#0f172a", ls=":", lw=1.1, label="Target $45^\\circ$")
    if not np.isnan(t_sat):
        ax_tr.axvline(t_sat, color="#b91c1c", ls="--", lw=1.3)
        ax_tr.annotate(
            f"Saturation hit\n($t \\approx {t_sat:.2f}$ s)",
            xy=(t_sat, 58.0),
            xytext=(2.1, 210.0),
            ha="center", va="center",
            color="#b91c1c", fontsize=8.4, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor="#ef4444", alpha=0.95),
            arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.4),
        )
    ax_tr.set_title("B. Wheel Saturation & Momentum Dumping ($\\tau_d = +5$ mN$\\cdot$m)", fontsize=11, fontweight="bold")
    ax_tr.set_ylabel("Body Angle $\\theta$ (deg)", fontweight="bold")
    ax_tr.legend(loc="upper left", fontsize=8.1, framealpha=0.95)

    ax_br.axvspan(4.2, 6.6, color="#ecfeff", alpha=0.9, zorder=0)
    ax_br.plot(res_wsat["t"], res_wsat["omega_w_rel"], color="#ea580c", lw=2.4,
               label="Relative speed $\\omega_{w,\\mathrm{rel}}$ (saturated)")
    ax_br.plot(res_desat["t"], res_desat["omega_w_rel"], color="#15803d", lw=2.3, ls="-.",
               label="Relative speed (desaturated)")
    ax_br.axhline(OMEGA_W_MAX, color="#b91c1c", ls="--", lw=1.3,
                  label=f"Limit $+\\omega_{{w,\\max}} = {OMEGA_W_MAX:.0f}$ rad/s ({OMEGA_W_MAX*RAD_S_TO_RPM:.0f} RPM)")
    if not np.isnan(t_sat):
        ax_br.axvline(t_sat, color="#b91c1c", ls="--", lw=1.3)
    ax_br.text(5.4, 8.0, "Momentum dump\n$\\tau_{\\mathrm{desat}}=-13$ mN$\\cdot$m", ha="center", va="center",
               fontsize=8.0, color="#0e7490", fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#06b6d4", alpha=0.92))
    ax_br.set_ylabel("Relative Wheel Speed (rad/s)", fontweight="bold")
    ax_br.set_xlabel("Time $t$ (s)", fontweight="bold")
    ax_br.legend(loc="lower right", fontsize=8.0, framealpha=0.95)

    fig.suptitle("Plot 6: Actuator Limits — Motor Torque Clipping, Wheel Speed Saturation & Desaturation",
                 fontsize=12.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(SIM_DIR, "06_step_response.png"), dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 4. Export Nominal Telemetry CSV, Gain Table, and Validation Notes
    # -------------------------------------------------------------------------
    telemetry_path = os.path.join(SIM_DIR, "nominal_slew_telemetry.csv")
    with open(telemetry_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "t_s", "theta_deg", "omega_b_rad_s", "omega_w_rad_s", "omega_w_rpm",
            "omega_w_rel_rad_s", "tau_m_Nm", "P_motor_W", "E_total_J",
            "L_body_Nms", "L_wheel_Nms", "L_total_Nms",
        ])
        for i in range(0, len(res_crit["t"]), 10):  # 0.04 s cadence for compact readable table
            w.writerow([
                f"{res_crit['t'][i]:.4f}",
                f"{res_crit['theta_deg'][i]:.6f}",
                f"{res_crit['omega_b'][i]:.8f}",
                f"{res_crit['omega_w'][i]:.8f}",
                f"{res_crit['omega_w_rpm'][i]:.4f}",
                f"{res_crit['omega_w_rel'][i]:.8f}",
                f"{res_crit['tau_m'][i]:.8f}",
                f"{res_crit['P_motor'][i]:.8f}",
                f"{res_crit['E_total'][i]:.8f}",
                f"{res_crit['L_body'][i]:.10f}",
                f"{res_crit['L_wheel'][i]:.10f}",
                f"{res_crit['L_total'][i]:.10f}",
            ])

    csv_path = os.path.join(SIM_DIR, "gain_table.csv")
    fieldnames = [
        "case", "zeta", "omega_n_rad_s", "Kp_Nm_per_rad", "Kd_Nm_s_per_rad",
        "overshoot_pct", "theo_overshoot_pct", "peak_time_s", "rise_time_s",
        "settling_time_2pct_s", "ss_error_deg", "peak_omega_b_rad_s",
        "peak_omega_w_rad_s", "peak_omega_w_rpm", "peak_tau_m_mNm",
        "peak_power_mW", "peak_E_rot_mJ", "control_impulse_mNms",
        "max_analytical_err_deg", "max_L_drift_Nms", "max_energy_residual_J",
    ]
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(gain_rows)

    md_lines = [
        "# PD Controller Gain & Response Table (`03_Simulation`)",
        "",
        f"Source inertias: `{CAD_SOURCE}` ($I_b = {I_B:.8f}\\;\\text{{kg}}\\cdot\\text{{m}}^2$, $I_w = {I_W:.8f}\\;\\text{{kg}}\\cdot\\text{{m}}^2$).",
        f"Target step: $\\theta_{{\\text{{ref}}}} = {THETA_REF_DEG:.1f}^\\circ$ ($\\omega_n = {OMEGA_N:.2f}\\;\\text{{rad/s}}$), actuator limits $\\tau_{{\\max}} = {TAU_MAX:.3f}\\;\\text{{N}}\\cdot\\text{{m}}$, $\\omega_{{w,\\max}} = {OMEGA_W_MAX:.1f}\\;\\text{{rad/s}}$ ($286.5\\;\\text{{RPM}}$).",
        "",
        "| Case | $\\zeta$ | $K_p$ ($\\text{N}\\cdot\\text{m/rad}$) | $K_d$ ($\\text{N}\\cdot\\text{m}\\cdot\\text{s/rad}$) | Sim / Exact $M_p$ (%) | Rise $t_r$ (s) | 2% Settle $t_s$ (s) | Peak $|\\omega_w|$ (rad/s / RPM) | Peak $|\\tau_m|$ (mN$\\cdot$m) | Peak $P_m$ (mW) | Peak $E_{\\text{rot}}$ (mJ) | Impulse $\\int|\\tau_m|dt$ (mN$\\cdot$m$\\cdot$s) | Analytical Err (deg) | Max $|\\Delta L_{\\text{total}}|$ ($\\text{N}\\cdot\\text{m}\\cdot\\text{s}$) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in gain_rows:
        md_lines.append(
            f"| {r['case']} | {r['zeta']:.2f} | {r['Kp_Nm_per_rad']:.6f} | {r['Kd_Nm_s_per_rad']:.6f} | "
            f"{r['overshoot_pct']:.2f} / {r['theo_overshoot_pct']:.2f} | {r['rise_time_s']:.3f} | {r['settling_time_2pct_s']:.3f} | "
            f"{r['peak_omega_w_rad_s']:.2f} / {r['peak_omega_w_rpm']:.1f} | {r['peak_tau_m_mNm']:.2f} | "
            f"{r['peak_power_mW']:.1f} | {r['peak_E_rot_mJ']:.2f} | {r['control_impulse_mNms']:.2f} | "
            f"{r['max_analytical_err_deg']:.2e} | {r['max_L_drift_Nms']:.2e} |"
        )
    with open(os.path.join(SIM_DIR, "gain_table.md"), "w") as f:
        f.write("\n".join(md_lines) + "\n")

    tlim_metrics = compute_step_metrics(res_tlim, omega_n=2.0 * OMEGA_N, zeta=1.0, theta_ref_deg=120.0)
    ideal_metrics = compute_step_metrics(res_ideal, omega_n=2.0 * OMEGA_N, zeta=1.0, theta_ref_deg=120.0)

    notes = f"""# Simulation Validation Notes & Plot Captions (`03_Simulation`)

## 1. Automated Physics & Numerical Verification Results
1. **Angular Momentum Conservation ($\\tau_d = 0$, FBD 3 / OpenStax 11.2)**:
   - Open-loop pulse max $|\\Delta L_{{\\text{{total}}}}| = {checks['L_drift_open_loop_Nms']:.3e}\\;\\text{{N}}\\cdot\\text{{m}}\\cdot\\text{{s}}$
   - Underdamped PD slew max $|\\Delta L_{{\\text{{total}}}}| = {checks['L_drift_underdamped_Nms']:.3e}\\;\\text{{N}}\\cdot\\text{{m}}\\cdot\\text{{s}}$
   - Critically damped nominal PD slew max $|\\Delta L_{{\\text{{total}}}}| = {checks['L_drift_critically_damped_Nms']:.3e}\\;\\text{{N}}\\cdot\\text{{m}}\\cdot\\text{{s}}$
   - Overdamped PD slew max $|\\Delta L_{{\\text{{total}}}}| = {checks['L_drift_overdamped_Nms']:.3e}\\;\\text{{N}}\\cdot\\text{{m}}\\cdot\\text{{s}}$
   - Torque-limited $120^\\circ$ slew max $|\\Delta L_{{\\text{{total}}}}| = {checks['L_drift_torque_limited_Nms']:.3e}\\;\\text{{N}}\\cdot\\text{{m}}\\cdot\\text{{s}}$
   - All five cases plot flat to machine precision ($< 10^{{-16}}\\text{{ N}}\\cdot\\text{{m}}\\cdot\\text{{s}}$), verifying that torque limits conserve total angular momentum when $\\tau_d = 0$.
2. **Work-Energy Theorem Balance ($\\Delta E_{{\\text{{rot}}}} = W_{{\\text{{motor}}}} + W_{{\\text{{dist}}}}$)**:
   - Open-loop pulse max energy residual: `{checks['energy_err_open_loop_J']:.3e} J`
   - Nominal PD slew max energy residual: `{checks['energy_err_critically_damped_J']:.3e} J`
   - Saturation case max energy residual: `{checks['energy_err_wheel_sat_J']:.3e} J`
   - Confirms exact mechanical power accounting $P_m = \\tau_m(\\omega_w - \\omega_b)$ and external work $P_d = \\tau_d \\omega_b$.
3. **Analytical vs. Numerical ODE Cross-Check**:
   - Max deviation between RK45 integration (`max_step = 10 ms`, `rtol = 1e-10`, piecewise at switches) and closed-form 2nd-order step response:
     - Underdamped ($\\zeta = 0.35$): `{gain_rows[0]['max_analytical_err_deg']:.3e} deg` (exact overshoot `{gain_rows[0]['theo_overshoot_pct']:.2f}%` vs sim `{gain_rows[0]['overshoot_pct']:.2f}%`)
     - Critically damped ($\\zeta = 1.00$): `{gain_rows[1]['max_analytical_err_deg']:.3e} deg`
     - Overdamped ($\\zeta = 1.80$): `{gain_rows[2]['max_analytical_err_deg']:.3e} deg`
4. **Sign & Counter-Rotation Ratio Verification (FBD 1 & FBD 2)**:
   - Measured ratio $\\omega_w / \\omega_b$ during open-loop spin-up from rest matches $-I_b/I_w = {checks['counter_rotation_ratio_expected']:.4f}$ within `{checks['counter_rotation_ratio_err']:.3e}`.
   - To rotate body CCW ($+\\theta$), PD commands $\\tau_m < 0$ initially (wheel spins CW), then brakes with $\\tau_m > 0$ so both rest cleanly at $\\theta = 45.0^\\circ, \\omega_b = 0, \\omega_w = 0$.

## 2. Disturbance, Saturation & Control Insights
- **Transient Impulse vs. Continuous Disturbance (Plot 5)**:
  - A $2\\;\\text{{s}}$ external pulse ($\\tau_d = -6\\;\\text{{mN}}\\cdot\\text{{m}}$) imparts exact impulse $\\Delta L = -12.0\\;\\text{{mN}}\\cdot\\text{{m}}\\cdot\\text{{s}}$ (numerical error `{checks['dist_pulse_impulse_err_Nms']:.3e} N*m*s`). The PD controller returns the spacecraft to $45.0^\\circ$, while the wheel permanently keeps spinning at $\\omega_w(\\infty) = {res_pulse['omega_w'][-1]:.2f}\\;\\text{{rad/s}}$ ($-178.4\\;\\text{{RPM}}$) to store that angular momentum.
  - Under a continuous step disturbance ($\\tau_d = -2\\;\\text{{mN}}\\cdot\\text{{m}}$), a pure PD controller develops a steady-state pointing droop $\\Delta\\theta_{{\\text{{ss}}}} = \\tau_d / K_p = {droop_deg:.2f}^\\circ$ while the wheel ramps continuously at $\\tau_d / I_w = -3.11\\;\\text{{rad/s}}^2$ until eventual saturation. Adding integral action (PID) removes steady-state droop, though external momentum dumping is still needed to prevent saturation.
- **Motor Torque Limit (Plot 6A)**:
  - For an aggressive $120^\\circ$ slew ($K_p = 4 K_{{p,\\text{{base}}}}$), ideal linear PD demands $-183.2\\;\\text{{mN}}\\cdot\\text{{m}}$ initially; clipping at $\\pm 30\\;\\text{{mN}}\\cdot\\text{{m}}$ extends 2% settling time from `{ideal_metrics['settling_time_2pct_s']:.2f} s` to `{tlim_metrics['settling_time_2pct_s']:.2f} s` while preserving zero overshoot.
- **Wheel Speed Saturation & Momentum Dumping (Plot 6B)**:
  - Under persistent $\\tau_d = +5\\;\\text{{mN}}\\cdot\\text{{m}}$, relative wheel speed hits $+\\omega_{{w,\\max}} = 30.0\\;\\text{{rad/s}}$ ($286.5\\;\\text{{RPM}}$) at $t \\approx {t_sat:.2f}\\;\\text{{s}}$. Because motor back-EMF limits $\\omega_{{w,\\text{{rel}}}} = \\omega_w - \\omega_b$, the motor loses net opposing torque authority and the coupled body+wheel accelerates unboundedly at $\\approx \\tau_d / (I_b + I_w) = 0.676\\;\\text{{rad/s}}^2$.
  - Applying an external desaturation torque ($\\tau_{{\\text{{desat}}}} = -13\\;\\text{{mN}}\\cdot\\text{{m}}$ for $t \\in [4.2, 6.6]\\;\\text{{s}}$, e.g., via magnetorquers or RCS thrusters) dumps the stored momentum, drops wheel speed back into the safe band (`{res_desat['omega_w_rel'][-1]:.1f}` rad/s at `8.5 s`), and restores $45^\\circ$ pointing.
- **Sensor Note (Prototype Hardware Link)**:
  - In a physical prototype (Figures 1–2 with MPU6050 gyro), integrating raw angular rate $\\omega_b + b_{{\\text{{bias}}}}$ accumulates attitude drift $\\Delta\\theta_{{\\text{{drift}}}}(t) = b_{{\\text{{bias}}}} t$; complementary or Kalman fusion with an absolute reference (magnetometer/encoder/star tracker) is needed for long holds.

## 3. Ready-to-Use Plot Captions (For Poster & Slides)
- **Plot 1 (`01_counter_rotation_open_loop.png`)**: Open-loop motor torque pulse ($+10\\;\\text{{mN}}\\cdot\\text{{m}}$ for $1.5\\;\\text{{s}}$) spins the flywheel CCW ($\\omega_w = +23.35\\;\\text{{rad/s}}$ / $223\\;\\text{{RPM}}$) and turns the spacecraft body CW ($\\omega_b = -2.22\\;\\text{{rad/s}}$) at exact ratio $-I_b/I_w = -10.51$.
- **Plot 2 (`02_angular_momentum_conservation.png`)**: Zero-disturbance verification of both conservation of angular momentum ($|\\Delta L_{{\\text{{total}}}}| < 10^{{-16}}\\text{{ N}}\\cdot\\text{{m}}\\cdot\\text{{s}}$) and the rotational work-energy theorem ($|\\Delta E_{{\\text{{rot}}}} - W_m| < 10^{{-6}}\\text{{ J}}$).
- **Plot 3 (`03_pd_gain_sweep_damping.png`)**: PD gain sweep at $K_p = 0.02187\\;\\text{{N}}\\cdot\\text{{m/rad}}$ ($\\omega_n = 1.80\\;\\text{{rad/s}}$) comparing underdamped ($\\zeta=0.35$), critically damped ($\\zeta=1.00$), and overdamped ($\\zeta=1.80$) responses against exact analytical 2nd-order curves.
- **Plot 4 (`04_nominal_pd_slew_full_state.png`)**: Full telemetry of the selected critically damped controller ($K_p = 0.02187$, $K_d = 0.02430$) slewing $45^\\circ$ in $3.24\\;\\text{{s}}$ with zero overshoot, showing angular rates, motor torque, mechanical power ($P_m$), and kinetic energy exchange ($E_{{\\text{{rot}}}}$).
- **Plot 5 (`05_disturbance_rejection.png`)**: Comparison of a $2\\;\\text{{s}}$ external pulse ($-6\\;\\text{{mN}}\\cdot\\text{{m}}$, full attitude recovery with $-18.68\\;\\text{{rad/s}}$ stored wheel momentum) against a continuous $-2\\;\\text{{mN}}\\cdot\\text{{m}}$ step disturbance (steady-state PD droop $\\tau_d/K_p = -5.24^\\circ$ and steady wheel spin-up).
- **Plot 6 (`06_step_response.png`)**: (A) Motor torque saturation at $\\pm 30\\;\\text{{mN}}\\cdot\\text{{m}}$ during a $120^\\circ$ slew vs. ideal PD; (B) wheel speed saturation at $+30\\;\\text{{rad/s}}$ under $+5\\;\\text{{mN}}\\cdot\\text{{m}}$ disturbance ($t \\approx {t_sat:.2f}\\;\\text{{s}}$) contrasted with active momentum dumping restoring $45^\\circ$ attitude.
"""
    with open(os.path.join(SIM_DIR, "simulation_notes.md"), "w") as f:
        f.write(notes)

    print("Generated detailed 6 plots, gain_table.csv/md, nominal_slew_telemetry.csv, and simulation_notes.md.")


if __name__ == "__main__":
    main()
