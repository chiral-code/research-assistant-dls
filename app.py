"""Streamlit UI for dlsfibril.  Run:  streamlit run app.py"""

import matplotlib.pyplot as plt
import numpy as np
import streamlit as st

from dlsfibril import (cumulants_fit, default_tau, fit_rod, g2_model,
                       length_from_dh, model_warnings, parse_correlogram,
                       q_vector, simulate_g2, water_viscosity)

st.set_page_config(page_title="DLS Fibril Sizer", page_icon="🧬", layout="wide")
st.title("🧬 DLS Fibril Sizer")
st.caption("DLS software reports a sphere-equivalent size. For fibrils that number "
           "is not a length. This app models rigid rods instead.")

# ---------------------------------------------------------------- sidebar
with st.sidebar:
    st.header("Instrument and solvent")
    theta = st.number_input("Scattering angle (deg)", 10.0, 175.0, 173.0,
                            help="173 deg is backscatter on a Zetasizer Nano/Pro. "
                                 "Check your instrument.")
    wave_nm = st.number_input("Laser wavelength (nm)", 400.0, 900.0, 633.0)
    n_med = st.number_input("Solvent refractive index", 1.0, 1.7, 1.33)
    T_C = st.number_input("Temperature (C)", 0.0, 80.0, 25.0)
    T = T_C + 273.15
    eta_default = round(water_viscosity(T) * 1e3, 3)
    eta_cP = st.number_input("Viscosity (cP)", 0.2, 5.0, eta_default, step=0.001,
                             format="%.3f",
                             help=f"Default is water at {T_C:.0f} C. PBS at 25 C is "
                                  "about 0.882 cP. Use the value from your run.")
    eta = eta_cP * 1e-3
    q = q_vector(theta, wave_nm * 1e-9, n_med)
    st.metric("1/q", f"{1e9 / q:.0f} nm",
              help="Rods much longer than this are in the qL >> 1 regime.")

INST = dict(theta_deg=theta, wavelength_m=wave_nm * 1e-9, n_medium=n_med,
            T=T, eta=eta)


def note_metric(col, label, value, note):
    """Metric with a grey note under it and no up/down arrow (older Streamlit falls back)."""
    try:
        col.metric(label, value, note, delta_color="off", delta_arrow="off")
    except TypeError:
        col.metric(label, value, note, delta_color="off")


def show_warnings(L_m, d_m):
    for w in model_warnings(L_m, d_m, q):
        st.warning(w)


def g2_plot(tau, series):
    fig, ax = plt.subplots(figsize=(8, 3.0))
    for label, y, style in series:
        if style == "pts":
            ax.semilogx(tau * 1e6, y, ".", ms=3, alpha=0.6, label=label)
        else:
            ax.semilogx(tau * 1e6, y, lw=1.8, label=label)
    ax.set_xlabel("lag time τ (µs)")
    ax.set_ylabel("g₂(τ)")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    return fig


tab_rod, tab_fit, tab_sim, tab_limits = st.tabs(
    ["📏 Rod mode (Z-avg → length)", "📈 Fit correlogram",
     "🧪 Simulate", "⚠️ Model limits"])

# ---------------------------------------------------------------- rod mode
with tab_rod:
    st.subheader("Convert an instrument Z-average into a rod length")
    st.write("Use this when all you have is the reported Z-average. You supply "
             "the fibril diameter from AFM height or TEM.")
    c1, c2 = st.columns(2)
    zavg_nm = c1.number_input("Reported Z-average diameter (nm)", 1.0, 20000.0, 900.0)
    d_nm = c2.number_input("Fibril diameter from AFM/TEM (nm)", 0.5, 500.0, 10.0)
    try:
        L = length_from_dh(zavg_nm * 1e-9, d_nm * 1e-9, T, eta)
        st.metric("Rigid-rod length", f"{L * 1e6:.2f} µm" if L > 1e-6 else f"{L * 1e9:.0f} nm")
        ds = np.geomspace(max(d_nm / 4, 0.5), d_nm * 4, 40)
        Ls = [length_from_dh(zavg_nm * 1e-9, x * 1e-9, T, eta) * 1e6 for x in ds]
        fig, ax = plt.subplots(figsize=(7, 3.2))
        ax.semilogx(ds, Ls, lw=2)
        ax.axvline(d_nm, ls="--", c="gray")
        ax.set_xlabel("assumed diameter (nm)")
        ax.set_ylabel("implied length (µm)")
        ax.grid(alpha=0.3)
        fig.tight_layout()
        st.pyplot(fig)
        plt.close(fig)
        st.caption("Length barely moves with diameter because d enters through ln(L/d).")
        show_warnings(L, d_nm * 1e-9)
        st.info("A Z-average is intensity-weighted and comes from a sphere model at "
                "one angle. Treat this length as an estimate, not a measurement.")
    except ValueError as e:
        st.error(str(e))

# ---------------------------------------------------------------- fit
with tab_fit:
    st.subheader("Fit rod length directly to a correlogram")
    src = st.radio("Data source", ["Simulated example", "Upload file", "Paste text"],
                   horizontal=True)
    c1, c2, c3 = st.columns(3)
    tau_unit = c1.selectbox("τ unit in file", ["us", "ms", "s", "ns"])
    minus_one = c2.checkbox("Column 2 is g₂ − 1")
    d_fit_nm = c3.number_input("Fixed diameter (nm)", 0.5, 500.0, 10.0, key="dfit",
                               help="DLS at one angle cannot determine diameter. "
                                    "Take it from AFM height or TEM.")
    tau = g2 = None
    try:
        if src == "Simulated example":
            st.caption("3 µm median, 10 nm wide rods, σ = 0.3, β = 0.9, noise 0.002.")
            tau = default_tau()
            g2 = simulate_g2(tau, 3e-6, 10e-9, 0.3, 0.9, 2e-3, seed=1, **INST)
        elif src == "Upload file":
            up = st.file_uploader("Two columns: τ and g₂", type=["csv", "txt", "tsv", "dat"])
            if up is not None:
                tau, g2 = parse_correlogram(up.read().decode("utf-8", "ignore"),
                                            tau_unit, minus_one)
        else:
            txt = st.text_area("Paste two columns: τ and g₂", height=150)
            if txt.strip():
                tau, g2 = parse_correlogram(txt, tau_unit, minus_one)
    except ValueError as e:
        st.error(str(e))

    if tau is not None and st.button("Fit", type="primary"):
        with st.spinner("Fitting..."):
            cum = cumulants_fit(tau, g2, **INST)
            res = fit_rod(tau, g2, d_fit_nm * 1e-9, **INST)
        model = g2_model(tau, res.L_median_m, d_fit_nm * 1e-9, res.sigma_ln,
                         res.beta, res.baseline, **INST)
        st.pyplot(g2_plot(tau, [("data", g2, "pts"), ("rod fit", model, "line")]))
        plt.close("all")
        k = st.columns(5)
        note_metric(k[0], "Median length", f"{res.L_median_m * 1e6:.2f} µm",
                    f"± {res.L_rel_err * 100:.1f}% (stat.)")
        k[1].metric("σ (ln L)", f"{res.sigma_ln:.2f}")
        k[2].metric("β", f"{res.beta:.2f}")
        k[3].metric("RMS residual", f"{res.rms_residual:.4f}")
        note_metric(k[4], "Sphere Z-avg", f"{cum.z_average_m * 1e9:.0f} nm",
                    f"PDI {cum.pdi:.2f}")
        st.info("The ± is statistical only. It does not include diameter error "
                "(a 2× diameter error shifts length ~15% for micron rods, ~30% "
                "for 200 nm rods) or model error.")
        for w in res.warnings:
            st.warning(w)
        if not res.success:
            st.error("The optimizer did not converge. Don't trust this length.")

# ---------------------------------------------------------------- simulate
with tab_sim:
    st.subheader("What would the instrument report for known rods?")
    c1, c2, c3, c4 = st.columns(4)
    L_um = c1.number_input("Median length (µm)", 0.02, 50.0, 1.0)
    d_nm_s = c2.number_input("Diameter (nm)", 0.5, 500.0, 10.0, key="dsim")
    sig = c3.slider("Length spread σ (ln L)", 0.01, 1.0, 0.3)
    noise = c4.select_slider("Noise on g₂", [0.0, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2], 2e-3)
    tau = default_tau()
    g2s = simulate_g2(tau, L_um * 1e-6, d_nm_s * 1e-9, sig, 0.9, noise, seed=0, **INST)
    st.pyplot(g2_plot(tau, [("simulated", g2s, "pts")]))
    plt.close("all")
    cum = cumulants_fit(tau, g2s, **INST)
    naive = length_from_dh(cum.z_average_m, d_nm_s * 1e-9, T, eta)
    k = st.columns(3)
    k[0].metric("Instrument-style Z-avg", f"{cum.z_average_m * 1e9:.0f} nm")
    k[1].metric("PDI", f"{cum.pdi:.2f}")
    note_metric(k[2], "Rod mode on that Z-avg", f"{naive * 1e6:.2f} µm",
                f"true median {L_um:.2f} µm")
    st.caption("Note how far the Z-average is from the real length. Intensity "
               "weighting and the form factor both shift it.")

# ---------------------------------------------------------------- limits
with tab_limits:
    st.subheader("Where does the simple rigid-rod model hold?")
    L_chk = st.number_input("Rod length to check (µm)", 0.01, 50.0, 1.0)
    angles = np.linspace(10, 175, 200)
    qs = q_vector(angles, wave_nm * 1e-9, n_med)
    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.plot(angles, qs * L_chk * 1e-6, lw=2)
    ax.axhline(3, c="red", ls="--", label="qL = 3")
    ax.set_yscale("log")
    ax.set_xlabel("scattering angle (deg)")
    ax.set_ylabel("qL")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)
    st.markdown("""
- **qL < 3:** translational diffusion dominates the decay. Rod mode is reasonable.
- **qL > 3:** rotation and bending also decay the signal. Single-angle lengths are biased.
  Measure at several angles and extrapolate Γ/q² to q → 0.
- **Aspect ratio > 30:** the end corrections are extrapolated (mild effect on length).
- **Flexible fibrils:** a rigid rod is the wrong shape above roughly 1 µm for many amyloids.
- **Diameter:** never determined by single-angle DLS. Always supply it from AFM or TEM.
""")
