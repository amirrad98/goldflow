"""Local GoldFlow workbench. Launch with streamlit run app.py."""

import argparse

import streamlit as st

from goldflow.cli import DEMO
from goldflow.core.config import load_config
from goldflow.geology import cross_section
from goldflow.pipeline import run
from goldflow.visualization import render

st.set_page_config(page_title="GoldFlow", layout="wide")
parser = argparse.ArgumentParser()
parser.add_argument("--config", default=DEMO)
args, _ = parser.parse_known_args()
base = load_config(args.config)
with st.sidebar.form("run"):
    st.header("Experiment")
    st.caption(f"{base.project.name} · {base.project.mode} inputs")
    h = base.hydrology
    selected = st.multiselect("Compare flows", list(h.discharge_m3_s), default=h.scenarios)
    with st.expander("Discharges (m³/s)"):
        for name, q in h.discharge_m3_s.items():
            h.discharge_m3_s[name] = st.number_input(
                name, min_value=0.0, value=float(q), format="%.3f"
            )
    h.roughness_multiplier = st.number_input(
        "Manning n multiplier", min_value=0.01, value=h.roughness_multiplier
    )
    p = base.particles
    p.count = st.number_input("Parcels", min_value=1, max_value=max(p.count, 10000), value=p.count)
    sizes = st.text_input("Diameters (mm)", ", ".join(f"{d:g}" for d in p.diameters_mm))
    p.density_kg_m3 = st.number_input("Density (kg/m³)", min_value=1000.01, value=p.density_kg_m3)
    p.shape_factor = st.slider("Settling multiplier", 0.01, 1.0, p.shape_factor)
    sim = base.simulation
    sim.duration_seconds = st.number_input(
        "Duration (s)", min_value=sim.timestep_seconds, value=sim.duration_seconds
    )
    sim.remobilization = st.checkbox("Remobilization", sim.remobilization)
    base.project.random_seed = st.number_input(
        "Random seed", min_value=0, value=base.project.random_seed
    )
    with st.expander("Optional data"):
        for name in ("boreholes", "geology", "geophysics"):
            layer = getattr(base.data, name)
            layer.enabled = st.checkbox(name.title(), layer.enabled)
    submitted = st.form_submit_button("Run simulation", type="primary", width="stretch")
if submitted or "experiment" not in st.session_state:
    try:
        h.scenarios = selected
        p.diameters_mm = [float(s) for s in sizes.split(",")]
        with st.spinner("Computing trajectories…"):
            exp = run(base)
            st.session_state.experiment = exp
    except (ValueError, RuntimeError, OSError, ArithmeticError) as exc:
        st.error(str(exc))
        st.stop()
exp = st.session_state.experiment
html = render(exp, embedded=True)
if hasattr(st, "iframe"):
    st.iframe(html, height="content")
else:
    import streamlit.components.v1 as components

    components.html(html, height=940, scrolling=True)
if exp.geology.holes or exp.survey is not None:
    with st.expander("Longitudinal section · geology and geophysics", expanded=True):
        st.plotly_chart(
            cross_section(exp.terrain, exp.network, exp.geology, exp.survey), width="stretch"
        )
        st.caption(
            "Projected onto the main channel. A geophysical anomaly alone cannot establish gold content."
        )
with st.expander("Numerical results"):
    st.dataframe(exp.summary, hide_index=True)
    st.dataframe(exp.sorting, hide_index=True)
    if exp.samples is not None:
        st.dataframe(exp.samples, hide_index=True)
    st.download_button("Download summary", exp.summary.to_csv(index=False), "summary.csv")
    st.download_button(
        "Download run configuration", exp.config.model_dump_json(indent=2), "config.json"
    )
