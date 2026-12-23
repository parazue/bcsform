"""Standalone calculators."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from core import auth, calculators

st.set_page_config(page_title="Calculators · BCSForm", page_icon="⚗️", layout="wide")

auth.require_login()
auth.render_sidebar()
st.title("Calculators")

tabs = st.tabs(["Dose Number", "f2 similarity", "Release kinetics",
                "Powder flow", "Nanoparticle solubility"])

with tabs[0]:
    st.subheader("Dose Number and maximum absorbable dose")
    cols = st.columns(3)
    dose = cols[0].number_input("Dose (mg)", 0.01, 10000.0, 200.0)
    solubility = cols[1].number_input("Lowest solubility pH 1.2–6.8 (mg/mL)",
                                      0.000001, 1000.0, 0.01, format="%.6f")
    volume = cols[2].number_input("Volume (mL)", 1.0, 1000.0, 250.0)
    d0 = calculators.dose_number(dose, solubility, volume)
    if d0 is None:
        st.warning("Enter positive values.")
    else:
        st.metric("Dose Number", f"{d0:.3g}")
        st.write("**Highly soluble**" if d0 <= 1 else "**Low solubility** by the "
                 "BCS criterion (D0 above 1).")
        peff = st.number_input("Effective permeability (cm/s), 0 to skip",
                               0.0, 0.1, 0.0, format="%.6f")
        if peff > 0:
            mad = calculators.maximum_absorbable_dose(solubility, peff)
            if mad:
                st.metric("Maximum absorbable dose", f"{mad:.0f} mg")
                if mad < dose:
                    st.warning("The dose exceeds what can be absorbed at this "
                               "solubility and permeability.")

with tabs[1]:
    st.subheader("f1 and f2")
    st.caption("Enter comma-separated percentages at matched time points.")
    reference = st.text_input("Reference profile", "20, 45, 70, 85")
    test = st.text_input("Test profile", "22, 48, 68, 83")
    if st.button("Compare"):
        try:
            ref = [float(v) for v in reference.split(",") if v.strip()]
            tst = [float(v) for v in test.split(",") if v.strip()]
        except ValueError:
            st.warning("Both profiles must be comma-separated numbers.")
        else:
            result = calculators.f2_similarity(ref, tst)
            if result["f2"] is None:
                st.warning(result["error"])
            else:
                cols = st.columns(2)
                cols[0].metric("f2", result["f2"])
                cols[1].metric("f1", calculators.f1_difference(ref, tst))
                st.write(f"Profiles are **{result['verdict']}** "
                         "(f2 of 50 or above is similar).")
                for warning in result["warnings"]:
                    st.warning(warning)

with tabs[2]:
    st.subheader("Release kinetics")
    st.caption("Models are ranked by AIC, not R² — R² always improves with "
               "more parameters and would always pick Korsmeyer-Peppas.")
    times = st.text_input("Times", "5, 10, 20, 30, 45, 60, 90")
    percents = st.text_input("Percent released", "12, 22, 38, 50, 65, 76, 88")
    if st.button("Fit models"):
        try:
            t = [float(v) for v in times.split(",") if v.strip()]
            y = [float(v) for v in percents.split(",") if v.strip()]
        except ValueError:
            st.warning("Both rows must be comma-separated numbers.")
        else:
            fits = calculators.fit_release_models(t, y)
            if not fits:
                st.warning("At least four valid points are needed.")
            else:
                st.dataframe(pd.DataFrame([{
                    "Model": f.model, "R²": f.r2, "Adjusted R²": f.r2_adjusted,
                    "AIC": f.aic,
                    "Parameters": ", ".join(f"{k} = {v}" for k, v in
                                            f.parameters.items()),
                } for f in fits]), width="stretch", hide_index=True)
                st.success(f"Best fit by AIC: **{fits[0].model}**")
                de = calculators.dissolution_efficiency(t, y)
                if de is not None:
                    st.metric("Dissolution efficiency", f"{de}%")

with tabs[3]:
    st.subheader("Powder flow")
    cols = st.columns(2)
    bulk = cols[0].number_input("Bulk density (g/mL)", 0.01, 5.0, 0.35)
    tapped = cols[1].number_input("Tapped density (g/mL)", 0.01, 5.0, 0.48)
    result = calculators.carr_index(bulk, tapped)
    if result["carr"] is None:
        st.warning(result["error"])
    else:
        cols = st.columns(3)
        cols[0].metric("Carr's index", f"{result['carr']}%")
        cols[1].metric("Hausner ratio", result["hausner"])
        cols[2].metric("Flow", result["flow"])
    st.divider()
    cols = st.columns(2)
    height = cols[0].number_input("Cone height (cm)", 0.0, 50.0, 2.5)
    radius = cols[1].number_input("Cone base radius (cm)", 0.01, 50.0, 3.0)
    angle = calculators.angle_of_repose(height, radius)
    if angle is not None:
        st.metric("Angle of repose", f"{angle}°")

with tabs[4]:
    st.subheader("Ostwald–Freundlich solubility gain")
    cols = st.columns(2)
    bulk_sol = cols[0].number_input("Bulk solubility (mg/mL)", 0.000001, 1000.0,
                                    0.01, format="%.6f")
    radius_nm = cols[1].number_input("Particle radius (nm)", 1.0, 100000.0, 100.0)
    nano = calculators.ostwald_freundlich(bulk_sol, radius_nm)
    if nano is None:
        st.warning("Values out of range.")
    else:
        st.metric("Apparent solubility", f"{nano:.4g} mg/mL",
                  delta=f"{(nano / bulk_sol - 1) * 100:.1f}%")
        if nano / bulk_sol < 1.1:
            st.info("Below a 10% gain, size reduction is raising dissolution "
                    "rate rather than solubility. That only helps a "
                    "dissolution-rate-limited compound.")
