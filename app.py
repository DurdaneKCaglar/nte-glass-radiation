import streamlit as st
import pandas as pd
import numpy as np
import plotly.graph_objects as go

st.set_page_config(
    page_title="NTE Cam Radyasyon Zırhlaması",
    page_icon="🛡️",
    layout="wide"
)

@st.cache_data
def load_data():
    return pd.read_csv("data/processed/phyx_all_series.csv")

df = load_data()

OXIDES = ["La2O3", "Eu2O3", "Gd2O3", "Tb2O3", "Dy2O3", "Tm2O3", "Yb2O3", "Lu2O3", "Y2O3"]
Z_MAP  = {"La2O3": 57, "Eu2O3": 63, "Gd2O3": 64, "Tb2O3": 65,
           "Dy2O3": 66, "Tm2O3": 69, "Yb2O3": 70, "Lu2O3": 71, "Y2O3": 39}
OXIDE_LABELS = {
    "La2O3": "La₂O₃ (Z=57)", "Eu2O3": "Eu₂O₃ (Z=63)", "Gd2O3": "Gd₂O₃ (Z=64)",
    "Tb2O3": "Tb₂O₃ (Z=65)", "Dy2O3": "Dy₂O₃ (Z=66)", "Tm2O3": "Tm₂O₃ (Z=69)",
    "Yb2O3": "Yb₂O₃ (Z=70)", "Lu2O3": "Lu₂O₃ (Z=71)", "Y2O3":  "Y₂O₃ (Z=39)"
}
COLORS = {
    "La2O3": "#1f77b4", "Eu2O3": "#aec7e8", "Gd2O3": "#ff7f0e",
    "Tb2O3": "#ffbb78", "Dy2O3": "#98df8a", "Tm2O3": "#17becf",
    "Yb2O3": "#2ca02c", "Lu2O3": "#9467bd", "Y2O3":  "#d62728"
}
KEY_E = {"Na-22": 0.511, "Cs-137": 0.662, "Co-60 (1.17)": 1.173, "Co-60 (1.33)": 1.333}
CONCS = [1, 3, 5, 10, 15, 20]

st.title("🛡️ NTE Oksit Katkılı Sodyum Borat Cam — Radyasyon Zırhlaması")
st.markdown("**50B₂O₃ – (50-x)Na₂O – xRE₂O₃** | RE = La, Eu, Gd, Tb, Dy, Tm, Yb, Lu, Y")
st.divider()

# ── Sidebar ───────────────────────────────────────────────────────────────────
with st.sidebar:
    st.header("Parametreler")
    selected_oxide = st.selectbox("Oksit seç", OXIDES,
                                   format_func=lambda o: OXIDE_LABELS[o], index=6)
    selected_x = st.select_slider("Konsantrasyon x (mol%)", options=CONCS, value=20)
    st.divider()
    selected_isotope = st.selectbox("Kaynak izotopu", list(KEY_E.keys()), index=1)
    E_compare = KEY_E[selected_isotope]
    st.divider()
    compare_oxides = st.multiselect("Karşılaştırma — oksitler", OXIDES, default=OXIDES,
                                     format_func=lambda o: OXIDE_LABELS[o])

sample  = df[(df["re_oxide"] == selected_oxide) & (df["conc_mol_pct"] == selected_x)]
density = sample["density_gcm3"].iloc[0]

def get_val(col, E):
    row = sample[abs(sample["E_MeV"] - E) < 0.005]
    return row[col].values[0] if len(row) else None

def get_for(oxide, x, col, E):
    row = df[(df["re_oxide"]==oxide) & (df["conc_mol_pct"]==x) & (abs(df["E_MeV"]-E)<0.005)]
    return row[col].values[0] if len(row) else None

# ── 1. Metrik kartlar ─────────────────────────────────────────────────────────
st.subheader(f"{OXIDE_LABELS[selected_oxide]}  |  x = {selected_x} mol%  |  ρ = {density:.4f} g/cm³")

iso_cards = [("Na-22", 0.511), ("Cs-137", 0.662), ("Co-60", 1.173), ("Co-60", 1.333)]
lbl_cards = ["Na-22 (0.511 MeV)", "Cs-137 (0.662 MeV)", "Co-60 (1.173 MeV)", "Co-60 (1.333 MeV)"]
cols = st.columns(4)
for col, (iso, E), lbl in zip(cols, iso_cards, lbl_cards):
    hvl = get_val("HVL_cm", E)
    mac = get_val("MAC_cm2g", E)
    lac = get_val("LAC_cm1", E)
    mfp = get_val("MFP_cm", E)
    with col:
        st.metric(f"HVL — {lbl}", f"{hvl:.4f} cm" if hvl else "—")
        st.caption(f"MAC = {mac:.5f} cm²/g" if mac else "")
        st.caption(f"LAC = {lac:.5f} cm⁻¹" if lac else "")
        st.caption(f"MFP = {mfp:.4f} cm" if mfp else "")

st.divider()

# ── 2. HVL vs Enerji  +  HVL vs Konsantrasyon ────────────────────────────────
c1, c2 = st.columns(2)

with c1:
    st.subheader("HVL vs Enerji — seçili numune")
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=sample["E_MeV"], y=sample["HVL_cm"],
        mode="lines+markers", name=f"{selected_oxide} x={selected_x}%",
        line=dict(color=COLORS[selected_oxide], width=2), marker=dict(size=5)))
    for iso, E in KEY_E.items():
        hvl = get_val("HVL_cm", E)
        if hvl:
            fig.add_vline(x=E, line_dash="dot", line_color="gray", opacity=0.5)
            fig.add_annotation(x=E, y=hvl, text=iso, showarrow=True,
                               arrowhead=2, ax=35, ay=-30, font=dict(size=10))
    fig.update_layout(xaxis_title="Enerji (MeV)", yaxis_title="HVL (cm)",
                      xaxis_type="log", height=380, margin=dict(t=20, b=40))
    st.plotly_chart(fig, use_container_width=True)

with c2:
    st.subheader(f"HVL vs Konsantrasyon — {selected_isotope}")
    fig = go.Figure()
    for oxide in compare_oxides:
        xs, ys = [], []
        for x in CONCS:
            v = get_for(oxide, x, "HVL_cm", E_compare)
            if v: xs.append(x); ys.append(v)
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines+markers",
            name=OXIDE_LABELS[oxide], line=dict(color=COLORS[oxide], width=2),
            marker=dict(size=7)))
    fig.update_layout(xaxis_title="x (mol%)", yaxis_title="HVL (cm)",
                      height=380, margin=dict(t=20, b=60),
                      legend=dict(orientation="h", yanchor="top", y=-0.25, font=dict(size=10)))
    st.plotly_chart(fig, use_container_width=True)

st.divider()

# ── 3. x=20 Sıralama çubuğu  +  Z vs HVL saçılım ────────────────────────────
c3, c4 = st.columns(2)

with c3:
    st.subheader(f"HVL Sıralaması — x=20 mol%, {selected_isotope}")
    bar_data = []
    for oxide in OXIDES:
        v = get_for(oxide, 20, "HVL_cm", E_compare)
        if v: bar_data.append((oxide, v))
    bar_data.sort(key=lambda t: t[1])
    fig = go.Figure(go.Bar(
        x=[OXIDE_LABELS[o] for o, _ in bar_data],
        y=[v for _, v in bar_data],
        marker_color=[COLORS[o] for o, _ in bar_data],
        text=[f"{v:.3f}" for _, v in bar_data],
        textposition="outside"
    ))
    fig.update_layout(yaxis_title="HVL (cm)", height=380,
                      margin=dict(t=20, b=80), xaxis_tickangle=-30)
    st.plotly_chart(fig, use_container_width=True)

with c4:
    st.subheader(f"HVL vs Atomik Numara (Z) — x=20 mol%, {selected_isotope}")
    z_vals, hvl_vals, labels, colors = [], [], [], []
    for oxide in OXIDES:
        v = get_for(oxide, 20, "HVL_cm", E_compare)
        if v:
            z_vals.append(Z_MAP[oxide])
            hvl_vals.append(v)
            labels.append(OXIDE_LABELS[oxide])
            colors.append(COLORS[oxide])
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=z_vals, y=hvl_vals, mode="lines+markers",
        line=dict(color="gray", width=1, dash="dot"),
        marker=dict(size=12, color=colors, line=dict(width=1, color="black")),
        text=labels, textposition="top center", hovertemplate="%{text}<br>Z=%{x}<br>HVL=%{y:.4f} cm<extra></extra>"))
    fig.update_layout(xaxis_title="Atomik Numara Z", yaxis_title="HVL (cm)",
                      height=380, margin=dict(t=20, b=40))
    st.plotly_chart(fig, use_container_width=True)

st.divider()

# ── 4. MAC karşılaştırması  +  LAC karşılaştırması ───────────────────────────
c5, c6 = st.columns(2)

with c5:
    st.subheader(f"MAC vs Konsantrasyon — {selected_isotope}")
    fig = go.Figure()
    for oxide in compare_oxides:
        xs, ys = [], []
        for x in CONCS:
            v = get_for(oxide, x, "MAC_cm2g", E_compare)
            if v: xs.append(x); ys.append(v)
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines+markers",
            name=OXIDE_LABELS[oxide], line=dict(color=COLORS[oxide], width=2),
            marker=dict(size=7)))
    fig.update_layout(xaxis_title="x (mol%)", yaxis_title="MAC (cm²/g)",
                      height=350, margin=dict(t=20, b=60),
                      legend=dict(orientation="h", yanchor="top", y=-0.25, font=dict(size=10)))
    st.plotly_chart(fig, use_container_width=True)

with c6:
    st.subheader(f"MFP vs Konsantrasyon — {selected_isotope}")
    fig = go.Figure()
    for oxide in compare_oxides:
        xs, ys = [], []
        for x in CONCS:
            v = get_for(oxide, x, "MFP_cm", E_compare)
            if v: xs.append(x); ys.append(v)
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines+markers",
            name=OXIDE_LABELS[oxide], line=dict(color=COLORS[oxide], width=2),
            marker=dict(size=7)))
    fig.update_layout(xaxis_title="x (mol%)", yaxis_title="MFP (cm)",
                      height=350, margin=dict(t=20, b=60),
                      legend=dict(orientation="h", yanchor="top", y=-0.25, font=dict(size=10)))
    st.plotly_chart(fig, use_container_width=True)

st.divider()

# ── 5. Tüm parametreler tablosu  +  x=20 karşılaştırma tablosu ──────────────
c7, c8 = st.columns(2)

with c7:
    st.subheader("Tüm parametreler — seçili numune")
    disp = sample[["E_MeV","MAC_cm2g","LAC_cm1","HVL_cm","TVL_cm","MFP_cm"]].copy()
    disp.columns = ["E (MeV)","MAC (cm²/g)","LAC (cm⁻¹)","HVL (cm)","TVL (cm)","MFP (cm)"]
    st.dataframe(disp.style.format("{:.5f}"), height=420, use_container_width=True)

with c8:
    st.subheader(f"x=20 mol% karşılaştırması — {selected_isotope}")
    rows = []
    for oxide in OXIDES:
        sub = df[(df["re_oxide"]==oxide) & (df["conc_mol_pct"]==20)]
        row = sub[abs(sub["E_MeV"]-E_compare)<0.005]
        if len(row):
            r = row.iloc[0]
            rows.append({"Oksit": OXIDE_LABELS[oxide],
                         "Z": Z_MAP[oxide],
                         "ρ (g/cm³)": f"{r['density_gcm3']:.4f}",
                         "MAC": f"{r['MAC_cm2g']:.5f}",
                         "LAC": f"{r['LAC_cm1']:.5f}",
                         "HVL (cm)": f"{r['HVL_cm']:.4f}",
                         "MFP (cm)": f"{r['MFP_cm']:.4f}"})
    cdf = pd.DataFrame(rows)
    hvl_list = [float(r["HVL (cm)"]) for r in rows]
    best_idx = hvl_list.index(min(hvl_list))
    def hl(row):
        return ["background-color:#d4edda;font-weight:bold" if row.name==best_idx else "" for _ in row]
    st.dataframe(cdf.style.apply(hl, axis=1), use_container_width=True, height=350)
    best = rows[best_idx]
    st.success(f"**{best['Oksit']}** → HVL = **{best['HVL (cm)']} cm**")

st.divider()

# ── 6. Pareto Cephesi ─────────────────────────────────────────────────────────
st.subheader("Pareto Cephesi — MOFA & MOPSO (f₁=HVL ↓, f₂=Yoğunluk ↓)")
try:
    pareto = pd.read_csv("results/pareto_fronts.csv")
    pc1, pc2 = st.columns([3, 1])
    with pc1:
        palg = st.radio("Algoritma", ["MOFA", "MOPSO", "İkisi"], horizontal=True)
        pox  = st.multiselect("Oksitler (Pareto)", OXIDES, default=OXIDES,
                               format_func=lambda o: OXIDE_LABELS[o], key="pox")
    fig_p = go.Figure()
    alg_filter = ["MOFA","MOPSO"] if palg=="İkisi" else [palg]
    for alg in alg_filter:
        for oxide in pox:
            sub = pareto[(pareto["algorithm"]==alg)&(pareto["oxide"]==oxide)]
            if sub.empty: continue
            sub = sub.sort_values("HVL_cm")
            fig_p.add_trace(go.Scatter(
                x=sub["HVL_cm"], y=sub["density_gcm3"], mode="lines+markers",
                name=f"{OXIDE_LABELS[oxide]} ({alg})",
                line=dict(color=COLORS[oxide], width=2, dash="solid" if alg=="MOFA" else "dash"),
                marker=dict(symbol="circle" if alg=="MOFA" else "diamond", size=6),
                customdata=sub["x_mol_pct"].values,
                hovertemplate=f"<b>{OXIDE_LABELS[oxide]} ({alg})</b><br>x=%{{customdata:.1f}} mol%<br>HVL=%{{x:.4f}} cm<br>ρ=%{{y:.4f}} g/cm³<extra></extra>"
            ))
    fig_p.update_layout(
        xaxis_title="HVL (cm) ↓", yaxis_title="Yoğunluk ρ (g/cm³) ↓",
        height=500, hovermode="closest",
        legend=dict(orientation="h", yanchor="top", y=-0.18, font=dict(size=10)),
        margin=dict(t=20, b=100))
    fig_p.add_annotation(text="Sol-alt köşe = her iki amaç için en iyi",
        xref="paper", yref="paper", x=0.01, y=0.03,
        showarrow=False, font=dict(size=10, color="gray"))
    st.plotly_chart(fig_p, use_container_width=True)

    with pc2:
        if palg == "İkisi":
            st.markdown("**Min HVL — MOFA vs MOPSO**")
            for oxide in OXIDES:
                sub_m = pareto[(pareto["algorithm"]=="MOFA") &(pareto["oxide"]==oxide)]
                sub_p = pareto[(pareto["algorithm"]=="MOPSO")&(pareto["oxide"]==oxide)]
                if sub_m.empty and sub_p.empty: continue
                st.markdown(f"**{oxide}** (Z={Z_MAP[oxide]})")
                col_m, col_p = st.columns(2)
                if not sub_m.empty:
                    bm = sub_m.loc[sub_m["HVL_cm"].idxmin()]
                    col_m.caption(f"MOFA\n{bm['HVL_cm']:.4f} cm\nx={bm['x_mol_pct']:.1f}%")
                if not sub_p.empty:
                    bp = sub_p.loc[sub_p["HVL_cm"].idxmin()]
                    col_p.caption(f"MOPSO\n{bp['HVL_cm']:.4f} cm\nx={bp['x_mol_pct']:.1f}%")
        else:
            st.markdown(f"**Min HVL ({palg})**")
            for oxide in OXIDES:
                sub = pareto[(pareto["algorithm"]==palg)&(pareto["oxide"]==oxide)]
                if sub.empty: continue
                b = sub.loc[sub["HVL_cm"].idxmin()]
                st.markdown(f"**{oxide}** (Z={Z_MAP[oxide]})")
                st.caption(f"{b['HVL_cm']:.4f} cm @ x={b['x_mol_pct']:.1f}%")

except FileNotFoundError:
    st.warning("results/pareto_fronts.csv bulunamadı.")

# ── Nötron Zırhlama ───────────────────────────────────────────────────────────
st.divider()
st.subheader("Nötron Zırhlama — Termik Nötron (ENDF/B-VIII.0)")
st.caption("Σ_a (makroskopik soğurma tesir kesiti), HVL_n ve MFP_n. "
           "Veri kaynağı: ENDF/B-VIII.0 termik nötron tesir kesitleri.")

try:
    neutron = pd.read_csv("data/processed/neutron_data.csv")

    nc1, nc2 = st.columns([2, 1])

    with nc1:
        n_oxide_sel = st.multiselect(
            "Oksitler (Nötron)", OXIDES, default=OXIDES,
            format_func=lambda o: OXIDE_LABELS[o], key="n_ox"
        )
        fig_n = go.Figure()
        for ox in n_oxide_sel:
            sub = neutron[neutron["oxide"] == ox].sort_values("x_mol_pct")
            fig_n.add_trace(go.Scatter(
                x=sub["x_mol_pct"], y=sub["HVL_n_cm"],
                name=OXIDE_LABELS[ox], mode="lines+markers",
                line=dict(color=COLORS[ox], width=2)
            ))
        fig_n.update_layout(
            xaxis_title="x (mol%)", yaxis_title="HVL_n (cm)",
            title="Termik Nötron HVL — Konsantrasyon",
            height=420, legend=dict(font=dict(size=11))
        )
        st.plotly_chart(fig_n, use_container_width=True)

    with nc2:
        st.markdown("**x = 20 mol% Karşılaştırma**")
        n20 = neutron[neutron["x_mol_pct"] == 20.0].copy()
        n20 = n20.sort_values("HVL_n_cm")
        n20["Oksit"] = n20["oxide"].map(OXIDE_LABELS)
        n20["Σ_a (cm⁻¹)"] = n20["Sigma_a_cm"].map(lambda v: f"{v:.2f}")
        n20["HVL_n (cm)"] = n20["HVL_n_cm"].map(lambda v: f"{v:.5f}")
        n20["MFP_n (cm)"] = n20["MFP_n_cm"].map(lambda v: f"{v:.5f}")
        st.dataframe(n20[["Oksit","Σ_a (cm⁻¹)","HVL_n (cm)","MFP_n (cm)"]].reset_index(drop=True),
                     use_container_width=True, hide_index=True)
        st.info("**Gd₂O₃** termik nötron zırhlamada tüm oksitleri ezici üstünlükle geçiyor "
                "(σ_a ≈ 49 700 barn). Gamma zırhlamada ortalarda olan Gd, nötron için birinci seçim.")

except FileNotFoundError:
    st.warning("data/processed/neutron_data.csv bulunamadı.")

# ── GEANT4 Monte Carlo Doğrulaması ───────────────────────────────────────────
st.divider()
st.subheader("GEANT4 v11.3.2 Doğrulaması — Gamma ve Termal Nötron HP")
st.caption("Fizik listesi: FTFP_BERT_HP | Nötron: G4NDL4.7.1 | Bileşim: x = 20 mol%")

g4_tab1, g4_tab2 = st.tabs(["🔆 Gamma (Cs-137)", "⚛️ Termal Nötron HP"])

with g4_tab1:
    st.markdown("**Cs-137 (0.662 MeV) — 25 cm derinlikte μ_eff, HVL, MFP**")
    gamma_data = {
        "Cam": [
            "Gd₂O₃ (x=20%)", "Gd₂O₃ (x=20%)", "Gd₂O₃ (x=20%)",
            "Lu₂O₃ (x=20%)", "Lu₂O₃ (x=20%)", "Lu₂O₃ (x=20%)",
        ],
        "Yöntem": [
            "Julia / Phy-X (dar ışın)",
            "GEANT4 1M foton",
            "GEANT4 10M foton",
            "Julia / Phy-X (dar ışın)",
            "GEANT4 1M foton",
            "GEANT4 10M foton",
        ],
        "μ (cm⁻¹)": [0.2645, 0.2181, 0.2192, 0.2921, 0.2483, 0.2482],
        "HVL (cm)": [2.621,  3.178,  3.162,  2.372,  2.792,  2.793],
        "MFP (cm)": [3.781,  4.585,  4.562,  3.424,  4.028,  4.029],
        "Fark (HVL)": ["—", "+21.2%", "+20.6%", "—", "+17.7%", "+17.8%"],
    }
    gdf = pd.DataFrame(gamma_data)

    def highlight_geant4(row):
        color = ""
        if "10M" in row["Yöntem"]:
            color = "background-color: #ffe082; color: #000000"
        return [color] * len(row)

    st.dataframe(
        gdf.style.apply(highlight_geant4, axis=1),
        use_container_width=True, hide_index=True
    )
    st.info("**Buildup etkisi:** GEANT4 Gd'de +20.6%, Lu'da +17.8% daha büyük HVL "
            "gösteriyor. Saçılan fotonlar dar ışın Beer-Lambert'te ihmal edildiğinden "
            "GEANT4 daha gerçekçidir. **Lu₂O₃ > Gd₂O₃** sıralaması her iki yöntemde de korunuyor.")

with g4_tab2:
    st.markdown("**Termal nötron (0.0253 eV, 293 K) — FTFP_BERT_HP + G4NDL4.7.1**")
    st.markdown("Dedektör: R=5 cm, d=0.5 cm, 50 dilim (Δd=0.01 cm/dilim)")
    neutron_hp_data = {
        "Cam": [
            "Gd₂O₃ (x=20%)", "Gd₂O₃ (x=20%)", "Gd₂O₃ (x=20%)",
            "Lu₂O₃ (x=20%)", "Lu₂O₃ (x=20%)", "Lu₂O₃ (x=20%)",
        ],
        "Yöntem": [
            "Julia / ENDF-B-VIII.0",
            "GEANT4 HP 1M nötron",
            "GEANT4 HP 10M nötron",
            "Julia / ENDF-B-VIII.0",
            "GEANT4 HP 1M nötron",
            "GEANT4 HP 10M nötron",
        ],
        "μ_eff / Σ_a (cm⁻¹)": [323.82, 320.5, 320.4, 12.44, 12.65, 12.60],
        "HVL_n (cm)":          [0.00214, 0.00216, 0.00216, 0.05571, 0.05477, 0.05503],
        "MFP_n (cm)":          [0.00309, 0.00312, 0.00312, 0.08038, 0.07902, 0.07939],
        "Fark (μ_eff)":        ["—", "−1.0%", "−1.1%", "—", "+1.7%", "+1.3%"],
    }
    ndf = pd.DataFrame(neutron_hp_data)

    def highlight_hp(row):
        color = ""
        if "10M" in row["Yöntem"]:
            color = "background-color: #ffe082; color: #000000"
        return [color] * len(row)

    st.dataframe(
        ndf.style.apply(highlight_hp, axis=1),
        use_container_width=True, hide_index=True
    )
    col_a, col_b = st.columns(2)
    col_a.metric("Gd₂O₃ — GEANT4 HP uyumu", "< 1.1%",
                 delta="323.8 → 320.4 cm⁻¹", delta_color="off")
    col_b.metric("Lu₂O₃ — GEANT4 HP uyumu", "< 1.7%",
                 delta="12.44 → 12.60 cm⁻¹", delta_color="off")
    st.success("GEANT4 v11.3.2 + FTFP_BERT_HP, Julia/ENDF-B-VIII.0 ile **< 2% uyum** "
               "sağlıyor. Önceki FTFP_BERT (Bertini) sonuçları (Gd: 3.3 cm⁻¹) "
               "termal nötron için geçersizdi; HP tablolar doğru fiziksel sonucu veriyor.")

# ── Literatür Karşılaştırması ─────────────────────────────────────────────────
st.divider()
st.subheader("Literatürle Karşılaştırma — Kurşunsuz Cam Sistemleri")
st.caption("Cs-137 (0.662 MeV) enerjisindeki HVL değerleri üzerinden karşılaştırma")

lit_data = {
    "Çalışma": [
        "Bu çalışma", "Bu çalışma",
        "Lakshminarayana 2022", "Almousa 2024",
        "Ilik 2022", "Zenhom 2023", "Almuqrin 2026",
    ],
    "Cam sistemi": [
        "B₂O₃–Na₂O", "B₂O₃–Na₂O",
        "Li–Na–B₂O₃", "SiO₂–Na–B₂O₃+CeF₃",
        "ZnO–B₂O₃", "BaO–Na–B₂O₃", "BaO–TiO₂–ZnO–B₂O₃",
    ],
    "En iyi bileşim": [
        "Lu₂O₃, x=20 mol%", "Gd₂O₃, x=20 mol%",
        "Gd₂O₃+Sm₂O₃", "Gd₂O₃, x=10 mol%",
        "Yb₂O₃, x=1 mol%", "La₂O₃, x=4 mol%", "La₂O₃+Nd₂O₃, x=2 mol%",
    ],
    "ρ (g/cm³)": [3.45, 3.28, 3.22, 2.97, 3.79, 2.88, 4.04],
    "HVL @ Cs-137 (cm)": [2.37, 2.62, 2.72, 2.84, "—*", 2.97, "—*"],
    "Kaynak": [
        "Julia/Phy-X", "Julia/Phy-X",
        "Phy-X+MCNPX", "MCNP",
        "XCOM", "Deneysel", "Phy-X",
    ],
}
ldf = pd.DataFrame(lit_data)

def highlight_our(row):
    if row["Çalışma"] == "Bu çalışma":
        return ["background-color: #ffe082; color: #000000"] * len(row)
    return [""] * len(row)

st.dataframe(
    ldf.style.apply(highlight_our, axis=1),
    use_container_width=True, hide_index=True
)
st.caption("* Cs-137'de sayısal HVL tablosu yok; Almousa değeri 0.6 MeV μm'den hesaplandı.")

lit_c1, lit_c2 = st.columns(2)
with lit_c1:
    st.metric("En iyi rakip (gamma)", "Lakshminarayana 2022", delta="HVL: 2.72 cm — bizden %15 kötü", delta_color="inverse")
    st.metric("Bizim avantajımız", "Lu₂O₃ x=20 mol%", delta="HVL: 2.37 cm — en iyi", delta_color="off")
with lit_c2:
    st.metric("Termal nötron istisnası", "Lakshminarayana 2022", delta="Gd+Sm: σ_T = 736 cm⁻¹ (bizden 2.3×)", delta_color="inverse")
    st.metric("Bizim nötron sonucumuz", "Gd₂O₃ x=20 mol%", delta="Σ_a = 320 cm⁻¹", delta_color="off")

with st.expander("Neden üstünüz? — Detaylı analiz"):
    st.markdown("""
**1. Konsantrasyon avantajı:**
- Ilik (2022): Yb₂O₃ yalnızca **1 mol%** test edilmiş. Kendi makaleleri "daha yüksek mol% ile performans artırılabilir" diyor. Biz bu öneriyi **20 mol%** ile yanıtlıyoruz.
- Almousa (2024): Gd₂O₃ en fazla **10 mol%** ile sınırlı. Biz 20 mol%'te %8 daha iyi sonuç elde ediyoruz.

**2. Matris saflığı:**
SiO₂ (Almousa), ZnO (Ilik, Almuqrin) ve Li₂O (Lakshminarayana) gibi düşük-Z bileşenler, ağır elementin ağırlık fraksiyonunu seyreltir ve HVL'yi yükseltir. Saf **B₂O₃–Na₂O matrisimiz** bu seyreltme etkisinden arınmıştır.

**3. Termal nötron istisnası — Lakshminarayana 2022:**
Gd₂O₃ + Sm₂O₃ kombinasyonu σ_T = **736 cm⁻¹** üretiyor (bizim Gd: 320 cm⁻¹, 2.3× daha iyi).
Ancak aynı sistemin gamma HVL = 2.72 cm — bizim Lu₂O₃'ten %15 kötü.
→ Gamma **VE** termal nötron aynı anda optimize edilememektedir; tek oksit sistemimiz bu dengeyi görünür kılmaktadır.
""")

# ── Proje Özeti ───────────────────────────────────────────────────────────────
st.divider()
st.subheader("Proje Özeti")

with st.expander("Araştırma Sorusu & Yöntem", expanded=True):
    st.markdown("""
**50B₂O₃–(50-x)Na₂O matrisine hangi NTE oksiti, yüzde kaç oranda katarsak en yüksek radyasyon zayıflatma performansını elde ederiz?**

Cam sistemi: sodyum borat matrisine La₂O₃, Eu₂O₃, Gd₂O₃, Tb₂O₃, Dy₂O₃, Tm₂O₃, Yb₂O₃, Lu₂O₃ ve Y₂O₃ ayrı ayrı katıldı.
Konsantrasyon aralığı: x = 1–20 mol%. Enerji aralığı: 0.001–3.0 MeV (33 nokta).

**Hesaplanan parametreler:**
- MAC (kütlesel zayıflatma katsayısı) — NIST XCOM karışım kuralı
- LAC = MAC × ρ
- HVL = ln(2) / LAC
- MFP = 1 / LAC
- TVL = ln(10) / LAC

**Yoğunluk modeli:** ρ(x) = M_ort(x) / Vm(x),  Vm(x) = 27.179 + x·ΔVm
""")

with st.expander("Optimizasyon"):
    st.markdown("""
**Tek amaçlı (FA & PSO):** Ağırlıklı HVL minimizasyonu — Na-22, Cs-137, Co-60 eşit ağırlıklı.
Sonuç: 9 oksitin tamamında x = 20 mol%'te yakınsadı.

**Çok amaçlı (MOFA & MOPSO):** İki hedef — f₁ = HVL ↓ (iyi zırhlama), f₂ = yoğunluk ↓ (hafif cam).
Her oksit için 50 Pareto-optimal nokta bulundu. MOFA ve MOPSO aynı Pareto cephesine yakınsadı.
""")

with st.expander("Genel Sonuç"):
    st.markdown("""
**Gamma zırhlama sıralaması (x = 20 mol%, Cs-137):**
Lu₂O₃ (Z=71) > Yb₂O₃ (Z=70) > Tm₂O₃ (Z=69) > Dy₂O₃ (Z=66) > Tb₂O₃ (Z=65) > Gd₂O₃ (Z=64) > Eu₂O₃ (Z=63) > La₂O₃ (Z=57) >> Y₂O₃ (Z=39)

**Cs-137 (0.662 MeV), x = 20 mol%:**
- En iyi: Lu₂O₃ → HVL ≈ 2.37 cm
- En kötü: Y₂O₃ → HVL ≈ 3.63 cm (%53 daha kalın cam gerektirir)

**Termik nötron zırhlama sıralaması (x = 20 mol%, ENDF/B-VIII.0):**
Gd₂O₃ ≫ Eu₂O₃ > Dy₂O₃ > diğerleri

- Gd₂O₃: Σ_a = 323.82 cm⁻¹, HVL_n = 0.0021 cm (σ_a ≈ 49 700 barn)
- Gd₂O₃ gamma zırhlamada 6. sıradayken nötron zırhlamada açık ara birinci.
- Hem gamma hem nötron zırhlaması gereken uygulamalar için güçlü aday.

**Y₂O₃ notu:** Düşük atomik numarası (Z=39) nedeniyle hem gamma hem nötron zırhlama performansı diğerlerinin belirgin altında.

**Literatürde ilk:** elshabaan2025 bu sistemde yalnızca La, Nd, Gd, Ho, Er, Yb oksitlerini ölçmüştür (x=1 mol%).
**Eu₂O₃, Tb₂O₃, Dy₂O₃, Tm₂O₃, Lu₂O₃ ve Y₂O₃** için 50B₂O₃–50Na₂O matrisindeki parametreler literatürde ilk defa bu çalışmada hesaplandı.

**GEANT4 v11.3.2 Doğrulaması — Gamma ve Termal Nötron HP (x = 20 mol%):**
- Gamma (Cs-137): GEANT4 HVL, Julia/Phy-X'ten %17–21 büyük → buildup etkisi. Lu₂O₃ > Gd₂O₃ sıralaması korunuyor.
- Nötron HP: GEANT4 FTFP_BERT_HP, Julia/ENDF ile < 2% uyum → Gd 320.4 cm⁻¹ (Julia 323.8), Lu 12.60 cm⁻¹ (Julia 12.44).
- 1M ve 10M sonuçları özdeş (fark < 0.5%); 1M istatistiksel olarak yeterli.

**Literatür:** 22 makale tarandı. En kritik kaynak: elshabaan2025 — 50B₂O₃–50Na₂O matrisinde ölçülmüş yoğunluk değerleri, modelimizin kalibrasyon noktası oldu.
""")
