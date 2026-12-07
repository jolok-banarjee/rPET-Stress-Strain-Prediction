import os
import string
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXCEL_SRC = os.path.join(REPO_ROOT, "data", "Tensile_Test_Full_Data_ALL_SPECIMENS.xlsx")
OUT_DIR = os.path.join(REPO_ROOT, "data")
os.makedirs(OUT_DIR, exist_ok=True)

DENSITIES = {
    "PLA": 1.24,
    "ABS": 1.06,
    "PETG": 1.25,
    "rPET-1": 1.38,
    "rPET-2": 1.38,
}

SHEET_GROUPS = {
    "ABS": ["ABS_Spec1", "ABS_Spec2", "ABS_Spec3"],
    "PETG": ["PETG_Spec1", "PETG_Spec2", "PETG_Spec3"],
    "PLA": ["PLA_Spec1", "PLA_Spec2", "PLA_Spec3"],
    "rPET-1": ["rPET_1_Spec1", "rPET_1_Spec2", "rPET_1_Spec3"],
    "rPET-2": ["rPET_2_Spec1", "rPET_2_Spec2", "rPET_2_Spec3"],
}

PROPS = [
    "UTS (MPa)",
    "Elongation (%)",
    "Modulus (GPa)",
    "Toughness (MJ/m^3)",
    "Specific Strength (MPa·cm^3/g)",
    "Yield Stress (MPa)",
    "Yield Strain (%)",
]


def mechanical_properties(df_curve: pd.DataFrame, material_name: str) -> dict:
    stress = df_curve["Stress_MPa"].to_numpy(dtype=float)
    strain_percent = df_curve["Strain_Percent"].to_numpy(dtype=float)
    strain_frac = strain_percent / 100.0

    uts_MPa = float(np.max(stress))
    lower_bound = 0.15 * uts_MPa
    upper_bound = 0.45 * uts_MPa
    linear_mask = (stress >= lower_bound) & (stress <= upper_bound)

    if np.sum(linear_mask) > 10:
        lin_strain = strain_frac[linear_mask]
        lin_stress = stress[linear_mask]
        E_MPa, intercept = np.polyfit(lin_strain, lin_stress, 1)
        E_GPa = E_MPa / 1000.0
        strain_zero_frac = -intercept / E_MPa
    else:
        E_MPa = np.nan
        E_GPa = np.nan
        strain_zero_frac = 0.0

    corrected_strain_frac = strain_frac - strain_zero_frac
    valid_idx = corrected_strain_frac >= 0
    if np.any(valid_idx):
        elongation_percent = float(np.max(corrected_strain_frac[valid_idx]) * 100.0)
        toughness_MJm3 = float(np.trapezoid(stress[valid_idx], corrected_strain_frac[valid_idx]))
    else:
        elongation_percent = float(np.max(strain_percent))
        toughness_MJm3 = float(np.trapezoid(stress, strain_frac))

    rho = DENSITIES[material_name]
    specific_strength = uts_MPa / rho

    yield_stress = np.nan
    yield_strain = np.nan
    if not np.isnan(E_MPa) and E_MPa > 0:
        offset = 0.002
        offset_line = E_MPa * (corrected_strain_frac - offset)
        diff = stress - offset_line
        search_mask = stress > upper_bound
        candidate_indices = np.where(search_mask & (diff < 0))[0]
        if len(candidate_indices) > 0:
            i = candidate_indices[0] - 1
            if i >= 0:
                x1, x2 = corrected_strain_frac[i], corrected_strain_frac[i + 1]
                y1, y2 = stress[i], stress[i + 1]
                t = diff[i] / (diff[i] - diff[i + 1] + 1e-12)
                yield_strain = float((x1 + t * (x2 - x1)) * 100.0)
                yield_stress = float(y1 + t * (y2 - y1))
        else:
            peak_idx = int(np.argmax(stress))
            yield_stress = float(stress[peak_idx])
            yield_strain = float(corrected_strain_frac[peak_idx] * 100.0)

    return {
        "UTS (MPa)": uts_MPa,
        "Elongation (%)": elongation_percent,
        "Modulus (GPa)": E_GPa,
        "Toughness (MJ/m^3)": toughness_MJm3,
        "Specific Strength (MPa·cm^3/g)": specific_strength,
        "Yield Stress (MPa)": yield_stress,
        "Yield Strain (%)": yield_strain,
    }


def compact_letter_display(groups_sorted_desc: list, non_sig_pairs: set) -> dict:
    """
    Assign compact letter display (a, b, c...) where 'a' denotes the highest mean group.
    groups_sorted_desc: list of group names sorted from highest mean to lowest mean.
    non_sig_pairs: set of frozenset({g1, g2}) for pairs with p_adj >= 0.05.
    """
    n = len(groups_sorted_desc)
    # Build clique / letter sets greedily
    letter_sets = []
    for i, g in enumerate(groups_sorted_desc):
        # Find existing letter sets that g can join (must be non-significantly different from all members)
        placed = False
        for ls in letter_sets:
            if all(frozenset({g, m}) in non_sig_pairs for m in ls):
                ls.append(g)
                placed = True
        if not placed:
            # Start a new letter set including any earlier groups non-sig with g
            new_set = [m for m in groups_sorted_desc[:i] if frozenset({g, m}) in non_sig_pairs]
            new_set.append(g)
            letter_sets.append(new_set)

    # Remove redundant subsets
    cleaned = []
    for ls in letter_sets:
        s_ls = set(ls)
        if not any(s_ls < set(other) for other in letter_sets if other is not ls):
            cleaned.append(ls)

    letters = string.ascii_lowercase
    cld = {g: "" for g in groups_sorted_desc}
    for idx, ls in enumerate(cleaned):
        ch = letters[idx]
        for g in ls:
            cld[g] += ch
    return cld


def main():
    # 1. Extract all 15 specimens
    rows = []
    for mat, sheets in SHEET_GROUPS.items():
        for idx, sh in enumerate(sheets, start=1):
            df_curve = pd.read_excel(EXCEL_SRC, sheet_name=sh)
            props = mechanical_properties(df_curve, mat)
            props["Material"] = mat
            props["Specimen"] = f"{mat}_Spec{idx}"
            rows.append(props)

    spec_df = pd.DataFrame(rows)[["Material", "Specimen"] + PROPS]

    # 2. Descriptive statistics
    desc_rows = []
    for prop in PROPS:
        for mat in SHEET_GROUPS.keys():
            vals = spec_df.loc[spec_df["Material"] == mat, prop].to_numpy()
            n = len(vals)
            mean = float(np.mean(vals))
            sd = float(np.std(vals, ddof=1))
            cv = (sd / mean * 100.0) if mean != 0 else np.nan
            se = sd / np.sqrt(n)
            t_crit = stats.t.ppf(0.975, df=n - 1)
            ci_low = mean - t_crit * se
            ci_high = mean + t_crit * se
            med = float(np.median(vals))
            q75, q25 = np.percentile(vals, [75, 25])
            desc_rows.append({
                "Property": prop,
                "Material": mat,
                "n": n,
                "Mean": round(mean, 4),
                "SD": round(sd, 4),
                "CV (%)": round(cv, 2),
                "95% CI Lower": round(ci_low, 4),
                "95% CI Upper": round(ci_high, 4),
                "Median": round(med, 4),
                "IQR": round(float(q75 - q25), 4),
                "Min": round(float(np.min(vals)), 4),
                "Max": round(float(np.max(vals)), 4),
            })
    desc_df = pd.DataFrame(desc_rows)

    # 3. ANOVA, Effect Size (eta^2, omega^2), Kruskal-Wallis, Assumption checks, Tukey HSD
    infer_rows = []
    tukey_rows = []
    assump_rows = []
    cld_map = {}  # prop -> {mat: letter}

    materials_order = list(SHEET_GROUPS.keys())
    k = len(materials_order)
    N = len(spec_df)

    for prop in PROPS:
        groups_vals = [spec_df.loc[spec_df["Material"] == m, prop].to_numpy() for m in materials_order]
        all_vals = spec_df[prop].to_numpy()
        grand_mean = float(np.mean(all_vals))

        # One-Way ANOVA
        f_stat, p_anova = stats.f_oneway(*groups_vals)
        ss_between = sum(len(g) * (np.mean(g) - grand_mean) ** 2 for g in groups_vals)
        ss_within = sum(np.sum((g - np.mean(g)) ** 2) for g in groups_vals)
        ss_total = ss_between + ss_within
        df_between = k - 1
        df_within = N - k
        ms_within = ss_within / df_within

        eta_sq = ss_between / ss_total if ss_total > 0 else np.nan
        omega_sq = (ss_between - df_between * ms_within) / (ss_total + ms_within) if (ss_total + ms_within) > 0 else np.nan
        omega_sq = max(0.0, float(omega_sq))

        # Kruskal-Wallis
        h_stat, p_kw = stats.kruskal(*groups_vals)
        eps_sq = h_stat / (N - 1)

        # Assumption checks: Shapiro-Wilk on ANOVA residuals + Levene's test
        residuals = np.concatenate([g - np.mean(g) for g in groups_vals])
        sw_stat, sw_p = stats.shapiro(residuals)
        lev_stat, lev_p = stats.levene(*groups_vals)

        assump_rows.append({
            "Property": prop,
            "Shapiro-Wilk W (Residuals)": round(float(sw_stat), 4),
            "Shapiro-Wilk p": round(float(sw_p), 4),
            "Normality Met (p >= 0.05)": bool(sw_p >= 0.05),
            "Levene F": round(float(lev_stat), 4),
            "Levene p": round(float(lev_p), 4),
            "Equal Variance Met (p >= 0.05)": bool(lev_p >= 0.05),
        })

        # Tukey HSD
        tukey = pairwise_tukeyhsd(endog=spec_df[prop], groups=spec_df["Material"], alpha=0.05)
        summary_data = tukey._results_table.data[1:]
        non_sig_pairs = set()
        for row in summary_data:
            g1, g2, meandiff, p_adj, lower, upper, reject = row
            tukey_rows.append({
                "Property": prop,
                "Group 1": g1,
                "Group 2": g2,
                "Mean Diff (G2 - G1)": round(float(meandiff), 4),
                "p_adj": round(float(p_adj), 4),
                "95% CI Lower": round(float(lower), 4),
                "95% CI Upper": round(float(upper), 4),
                "Significant (p < 0.05)": bool(reject),
            })
            if not reject:
                non_sig_pairs.add(frozenset({g1, g2}))

        means_dict = {m: float(np.mean(spec_df.loc[spec_df["Material"] == m, prop])) for m in materials_order}
        sorted_mats = sorted(materials_order, key=lambda m: means_dict[m], reverse=True)
        cld = compact_letter_display(sorted_mats, non_sig_pairs)
        cld_map[prop] = cld

        infer_rows.append({
            "Property": prop,
            "df_between": df_between,
            "df_within": df_within,
            "ANOVA F": round(float(f_stat), 4),
            "ANOVA p-value": float(f"{p_anova:.6g}"),
            "ANOVA Sig (p < 0.05)": bool(p_anova < 0.05),
            "Effect Size eta^2": round(float(eta_sq), 4),
            "Effect Size omega^2": round(float(omega_sq), 4),
            "Kruskal-Wallis H": round(float(h_stat), 4),
            "Kruskal-Wallis p-value": float(f"{p_kw:.6g}"),
            "KW Sig (p < 0.05)": bool(p_kw < 0.05),
            "KW epsilon^2": round(float(eps_sq), 4),
            "Tukey Grouping (ABS / PETG / PLA / rPET-1 / rPET-2)": " / ".join(f"{m}:{cld[m]}" for m in materials_order),
        })

    infer_df = pd.DataFrame(infer_rows)
    tukey_df = pd.DataFrame(tukey_rows)
    assump_df = pd.DataFrame(assump_rows)

    # 4. Save multi-sheet Excel workbook
    xlsx_out = os.path.join(OUT_DIR, "Statistical_Analysis_Results.xlsx")
    with pd.ExcelWriter(xlsx_out, engine="openpyxl") as writer:
        spec_df.to_excel(writer, sheet_name="Individual_Specimens", index=False)
        desc_df.to_excel(writer, sheet_name="Descriptive_Stats", index=False)
        infer_df.to_excel(writer, sheet_name="ANOVA_and_Kruskal_Wallis", index=False)
        tukey_df.to_excel(writer, sheet_name="Tukey_HSD_PostHoc", index=False)
        assump_df.to_excel(writer, sheet_name="Assumption_Checks", index=False)

    # 5. Generate Markdown summary report
    md_out = os.path.join(OUT_DIR, "Statistical_Analysis_Report.md")
    with open(md_out, "w", encoding="utf-8") as f:
        f.write("# Statistical Analysis Report (n = 3 Specimens per Material)\n\n")
        f.write("Dataset source: `Tensile_Test_Full_Data_ALL_SPECIMENS.xlsx` (15 specimens across 5 material groups: ABS, PETG, PLA, rPET-1, rPET-2).\n\n")
        f.write("## 1. One-Way ANOVA, Effect Size (eta^2, omega^2), and Kruskal-Wallis Summary\n\n")
        f.write(infer_df.to_markdown(index=False))
        f.write("\n\n## 2. Assumption Checks (Shapiro-Wilk Residual Normality & Levene Homogeneity of Variance)\n\n")
        f.write(assump_df.to_markdown(index=False))
        f.write("\n\n## 3. Descriptive Statistics (Mean, SD, CV%, 95% CI, Median, IQR)\n\n")
        f.write(desc_df.to_markdown(index=False))
        f.write("\n\n## 4. Tukey HSD Pairwise Post-Hoc Comparisons\n\n")
        f.write(tukey_df.to_markdown(index=False))
        f.write("\n")

    # 6. Publication-ready figure (2x2 for key properties: UTS, Modulus, Elongation, Toughness)
    plot_props = [
        ("UTS (MPa)", "Ultimate Tensile Strength (MPa)"),
        ("Modulus (GPa)", "Young's Modulus (GPa)"),
        ("Elongation (%)", "Elongation at Break (%)"),
        ("Toughness (MJ/m^3)", "Toughness (MJ/m³)"),
    ]
    colors = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3"]
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), dpi=300)
    axes = axes.ravel()

    for ax, (prop, ylabel) in zip(axes, plot_props):
        means = [spec_df.loc[spec_df["Material"] == m, prop].mean() for m in materials_order]
        sds = [spec_df.loc[spec_df["Material"] == m, prop].std(ddof=1) for m in materials_order]
        x = np.arange(len(materials_order))

        bars = ax.bar(x, means, yerr=sds, capsize=5, color=colors, alpha=0.82, edgecolor="black", linewidth=0.8, zorder=2)

        # Overlay individual specimen points (n=3)
        for xi, m in enumerate(materials_order):
            pts = spec_df.loc[spec_df["Material"] == m, prop].to_numpy()
            jitter = np.linspace(-0.12, 0.12, len(pts))
            ax.scatter(np.full_like(pts, xi) + jitter, pts, color="black", s=22, zorder=3, alpha=0.85)

        # Tukey HSD letters above error bars
        y_max = max(m + s for m, s in zip(means, sds))
        y_pts_max = spec_df[prop].max()
        top_ref = max(y_max, y_pts_max)
        for xi, m in enumerate(materials_order):
            letter = cld_map[prop][m]
            pt_top = max(means[xi] + sds[xi], spec_df.loc[spec_df["Material"] == m, prop].max())
            ax.text(xi, pt_top + 0.04 * top_ref, letter, ha="center", va="bottom", fontsize=10, fontweight="bold")

        row_inf = infer_df.loc[infer_df["Property"] == prop].iloc[0]
        p_a = row_inf["ANOVA p-value"]
        eta = row_inf["Effect Size eta^2"]
        p_kw = row_inf["Kruskal-Wallis p-value"]
        p_a_str = "< 0.001" if p_a < 0.001 else f"= {p_a:.3f}"
        p_kw_str = "< 0.001" if p_kw < 0.001 else f"= {p_kw:.3f}"
        ax.set_title(f"{ylabel}\nANOVA p {p_a_str}, $\\eta^2$ = {eta:.3f} | Kruskal–Wallis p {p_kw_str}", fontsize=10, pad=8)
        ax.set_xticks(x)
        ax.set_xticklabels(materials_order, fontsize=9.5)
        ax.set_ylabel(ylabel, fontsize=9.5)
        ax.set_ylim(0, top_ref * 1.22)
        ax.grid(axis="y", linestyle="--", alpha=0.35, zorder=1)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle("Exploratory Statistical Comparison Across Printed Thermoplastics (n = 3 per group)\nBars: Mean ± SD; Dots: Individual Specimens; Letters: Tukey HSD (p < 0.05)", fontsize=11.5, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(OUT_DIR, "Statistical_Comparison_ANOVA_Tukey.png"), dpi=300)
    fig.savefig(os.path.join(OUT_DIR, "Statistical_Comparison_ANOVA_Tukey.pdf"))
    plt.close(fig)

    print("=== VERIFICATION: ANOVA & KRUSKAL-WALLIS SUMMARY ===")
    print(infer_df[["Property", "ANOVA F", "ANOVA p-value", "Effect Size eta^2", "Kruskal-Wallis H", "Kruskal-Wallis p-value", "Tukey Grouping (ABS / PETG / PLA / rPET-1 / rPET-2)"]].to_string(index=False))
    print("\nSaved files in:", OUT_DIR)


if __name__ == "__main__":
    main()
