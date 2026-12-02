"""Stage 4: burial-energy relationships and cis/trans decomposition on the modern
PDB-SKEMPI 2.0 dataset, compared with the B&T validation set."""

import numpy as np
import pandas as pd

import bt_analysis
import cistrans_analysis as ca
import modern_dataset
import plot_style as ps
import skempi
from benchmarks import BT_EXPOSED_CUTOFF, BT_PEARSON_R
from paths import FIGURES, OUT_CT, OUT_MODERN

plt = ps.plt


def residue_table(complexes, mutations):
    """Mapped residues (side chain >= 10 A^2) of included complexes, in entry order."""
    order = {e: i for i, e in enumerate(complexes.entry)}
    d = mutations[mutations.included & mutations.status.isin(["scored", "not_interface"])].copy()
    d["system"] = d.entry
    d["hot"] = d.ddg >= skempi.HOT_SPOT
    d["inconsistent"] = d.inconsistent.astype(bool)
    d["o_trans"] = d.d_side
    d["order"] = d.entry.map(order)
    return d.sort_values(["order", "partner"], kind="mergesort").drop(columns="order").reset_index(drop=True)


def one_entry_per_pair(df):
    """Keep, for each protein pair, the entry with most scored residues (ties: first entry id)."""
    size = (
        df.groupby("system")
        .size()
        .rename("n")
        .reset_index()
        .merge(df[["system", "pair"]].drop_duplicates(), on="system")
    )
    keep = (
        size.sort_values(["pair", "n", "system"], ascending=[True, False, True])
        .drop_duplicates("pair")
        .system
    )
    return df[df.system.isin(keep)]


def run():
    OUT_MODERN.mkdir(parents=True, exist_ok=True)
    complexes, mutations, counts = modern_dataset.run()
    mapped = residue_table(complexes, mutations)
    scored = mapped[mapped.status == "scored"].reset_index(drop=True)

    correlations = pd.DataFrame(
        [
            bt_analysis.correlation_row(mapped, "modern: all mapped residues (B&T Figure 1 definition)"),
            bt_analysis.correlation_row(scored, "modern: scored interface residues"),
            bt_analysis.correlation_row(one_entry_per_pair(mapped), "modern: one entry per protein pair"),
        ]
    )
    correlations.to_csv(OUT_MODERN / "modern_burial_correlations.csv", index=False)
    hot = mapped[mapped.hot]
    exposure = {
        "n": len(mapped),
        "n_hot": len(hot),
        "hot_above_80": int((hot.side_cx > BT_EXPOSED_CUTOFF).sum()),
        "hot_max_side_cx": hot.side_cx.max(),
        "hot_median_side_cx": hot.side_cx.median(),
        "n_above_80": int((mapped.side_cx > BT_EXPOSED_CUTOFF).sum()),
        "max_ddg_above_80": mapped.loc[mapped.side_cx > BT_EXPOSED_CUTOFF, "ddg"].max(),
        "hot_mean_burial": (1 - hot.side_cx / hot.side_sep).mean(),
    }
    all_mapped = mutations[
        mutations.included & mutations.status.isin(["scored", "not_interface", "buried_lt10"])
    ].copy()
    all_mapped["hot"] = all_mapped.ddg >= skempi.HOT_SPOT
    enrichment, _ = bt_analysis._enrichment(all_mapped, all_mapped)
    enrichment = enrichment[["n", "n_hot", "pct_hot", "enrichment", "bt_recomputed"]]
    enrichment.round(3).to_csv(OUT_MODERN / "modern_hotspot_enrichment.csv")

    jobs = {}
    for entry, g in scored.groupby("system", sort=False):
        code, P, Q = modern_dataset.split_entry(entry)
        jobs[entry] = (code, {"P": P, "Q": Q}, list(zip(g.partner, g.chain, g.resnum)))
    result = ca.run_decomposition(scored, jobs)
    keep = [
        "system",
        "pdb",
        "pair",
        "bt_overlap",
        "resolution",
        "chain",
        "resnum",
        "resname",
        "partner",
        "ddg",
        "hot",
        "inconsistent",
        "side_sep",
        "side_cx",
        "o_trans",
    ] + [c for c in result.columns if c.startswith(("n_nb_", "atoms_removed_", "side_trunc_", "o_cis_"))]
    result = result[keep]
    result.to_csv(OUT_MODERN / "modern_cistrans_residues.csv", index=False)

    tables = [
        ca.hot_vs_nonhot(result, "primary: modern scored interface residues"),
        ca.hot_vs_nonhot(
            result[~result.bt_overlap], "sensitivity: excluding entries shared with the B&T validation set"
        ),
        ca.hot_vs_nonhot(one_entry_per_pair(result), "sensitivity: one entry per protein pair"),
        ca.hot_vs_nonhot(
            result[~result.inconsistent], "sensitivity: drop inconsistent duplicate measurements"
        ),
    ]
    stats_table = pd.concat(tables, ignore_index=True)
    stats_table.to_csv(OUT_MODERN / "modern_cistrans_stats.csv", index=False)
    primary = tables[0]
    validation = pd.read_csv(OUT_CT / "cistrans_validation_stats.csv", dtype={"cutoff_A": str})
    validation = validation[validation.set.str.startswith("primary")].reset_index(drop=True)
    comparison = _comparison_table(validation, primary)
    comparison.to_csv(OUT_MODERN / "validation_vs_modern_comparison.csv", index=False)

    o_cis = result[[f"o_cis_{c}" for c in ca.CUTOFF_LABELS]]
    invariants = {
        "negative_o_cis": int((o_cis < -0.01).sum().sum()),
        "o_cis_decreasing_with_cutoff": int((o_cis.diff(axis=1).iloc[:, 1:] < -0.01).sum().sum()),
    }
    included = complexes[complexes.included]
    lines = (
        [
            "Modern PDB-SKEMPI 2.0 extension",
            "Selection (complexes / exact-ddG mutations / scored interface residues):",
            counts.to_string(index=False),
            "",
            "Exclusion reasons:",
            complexes.loc[~complexes.included, "exclusion_reason"]
            .str.replace(r"\d+(\.\d+)?", "#", regex=True)
            .value_counts()
            .to_string(),
            "",
            f"included complexes {len(included)}; distinct protein pairs {included.pair.nunique()}; "
            f"shared with B&T validation set {int(included.bt_overlap.sum())} "
            f"({', '.join(included.loc[included.bt_overlap, 'entry'])}); resolution median {included.resolution.median():.2f} A",
            f"scored interface residues {len(result)}; hot spots {int(result.hot.sum())} in {result[result.hot].system.nunique()} complexes",
            f"complexes with any mutation-mapping failure: {int((included.n_mapping_failures > 0).sum())}",
            "",
            "Burial vs ddG (B&T Figure 1 analysis on the modern set):",
            correlations.round(3).to_string(index=False),
            "",
            "Exposure in complex (B&T Figure 3 analysis):",
        ]
        + [f"  {k}: {v}" for k, v in exposure.items()]
        + ["", "Hot-spot enrichment:", enrichment.round(2).to_string(), "", f"invariants: {invariants}", ""]
        + ca.format_stats(stats_table)
        + ["", "Validation vs modern (primary sets):", comparison.round(3).to_string(index=False)]
    )
    (OUT_MODERN / "modern_report.txt").write_text("\n".join(lines) + "\n")

    _figure_selection(counts)
    _figure_burial(mapped, correlations.iloc[0])
    ca.figure_distributions(
        result,
        primary,
        FIGURES / "fig11_modern_cistrans_distributions.png",
        f"Cis/trans decomposition — modern PDB–SKEMPI set: {len(result)} interface residues, "
        f"{result.system.nunique()} complexes",
    )
    ca.figure_cutoff_sensitivity(
        primary,
        FIGURES / "fig12_modern_cutoff_sensitivity.png",
        "Modern set: cutoff sensitivity (error bars / band: 95% CI, bootstrap over complexes)",
    )
    _figure_comparison(comparison, validation, primary)
    return {
        "n_complexes": len(included),
        "n_residues": len(result),
        "n_hot": int(result.hot.sum()),
        "invariants": invariants,
        "correlations": correlations,
        "primary": primary,
    }


def _comparison_table(validation, modern):
    rows = []
    for (_, v), (_, m) in zip(validation.iterrows(), modern.iterrows()):
        rows.append(
            {
                "quantity": v.quantity,
                "cutoff_A": v.cutoff_A,
                **{
                    f"validation_{k}": v[k]
                    for k in [
                        "cliffs_delta",
                        "cliffs_delta_lo",
                        "cliffs_delta_hi",
                        "spearman_ddg",
                        "spearman_ddg_lo",
                        "spearman_ddg_hi",
                    ]
                },
                **{
                    f"modern_{k}": m[k]
                    for k in [
                        "cliffs_delta",
                        "cliffs_delta_lo",
                        "cliffs_delta_hi",
                        "spearman_ddg",
                        "spearman_ddg_lo",
                        "spearman_ddg_hi",
                    ]
                },
            }
        )
    return pd.DataFrame(rows)


def _figure_selection(counts):
    fig, ax = plt.subplots(figsize=(10, 3.8), constrained_layout=True)
    y = np.arange(len(counts))[::-1]
    ax.barh(y, counts.complexes, color=ps.BLUE, height=0.6)
    for yi, r in zip(y, counts.itertuples()):
        residues = (
            ""
            if np.isnan(r.scored_interface_residues)
            else f" · {int(r.scored_interface_residues)} scored residues"
        )
        ax.text(
            r.complexes + 3,
            yi,
            f"{r.complexes} complexes · {r.exact_ddg_mutations} mutations{residues}",
            va="center",
            fontsize=8.5,
            color=ps.INK,
        )
    ax.set_yticks(y)
    ax.set_yticklabels(counts.step)
    ax.set_xlim(0, counts.complexes.max() * 2.4)
    ax.text(
        1.0,
        -0.22,
        "mutations = single-Ala substitutions with an exact ΔΔG; scored residues = mapped interface "
        "residues with side chain ≥ 10 Å² exposed",
        transform=ax.transAxes,
        ha="right",
        fontsize=8,
        color=ps.MUTED,
    )
    ax.set_xlabel("SKEMPI 2.0 complexes remaining")
    ax.set_title(
        "Modern dataset: complexes remaining after each selection criterion (applied in order)",
        loc="left",
        fontsize=10.5,
        color=ps.INK,
    )
    ps.save(fig, FIGURES / "fig09_modern_dataset_selection.png", tight=True)


def _figure_burial(mapped, primary):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    for ax, column, xlabel, title in [
        (axes[0], "d_side", "Side-chain ΔSASA on binding (Å²)", "a  Burial vs energy (B&T Fig. 1 analysis)"),
        (
            axes[1],
            "side_cx",
            "Side-chain SASA in the complex (Å²)",
            "b  Exposure in complex vs energy (B&T Fig. 3 analysis)",
        ),
    ]:
        for flag, colour, label in [(False, ps.BLUE, "ΔΔG < 2"), (True, ps.ORANGE, "hot spot, ΔΔG ≥ 2")]:
            g = mapped[mapped.hot == flag]
            ax.scatter(
                g[column],
                g.ddg,
                s=12,
                color=colour,
                alpha=0.55,
                edgecolor="white",
                linewidth=0.3,
                label=label,
                zorder=3,
            )
        ax.axhline(skempi.HOT_SPOT, color=ps.MUTED, lw=0.8, ls="--")
        ax.axhline(0, color=ps.MUTED, lw=0.6)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("ΔΔG on mutation to Ala (kcal/mol)")
        ax.set_title(title, loc="left", fontsize=10.5, color=ps.INK)
        ps.grid(ax)
    axes[0].text(
        0.02,
        0.97,
        f"Pearson r = {primary.pearson_r:.2f} (95% CI {primary.pearson_lo:.2f}–{primary.pearson_hi:.2f}, by complex)\n"
        f"Spearman ρ = {primary.spearman_rho:.2f}\nB&T 1998: r = {BT_PEARSON_R}",
        transform=axes[0].transAxes,
        va="top",
        fontsize=8.5,
        color=ps.INK,
        zorder=5,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2),
    )
    axes[1].axvline(BT_EXPOSED_CUTOFF, color=ps.MUTED, lw=0.8, ls=":")
    axes[1].legend(loc="upper right", frameon=False, fontsize=9)
    fig.suptitle(
        f"Modern PDB–SKEMPI set: {len(mapped)} Ala mutations in {mapped.system.nunique()} complexes "
        "(side chains ≥10 Å² exposed in the separated monomer)",
        fontsize=10.5,
        color=ps.INK,
    )
    ps.save(fig, FIGURES / "fig10_modern_burial_vs_ddg.png")


def _figure_comparison(comparison, validation, modern):
    labels = (
        ["O_trans"]
        + [f"O_cis {c} Å" for c in ca.CUTOFF_LABELS]
        + [f"O_cis_norm {c} Å" for c in ca.CUTOFF_LABELS]
    )
    y = np.arange(len(labels))[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True, sharey=True)
    for ax, key, title in [
        (axes[0], "cliffs_delta", "a  Hot vs non-hot: Cliff's δ"),
        (axes[1], "spearman_ddg", "b  Spearman ρ with ΔΔG"),
    ]:
        for prefix, colour, shift, name in [
            ("validation", ps.BLUE, 0.15, f"B&T validation set (n={int(validation.n_residues.iloc[0])})"),
            ("modern", ps.ORANGE, -0.15, f"Modern set (n={int(modern.n_residues.iloc[0])})"),
        ]:
            v = comparison[f"{prefix}_{key}"]
            ax.errorbar(
                v,
                y + shift,
                xerr=[v - comparison[f"{prefix}_{key}_lo"], comparison[f"{prefix}_{key}_hi"] - v],
                fmt="o",
                color=colour,
                ms=6,
                capsize=3,
                lw=1.3,
                label=name,
            )
        ax.axvline(0, color=ps.MUTED, lw=0.8)
        ax.set_title(title, loc="left", fontsize=10.5, color=ps.INK)
        ax.xaxis.grid(True, color=ps.GRID, lw=0.8)
        ax.set_axisbelow(True)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels)
    axes[1].legend(loc="lower right", frameon=False, fontsize=9)
    fig.suptitle(
        "Historical validation set vs modern set (95% CI, bootstrap over complexes)",
        fontsize=10.5,
        color=ps.INK,
    )
    ps.save(fig, FIGURES / "fig13_validation_vs_modern.png")
