"""Cis/trans statistics and figures; stage 3 runs them on the B&T validation set.

Hot spots (ddG >= 2) versus non-hot residues: medians, Cliff's delta, difference in
medians and Spearman rho with ddG, each with a 95 % CI from 5000 bootstrap resamples
of complexes. Mann-Whitney p-values treat residues as independent and are reported
for reference only.
"""

import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats

import cistrans
import plot_style as ps
import skempi
import stats_utils as su
from paths import FIGURES, MANIFESTS, OUT_BT, OUT_CT

plt = ps.plt
BOOTSTRAP_SEED = 7
CUTOFF_LABELS = [f"{c:g}" for c in cistrans.CUTOFFS]


def run_decomposition(residues, jobs, workers=None):
    """Run decompose_complex over jobs in parallel and join O_cis columns onto `residues`.

    residues needs columns: system, chain, resnum; jobs: {system: job tuple}.
    """
    workers = workers or min(len(jobs), os.cpu_count() or 1)
    systems = list(jobs)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(cistrans.decompose_complex, [jobs[s] for s in systems]))
    parts = []
    for system, (_, rows) in zip(systems, results):
        part = pd.DataFrame(rows)
        part.insert(0, "system", system)
        parts.append(part)
    decomposed = pd.concat(parts, ignore_index=True)
    merged = residues.merge(decomposed, on=["system", "chain", "resnum"], how="left", validate="1:1")
    if merged["o_cis_5"].isna().any():
        raise RuntimeError("decomposition missing for some residues")
    if (merged.side_sep_check - merged.side_sep).abs().max() > 1e-6:
        raise RuntimeError("separated side-chain SASA differs between modules")
    return merged.drop(columns="side_sep_check")


def hot_vs_nonhot(df, label, seed=BOOTSTRAP_SEED):
    """Statistics table for O_trans and O_cis / O_cis_norm at every cutoff."""
    quantities = [("o_trans", "O_trans", None)]
    quantities += [(f"o_cis_{c}", "O_cis", c) for c in CUTOFF_LABELS]
    quantities += [(f"o_cis_norm_{c}", "O_cis_norm", c) for c in CUTOFF_LABELS]
    is_hot = df.hot.to_numpy(bool)
    ddg = df.ddg.to_numpy(float)
    everything = np.arange(len(df))

    def both_classes(i):
        return is_hot[i].any() and (~is_hot[i]).any()

    rows = []
    for column, name, cutoff in quantities:
        v = df[column].to_numpy(float)
        if np.isnan(v).any():
            raise ValueError(f"missing values in {column}")
        hot, cold = v[is_hot], v[~is_hot]
        statistics = {
            "cliffs_delta": lambda i, v=v: su.cliffs_delta(v[i][is_hot[i]], v[i][~is_hot[i]]),
            "median_diff": lambda i, v=v: np.median(v[i][is_hot[i]]) - np.median(v[i][~is_hot[i]]),
            "spearman_ddg": lambda i, v=v: stats.spearmanr(v[i], ddg[i])[0],
        }
        row = {
            "set": label,
            "quantity": name,
            "cutoff_A": cutoff,
            "n_residues": len(df),
            "n_complexes": df.system.nunique(),
            "n_hot": int(is_hot.sum()),
            "median_hot": np.median(hot),
            "median_nonhot": np.median(cold),
            "mannwhitney_p_residue_level": stats.mannwhitneyu(hot, cold).pvalue,
        }
        for key, fn in statistics.items():
            row[key] = fn(everything)
            row[f"{key}_lo"], row[f"{key}_hi"] = su.bootstrap_by_group(
                df.system, fn, seed=seed, require=both_classes
            )
        if name == "O_cis":
            row["spearman_vs_otrans"] = stats.spearmanr(df[column], df.o_trans)[0]
            row["spearman_vs_side_sep"] = stats.spearmanr(df[column], df.side_sep)[0]
            row["median_n_neighbours"] = df[f"n_nb_{cutoff}"].median()
        rows.append(row)
    return pd.DataFrame(rows)


def format_stats(table):
    lines = []
    for label, g in table.groupby("set", sort=False):
        first = g.iloc[0]
        lines.append(
            f"=== {label}: {first.n_residues} residues, {first.n_complexes} complexes, {first.n_hot} hot spots ==="
        )
        for r in g.itertuples():
            text = (
                f"{r.quantity:10s} {r.cutoff_A or '-':>3s} | median hot {r.median_hot:6.1f} vs non-hot {r.median_nonhot:6.1f} | "
                f"Cliff d {r.cliffs_delta:+.2f} [{r.cliffs_delta_lo:+.2f},{r.cliffs_delta_hi:+.2f}] | "
                f"rho(ddG) {r.spearman_ddg:+.2f} [{r.spearman_ddg_lo:+.2f},{r.spearman_ddg_hi:+.2f}]"
            )
            if r.quantity == "O_cis":
                text += f" | rho(O_cis,O_trans) {r.spearman_vs_otrans:+.2f}, rho(O_cis,SASA_sep) {r.spearman_vs_side_sep:+.2f}"
            lines.append(text)
    return lines


def figure_distributions(df, stats_table, path, title):
    rng = np.random.default_rng(3)
    fig, axes = plt.subplots(
        1, 2, figsize=(12, 4.8), constrained_layout=True, gridspec_kw={"width_ratios": [1, 3]}
    )

    def strip(ax, x0, values, colour):
        ax.scatter(
            x0 + rng.uniform(-0.12, 0.12, len(values)),
            values,
            s=14,
            color=colour,
            alpha=0.7,
            edgecolor="white",
            linewidth=0.4,
            zorder=3,
        )
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.plot([x0 - 0.17, x0 + 0.17], [median, median], color=ps.INK, lw=2, zorder=4)
        ax.plot([x0, x0], [q1, q3], color=ps.INK, lw=1, zorder=4)

    for k, (flag, colour) in enumerate([(False, ps.BLUE), (True, ps.ORANGE)]):
        strip(axes[0], k * 0.45, df.loc[df.hot == flag, "o_trans"], colour)
    axes[0].set_xticks([0, 0.45])
    axes[0].set_xticklabels(["non-hot", "hot"])
    axes[0].set_xlim(-0.35, 0.8)
    axes[0].set_ylabel("Occlusion (Å² of side-chain SASA)")
    t = stats_table[stats_table.quantity == "O_trans"].iloc[0]
    axes[0].set_title(
        f"a  O_trans (partner)\nCliff's δ {t.cliffs_delta:+.2f} [{t.cliffs_delta_lo:+.2f}, {t.cliffs_delta_hi:+.2f}]",
        loc="left",
        fontsize=10,
        color=ps.INK,
    )
    ax = axes[1]
    for i, c in enumerate(CUTOFF_LABELS):
        for k, (flag, colour) in enumerate([(False, ps.BLUE), (True, ps.ORANGE)]):
            strip(ax, i + (k - 0.5) * 0.45, df.loc[df.hot == flag, f"o_cis_{c}"], colour)
        r = stats_table[(stats_table.quantity == "O_cis") & (stats_table.cutoff_A == c)].iloc[0]
        ax.text(
            i,
            -12,
            f"δ {r.cliffs_delta:+.2f}\n[{r.cliffs_delta_lo:+.2f}, {r.cliffs_delta_hi:+.2f}]",
            ha="center",
            va="top",
            fontsize=8,
            color=ps.INK,
        )
    ax.set_xticks(range(len(CUTOFF_LABELS)))
    ax.set_xticklabels([f"{c} Å" for c in CUTOFF_LABELS])
    ax.set_xlabel("Same-chain neighbour cutoff (min heavy-atom distance to target side chain)")
    ax.set_ylim(-38, None)
    ax.spines["bottom"].set_position(("data", 0))
    ax.tick_params(axis="x", pad=40, length=0)
    ax.set_title(
        "b  O_cis (own chain, neighbours truncated at Cβ); δ = Cliff's delta hot vs non-hot [95% CI, by complex]",
        loc="left",
        fontsize=10,
        color=ps.INK,
    )
    for a in axes:
        ps.grid(a)
    ax.legend(
        handles=[
            Line2D(
                [], [], marker="o", ls="", color=ps.BLUE, label=f"non-hot (ΔΔG < 2), n={int((~df.hot).sum())}"
            ),
            Line2D(
                [], [], marker="o", ls="", color=ps.ORANGE, label=f"hot spot (ΔΔG ≥ 2), n={int(df.hot.sum())}"
            ),
            Line2D([], [], color=ps.INK, lw=2, label="median (bar = IQR)"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.2),
        ncol=3,
        frameon=False,
        fontsize=9,
    )
    fig.suptitle(title, fontsize=10.5, color=ps.INK)
    ps.save(fig, path, tight=True)


def figure_cutoff_sensitivity(stats_table, path, title):
    xs = np.array(cistrans.CUTOFFS)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.3), constrained_layout=True)
    for ax, key, panel in [
        (axes[0], "cliffs_delta", "a  Hot vs non-hot: Cliff's δ"),
        (axes[1], "spearman_ddg", "b  Spearman ρ with ΔΔG"),
    ]:
        for quantity, colour, marker, shift in [
            ("O_cis", ps.BLUE, "o", -0.12),
            ("O_cis_norm", ps.AQUA, "s", 0.12),
        ]:
            sub = stats_table[stats_table.quantity == quantity]
            ax.errorbar(
                xs + shift,
                sub[key],
                yerr=[sub[key] - sub[f"{key}_lo"], sub[f"{key}_hi"] - sub[key]],
                color=colour,
                marker=marker,
                ms=7,
                lw=1.5,
                capsize=3,
                label=quantity,
            )
        t = stats_table[stats_table.quantity == "O_trans"].iloc[0]
        ax.axhspan(t[f"{key}_lo"], t[f"{key}_hi"], color=ps.ORANGE, alpha=0.15, lw=0)
        ax.axhline(t[key], color=ps.ORANGE, lw=1.5, label="O_trans (no cutoff)")
        ax.axhline(0, color=ps.MUTED, lw=0.8)
        ax.set_xticks(xs)
        ax.set_xlabel("Neighbour cutoff (Å)")
        ax.set_title(panel, loc="left", fontsize=10, color=ps.INK)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="lower center", bbox_to_anchor=(0.36, -0.1), ncol=3, frameon=False, fontsize=9
    )
    fig.text(
        0.99,
        -0.08,
        "Flat beyond ~6.6 Å by geometry: an atom can occlude the target only within r_i + r_j + 2×1.4 Å.",
        ha="right",
        fontsize=8.5,
        color=ps.MUTED,
    )
    oc = stats_table[stats_table.quantity == "O_cis"]
    axes[2].plot(xs, oc.spearman_vs_otrans, marker="o", color=ps.BLUE, label="ρ(O_cis, O_trans)")
    axes[2].plot(xs, oc.spearman_vs_side_sep, marker="s", color=ps.AQUA, label="ρ(O_cis, SASA_separated)")
    axes[2].axhline(0, color=ps.MUTED, lw=0.8)
    axes[2].set_xticks(xs)
    axes[2].set_ylim(-1, 1)
    axes[2].set_xlabel("Neighbour cutoff (Å)")
    axes[2].set_title("c  Predicted structural confound", loc="left", fontsize=10, color=ps.INK)
    axes[2].legend(frameon=False, fontsize=8.5, loc="upper right")
    for a in axes:
        ps.grid(a)
    fig.suptitle(title, fontsize=10.5, color=ps.INK)
    ps.save(fig, path, tight=True)


def validation_residues():
    """Part 2 residues (side chain >= 10 A^2) in the row order used by the validated run."""
    d = pd.read_csv(OUT_BT / "bt_dataset.csv", dtype={"resnum": str})
    d = d[d.status == "ok"].copy()
    d["inconsistent"] = d.inconsistent.astype(bool)
    d["hot"] = d.ddg >= skempi.HOT_SPOT
    d = d.sort_values(["system", "partner"], kind="mergesort").reset_index(drop=True)
    columns = [
        "system",
        "chain",
        "resnum",
        "resname",
        "ddg",
        "hot",
        "jt_region",
        "side_sep",
        "side_cx",
        "inconsistent",
        "mapping",
        "partner",
    ]
    out = d[columns].copy()
    out.insert(out.columns.get_loc("side_cx") + 1, "o_trans", d.d_side)
    return out


def run():
    OUT_CT.mkdir(parents=True, exist_ok=True)
    shaves = pd.DataFrame(cistrans.validate_shaves())
    shaves.to_csv(OUT_CT / "truncation_validation_shaves.csv", index=False)
    shave_pass = bool((shaves.computed - shaves.published).abs().max() < 0.5)
    if not shave_pass:
        raise RuntimeError("Cβ-truncation routine fails the B&T alanine-shave validation")

    manifest = pd.read_csv(MANIFESTS / "bt_manifest.csv", dtype=str).set_index("system")
    residues = validation_residues()
    jobs = {}
    for system, g in residues.groupby("system", sort=False):
        m = manifest.loc[system]
        jobs[system] = (
            m.bt_pdb,
            {"P": m.P.split(";"), "Q": m.Q.split(";")},
            list(zip(g.partner, g.chain, g.resnum)),
        )
    result = run_decomposition(residues, jobs)
    result.drop(columns="partner").to_csv(OUT_CT / "cistrans_validation_set.csv", index=False)

    interface = result[result.jt_region == "interface"]
    tables = [
        hot_vs_nonhot(interface, "primary: interface residues"),
        hot_vs_nonhot(result, "sensitivity: all Part 2 residues"),
        hot_vs_nonhot(
            interface[interface.system != "hGH-hGHbp"], "sensitivity: interface, without hGH-hGHbp"
        ),
        hot_vs_nonhot(
            interface[interface.mapping == "same_pdb"], "sensitivity: interface, same-PDB mappings only"
        ),
        hot_vs_nonhot(
            interface[interface.system != "RNase inhibitor-RNase A"],
            "sensitivity: interface, without cross-species system",
        ),
    ]
    stats_table = pd.concat(tables, ignore_index=True)
    stats_table.to_csv(OUT_CT / "cistrans_validation_stats.csv", index=False)
    primary = tables[0]

    o_cis = result[[f"o_cis_{c}" for c in CUTOFF_LABELS]]
    invariants = {
        "negative_o_cis": int((o_cis < -0.01).sum().sum()),
        "o_cis_decreasing_with_cutoff": int((o_cis.diff(axis=1).iloc[:, 1:] < -0.01).sum().sum()),
    }
    lines = [
        "Truncation routine vs B&T alanine shaves (3HHR site 1 receptor hot spot):",
        shaves.round(2).to_string(index=False),
        f"validation {'PASS' if shave_pass else 'FAIL'}",
        "",
        f"invariants: {invariants}",
        "",
    ] + format_stats(stats_table)
    lines.append(
        "hot spots per complex (primary set): "
        + ", ".join(f"{k} {v}" for k, v in interface.groupby("system").hot.sum().astype(int).items())
    )
    (OUT_CT / "cistrans_validation_report.txt").write_text("\n".join(lines) + "\n")

    figure_distributions(
        interface,
        primary,
        FIGURES / "fig07_cistrans_validation_distributions.png",
        f"Cis/trans decomposition — B&T validation set: {len(interface)} interface residues, "
        f"{interface.system.nunique()} complexes",
    )
    figure_cutoff_sensitivity(
        primary,
        FIGURES / "fig08_cistrans_validation_cutoff_sensitivity.png",
        "B&T validation set: cutoff sensitivity (error bars / band: 95% CI, bootstrap over complexes)",
    )
    return {"shaves": shaves, "invariants": invariants, "primary": primary, "n_interface": len(interface)}
