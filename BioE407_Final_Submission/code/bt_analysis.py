"""Bogan & Thorn (1998) Part 2: SKEMPI 2.0-based reanalysis of side-chain burial
versus alanine-scanning ddG on the Table 1A complexes with dimer structures.

This is a reanalysis with substitute energetics (B&T's database is no longer
available), not a reproduction of the original 402-residue dataset.
"""

import numpy as np
import pandas as pd
from scipy import stats

import plot_style as ps
import sasa_interface as si
import skempi
import stats_utils as su
from benchmarks import BT_EXPOSED_CUTOFF, BT_HOT_SPOT_BURIAL, BT_N_DIMER_RESIDUES, BT_PEARSON_R, BT_TABLE2
from paths import FIGURES, MANIFESTS, OUT_BT, SKEMPI_CSV
from structures import load_structure, structure_path

plt = ps.plt
CORRELATION_SEED = 1
MAPPED = ["ok", "buried_lt10"]


def build_dataset():
    """Map every SKEMPI single-Ala mutation of the B&T systems onto the B&T structures."""
    manifest = pd.read_csv(MANIFESTS / "bt_manifest.csv", dtype=str)
    table = skempi.load(SKEMPI_CSV)
    counts = [
        ("SKEMPI 2.0 rows (all)", len(table)),
        ("rows for the 10 B&T systems", int(table["#Pdb"].isin(manifest.skempi_pdb).sum())),
    ]
    rows = skempi.single_alanine_rows(table, list(manifest.skempi_pdb))
    counts += [
        ("single substitutions to Ala (rows)", len(rows)),
        ("rows with censored/no-binding affinity", int(rows.censored.sum())),
    ]
    mutations, duplicates = skempi.reconcile(rows[~rows.censored])
    counts += [
        ("unique mutations with an exact ddG", len(mutations)),
        ("mutations measured more than once", int((mutations.n_rows_raw > 1).sum())),
        ("mutations flagged inconsistent (range > 1 kcal/mol)", int(mutations.inconsistent.sum())),
    ]

    records = [
        {
            "skempi_pdb": c["#Pdb"],
            "mutation": c["Mutation(s)_PDB"],
            "ddg": np.nan,
            "status": "censored_affinity",
            "detail": f"Kd_mut={c['Affinity_mut (M)']}",
        }
        for _, c in skempi.censored_only(rows, mutations).iterrows()
    ]
    alignments = []
    for system in manifest.itertuples():
        st = load_structure(structure_path(system.bt_pdb))
        residues, _ = si.analyse_pair(st, system.P.split(";"), system.Q.split(";"))
        residues = residues.set_index(["chain", "resnum"])
        chain_map = dict(x.split(":") for x in system.skempi_to_bt_chain.split(";"))
        same_entry = system.skempi_pdb[:4].lower() == system.bt_pdb
        numbering = None
        if not same_entry:
            source = load_structure(structure_path(system.skempi_pdb[:4]))
            numbering = {}
            for src, dst in chain_map.items():
                numbering[src], identity = skempi.alignment_map(
                    skempi.chain_sequence(source, src), skempi.chain_sequence(st, dst)
                )
                alignments.append(
                    {
                        "system": system.system,
                        "skempi_chain": f"{system.skempi_pdb[:4]}:{src}",
                        "bt_chain": f"{system.bt_pdb}:{dst}",
                        "identity": identity,
                        "n_aligned": len(numbering[src]),
                    }
                )
        mapped = skempi.map_mutations(
            mutations[mutations.skempi_pdb == system.skempi_pdb], residues, chain_map, numbering
        )
        for r in mapped:
            r.update(
                {
                    "system": system.system,
                    "bt_pdb": system.bt_pdb,
                    "mapping": "same_pdb" if same_entry else f"aligned_from_{system.skempi_pdb[:4]}",
                }
            )
        records += mapped

    table = pd.DataFrame(records)
    ok = table[table.status == "ok"]
    counts += [("mutations entering structure mapping (incl. censored-only)", len(table))]
    counts += [(f"  status {k}", int(v)) for k, v in table.status.value_counts().items()]
    counts += [
        ("Figure 5 set: mapped, side chain >= 10 A^2 in separated monomer", len(ok)),
        ("  hot spots (ddG >= 2)", int((ok.ddg >= skempi.HOT_SPOT).sum())),
        ("  J&T interface residues (residue dASA > 1 A^2)", int((ok.jt_region == "interface").sum())),
        (
            "Figure 6 enrichment set: all mapped mutations (no SASA filter)",
            int(table.status.isin(MAPPED).sum()),
        ),
    ]

    table.to_csv(OUT_BT / "bt_mutations.csv", index=False)
    table[table.status.isin(MAPPED)].to_csv(OUT_BT / "bt_dataset.csv", index=False)
    table[table.status != "ok"].to_csv(OUT_BT / "bt_exclusions.csv", index=False)
    duplicates.to_csv(OUT_BT / "bt_duplicates.csv", index=False)
    pd.DataFrame(alignments).to_csv(OUT_BT / "bt_alignments.csv", index=False)
    pivot = table.pivot_table(
        index="system", columns="status", values="mutation", aggfunc="count", fill_value=0
    )
    lines = [f"{k}: {v}" for k, v in counts] + ["", "per system x status:", pivot.to_string()]
    (OUT_BT / "bt_counts.txt").write_text("\n".join(lines) + "\n")
    return table


def correlation_row(df, label):
    x, y = df.d_side.to_numpy(float), df.ddg.to_numpy(float)
    r, p = stats.pearsonr(x, y)
    rho = stats.spearmanr(x, y)[0]

    def varies(i):
        return len(np.unique(x[i])) > 1 and len(np.unique(y[i])) > 1

    r_ci = su.bootstrap_by_group(
        df.system, lambda i: stats.pearsonr(x[i], y[i])[0], seed=CORRELATION_SEED, require=varies
    )
    rho_ci = su.bootstrap_by_group(
        df.system, lambda i: stats.spearmanr(x[i], y[i])[0], seed=CORRELATION_SEED, require=varies
    )
    return {
        "set": label,
        "n_residues": len(df),
        "n_complexes": df.system.nunique(),
        "n_hot": int((df.ddg >= skempi.HOT_SPOT).sum()),
        "pearson_r": r,
        "pearson_lo": r_ci[0],
        "pearson_hi": r_ci[1],
        "pearson_p": p,
        "spearman_rho": rho,
        "spearman_lo": rho_ci[0],
        "spearman_hi": rho_ci[1],
    }


def alternative_structure_sensitivity():
    """Recompute side-chain dASA on SKEMPI's own PDB entries for the three cross-PDB systems."""
    manifest = pd.read_csv(MANIFESTS / "bt_manifest.csv", dtype=str)
    table = skempi.load(SKEMPI_CSV)
    rows = []
    for system in manifest[manifest.skempi_pdb.str[:4].str.lower() != manifest.bt_pdb].itertuples():
        entry = system.skempi_pdb
        code, p_chains, q_chains = entry.split("_")
        st = load_structure(structure_path(code))
        residues, _ = si.analyse_pair(st, list(p_chains), list(q_chains))
        residues = residues.set_index(["chain", "resnum"])
        raw = skempi.single_alanine_rows(table, [entry])
        mutations, _ = skempi.reconcile(raw[~raw.censored])
        for r in skempi.map_mutations(mutations, residues, {c: c for c in p_chains + q_chains}):
            rows.append({**r, "system": system.system, "structure": code})
    return pd.DataFrame(rows)


def run():
    OUT_BT.mkdir(parents=True, exist_ok=True)
    table = build_dataset()
    mapped = table[table.status.isin(MAPPED)].copy()
    mapped["inconsistent"] = mapped.inconsistent.astype(bool)
    ok = mapped[mapped.status == "ok"].copy()
    ok["hot"] = ok.ddg >= skempi.HOT_SPOT
    mapped["hot"] = mapped.ddg >= skempi.HOT_SPOT

    alt = alternative_structure_sensitivity()
    alt.to_csv(OUT_BT / "bt_alternative_structures.csv", index=False)
    alt_ok = alt[alt.status == "ok"].copy()
    alt_ok["inconsistent"] = alt_ok.inconsistent.astype(bool)
    same = ok[ok.mapping == "same_pdb"]
    swapped = pd.concat([same, alt_ok], ignore_index=True)

    sets = [
        (ok, "primary (B&T structures)"),
        (ok[~ok.inconsistent], "drop inconsistent duplicate measurements"),
        (same, "same-PDB mappings only"),
        (ok[ok.system != "RNase inhibitor-RNase A"], "drop cross-species system (RNase inhibitor)"),
        (swapped, "cross-PDB systems on SKEMPI's own structures"),
        (ok[ok.jt_region == "interface"], "J&T interface residues only"),
    ]
    correlations = pd.DataFrame([correlation_row(df, label) for df, label in sets])
    correlations.to_csv(OUT_BT / "bt_correlations.csv", index=False)
    per_system = pd.DataFrame(
        [
            {
                "system": s,
                "n": len(g),
                "n_hot": int(g.hot.sum()),
                "pearson_r": stats.pearsonr(g.d_side, g.ddg)[0] if len(g) >= 5 else np.nan,
            }
            for s, g in ok.groupby("system")
        ]
    )
    per_system.to_csv(OUT_BT / "bt_per_system.csv", index=False)

    hot = ok[ok.hot]
    exposure = {
        "hot_median_side_cx": hot.side_cx.median(),
        "hot_max_side_cx": hot.side_cx.max(),
        "hot_above_80": int((hot.side_cx > BT_EXPOSED_CUTOFF).sum()),
        "n_above_80": int((ok.side_cx > BT_EXPOSED_CUTOFF).sum()),
        "max_ddg_above_80": ok.loc[ok.side_cx > BT_EXPOSED_CUTOFF, "ddg"].max(),
        "n_side_cx_le_20": int((ok.side_cx <= 20).sum()),
        "hot_side_cx_le_20": int(ok[ok.side_cx <= 20].hot.sum()),
        "hot_mean_burial": (1 - hot.side_cx / hot.side_sep).mean(),
    }
    enrichment, recomputed = _enrichment(mapped, ok)
    enrichment.round(3).to_csv(OUT_BT / "bt_enrichment.csv")
    _figure_burial(ok, correlations.iloc[0])
    _figure_enrichment(enrichment, len(mapped), mapped.system.nunique())

    lines = (
        [
            "SKEMPI 2.0-based REANALYSIS of Bogan & Thorn (1998); not their original 402-residue dataset.",
            f"Figure 5 set: {len(ok)} residues in {ok.system.nunique()} complexes, {int(ok.hot.sum())} hot spots",
            "",
            "Side-chain dASA vs ddG (B&T Figure 1: r = 0.44); 95% CI by complex bootstrap:",
            correlations.round(3).to_string(index=False),
            "",
            "Per complex:",
            per_system.round(2).to_string(index=False),
            "",
            "Complexed side-chain SASA (B&T Figure 3):",
        ]
        + [f"  {k}: {v:.3f}" if isinstance(v, float) else f"  {k}: {v}" for k, v in exposure.items()]
        + [
            f"  B&T: no hot spot above {BT_EXPOSED_CUTOFF:.0f} A^2; hot spots >{BT_HOT_SPOT_BURIAL:.0%} buried on average",
            "",
            f"Hot-spot enrichment ({len(mapped)} mapped mutations):",
            enrichment.round(2).to_string(),
            "",
            "B&T Table 2 arithmetic check (printed enrichment vs recomputed from printed counts):",
        ]
        + recomputed
    )
    (OUT_BT / "bt_report.txt").write_text("\n".join(lines) + "\n")
    return {
        "n_fig5": len(ok),
        "n_hot": int(ok.hot.sum()),
        "n_mapped": len(mapped),
        "pearson_r": correlations.pearson_r.iloc[0],
        "correlations": correlations,
        "exposure": exposure,
    }


def _enrichment(mapped, ok):
    n_bt = sum(v[0] for v in BT_TABLE2.values())
    hot_bt = sum(v[1] for v in BT_TABLE2.values())
    notes = [f"  B&T totals {n_bt} mutations, {hot_bt} hot ({hot_bt / n_bt:.2%})"]
    for k, (n, h, printed) in BT_TABLE2.items():
        value = (h / n) / (hot_bt / n_bt)
        if abs(value - printed) > 0.03:
            notes.append(f"  {k}: printed {printed:.2f}, recomputed {value:.2f}")

    def by_type(df):
        rate = df.hot.mean()
        g = df.groupby("resname").agg(n=("hot", "size"), n_hot=("hot", "sum"))
        g["pct_hot"] = 100 * g.n_hot / g.n
        g["enrichment"] = (g.n_hot / g.n) / rate
        return g

    table = by_type(mapped).join(by_type(ok), rsuffix="_sasa_filtered")
    table["bt_printed"] = [BT_TABLE2.get(k, (np.nan,) * 3)[2] for k in table.index]
    table["bt_recomputed"] = [
        (BT_TABLE2[k][1] / BT_TABLE2[k][0]) / (hot_bt / n_bt) if k in BT_TABLE2 else np.nan
        for k in table.index
    ]
    return table.sort_values("enrichment", ascending=False), notes


def _figure_burial(ok, primary):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    panels = [
        (axes[0], "d_side", "Side-chain ΔSASA on binding (Å²)", "a  Burial vs energy (cf. B&T Fig. 1)"),
        (
            axes[1],
            "side_cx",
            "Side-chain SASA in the complex (Å²)",
            "b  Solvent exposure in complex vs energy (cf. B&T Fig. 3)",
        ),
    ]
    for ax, column, xlabel, title in panels:
        for flag, colour, label in [(False, ps.BLUE, "ΔΔG < 2"), (True, ps.ORANGE, "hot spot, ΔΔG ≥ 2")]:
            g = ok[ok.hot == flag]
            ax.scatter(
                g[column],
                g.ddg,
                s=22,
                color=colour,
                alpha=0.75,
                edgecolor="white",
                linewidth=0.5,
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
        f"Spearman ρ = {primary.spearman_rho:.2f}\nB&T 1998: r = {BT_PEARSON_R} ({BT_N_DIMER_RESIDUES} residues)",
        transform=axes[0].transAxes,
        va="top",
        fontsize=8.5,
        color=ps.INK,
        zorder=5,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2),
    )
    axes[1].axvline(BT_EXPOSED_CUTOFF, color=ps.MUTED, lw=0.8, ls=":")
    axes[1].text(
        BT_EXPOSED_CUTOFF + 2, axes[1].get_ylim()[1] * 0.95, "80 Å²", fontsize=8, color=ps.MUTED, va="top"
    )
    axes[1].legend(loc="upper right", frameon=False, fontsize=9)
    fig.suptitle(
        f"SKEMPI 2.0 reanalysis on B&T dimer structures: {len(ok)} Ala mutations, {ok.system.nunique()} complexes "
        "(side chains ≥10 Å² exposed in the separated monomer)",
        fontsize=10.5,
        color=ps.INK,
    )
    ps.save(fig, FIGURES / "fig05_bt_burial_vs_ddg.png")


def _figure_enrichment(table, n_mapped, n_complexes):
    n_bt = sum(v[0] for v in BT_TABLE2.values())
    fig, ax = plt.subplots(figsize=(11, 4.8), constrained_layout=True)
    x = np.arange(len(table))
    ax.bar(
        x - 0.2,
        table.enrichment,
        width=0.38,
        color=ps.BLUE,
        label=f"SKEMPI reanalysis ({n_mapped} mutations, {n_complexes} complexes)",
    )
    ax.bar(
        x + 0.2,
        table.bt_recomputed,
        width=0.38,
        color=ps.ORANGE,
        label=f"B&T 1998 Table 2 (all {n_bt} mutations; recomputed from printed counts)",
    )
    for xi, (n, h) in enumerate(zip(table.n, table.n_hot)):
        ax.text(
            xi - 0.2,
            -0.32,
            f"{int(h)}/{int(n)}",
            ha="center",
            fontsize=7,
            color=ps.MUTED,
            rotation=90,
            va="top",
        )
    ax.axhline(1, color=ps.MUTED, lw=0.8, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels([k.title() for k in table.index])
    ax.set_ylabel("Hot-spot enrichment\n(fraction hot in type / overall)")
    ax.set_ylim(-1.15, max(table.enrichment.max(), table.bt_recomputed.max()) * 1.12)
    ax.spines["bottom"].set_position(("data", 0))
    ax.set_yticks(np.arange(0, int(ax.get_ylim()[1]) + 1))
    ax.spines["left"].set_bounds(0, ax.get_ylim()[1])
    ax.tick_params(axis="x", length=0, pad=48)
    ps.grid(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    ax.set_title(
        "Hot-spot (ΔΔG ≥ 2 kcal/mol) enrichment by residue type; numbers = hot/total in this reanalysis",
        loc="left",
        fontsize=10.5,
        color=ps.INK,
    )
    ps.save(fig, FIGURES / "fig06_bt_hotspot_enrichment.png")
