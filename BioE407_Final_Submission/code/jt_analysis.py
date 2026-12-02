"""Jones & Thornton (1996) reproduction: 1BRS validation, Table 2 on 59 examples,
homodimer-interface discrepancy investigation, figures 1-4."""

import json
import math
import platform

import gemmi
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import plot_style as ps
import sasa_interface as si
from benchmarks import JANIN_INTERFACE_AREA_PCT, JT_TABLE2
from janin_scale import COMPOSITION_O, JANIN_M, JANIN_O, RT_298
from paths import FIGURES, MANIFESTS, OUT_JT
from structures import load_structure, structure_path

plt = ps.plt
REGIONS = ["interior", "interface", "exterior"]
CLASS_GROUPS = {
    "homodimer": ["homodimer"],
    "all_heterocomplexes": ["enzyme_inhibitor", "antibody_protein", "other_nonobligate", "other_permanent"],
    "enzyme_inhibitor": ["enzyme_inhibitor"],
    "antibody_protein": ["antibody_protein"],
    "other_nonobligate": ["other_nonobligate"],
    "other_permanent": ["other_permanent"],
}
CLASSES = ["homodimer", "enzyme_inhibitor", "antibody_protein", "other_nonobligate", "other_permanent"]
CLASS_LABEL = {
    "homodimer": "Homodimers",
    "all_heterocomplexes": "All hetero-\ncomplexes",
    "enzyme_inhibitor": "Enzyme–\ninhibitor",
    "antibody_protein": "Antibody–\nprotein",
    "other_nonobligate": "Other,\nnon-obligate",
    "other_permanent": "Other,\npermanent",
}
# Literature barnase/barstar contact residues (Buckle, Schreiber & Fersht 1994).
KNOWN_1BRS_CONTACTS = {
    "P": ["27", "59", "83", "87", "102", "103", "73", "60"],
    "Q": ["29", "35", "38", "39", "76", "33", "42"],
}


def check_janin_scale():
    """Max |printed dG_t - RT ln(f_interior / f_surface)| over the 20 residue types."""
    return max(abs(RT_298 * math.log(i / s) - JANIN_O[k]) for k, (s, i) in COMPOSITION_O.items())


def validate_1brs():
    """SASA module checks on barnase (A) - barstar (D)."""
    lines = []
    st = load_structure(structure_path("1brs"))
    lines.append("1. Chain pairing (heavy-atom pairs < 4 A)")
    for a in ["A", "B", "C"]:
        lines.append(f"   {a}: " + str({b: si.contact_atoms(st, [a], [b]) for b in ["D", "E", "F"]}))

    t, s = si.analyse_pair(st, ["A"], ["D"])
    lines.append("2. Barnase A + barstar D")
    lines += [f"   {k}: {v:.2f}" if isinstance(v, float) else f"   {k}: {v}" for k, v in s.items()]
    iface = t[t.region == "interface"].sort_values(["partner", "d_asa"], ascending=[True, False])
    checks = {}
    for p, name in [("P", "barnase A"), ("Q", "barstar D")]:
        sub = iface[iface.partner == p]
        lines.append(
            f"   interface residues on {name} ({len(sub)}): "
            + ", ".join(f"{r.resname}{r.resnum}({r.d_asa:.0f})" for r in sub.itertuples())
        )
        missed = [r for r in KNOWN_1BRS_CONTACTS[p] if r not in set(sub.resnum)]
        lines.append(f"   literature contacts missed: {missed}")
        checks[f"known_contacts_found_{p}"] = not missed

    checks["area_accounting"] = abs(t.d_asa.sum() - s["buried_total"]) < 1e-6
    checks["no_negative_dasa"] = bool((t.d_asa >= -0.01).all())
    checks["interface_within_contact_range"] = bool(iface.min_dist_partner.max() < 6.6)
    lines.append(f"3. Sum of residue dASA {t.d_asa.sum():.3f} vs A(P)+A(Q)-A(PQ) {s['buried_total']:.3f}")
    lines.append(f"4. Minimum residue dASA {t.d_asa.min():.4f}")
    lines.append(
        f"5. Max interface-residue distance to partner {iface.min_dist_partner.max():.2f} A (limit 6.6 A)"
    )

    lines.append("6. Numerical settings")
    for label, params in [
        ("Lee-Richards 100 slices", si.sasa_parameters(n_slices=100)),
        ("Shrake-Rupley 1000 points", si.sasa_parameters("ShrakeRupley")),
    ]:
        t2, s2 = si.analyse_pair(st, ["A"], ["D"], parameters=params)
        m = t.merge(t2, on=["chain", "resnum"], suffixes=("", "_2"))
        changed = int(((m.d_asa > 1) != (m.d_asa_2 > 1)).sum())
        lines.append(
            f"   {label}: buried {s2['buried_total']:.1f} (vs {s['buried_total']:.1f}); "
            f"max residue difference {np.abs(m.d_asa - m.d_asa_2).max():.2f}; interface calls changed {changed}"
        )

    lines.append("7. Independent copies in the asymmetric unit")
    for a, b in [("A", "D"), ("B", "E"), ("C", "F")]:
        _, sc = si.analyse_pair(st, [a], [b])
        lines.append(
            f"   {a}-{b}: buried per side {sc['buried_half']:.1f}; interface {sc['n_interface_P']} + {sc['n_interface_Q']}"
        )
    lines.append("Checks: " + ", ".join(f"{k}={'PASS' if v else 'FAIL'}" for k, v in checks.items()))

    t.to_csv(OUT_JT / "1brs_residues.csv", index=False)
    (OUT_JT / "1brs_validation.txt").write_text("\n".join(lines) + "\n")
    _write_pymol_script(iface)
    _figure_1brs(t)
    return checks


def _write_pymol_script(iface):
    cmds = [
        "fetch 1brs, async=0",
        "hide everything",
        "show cartoon, chain A+D",
        "color grey80, chain A",
        "color wheat, chain D",
    ]
    for p, ch, col in [("P", "A", "tv_blue"), ("Q", "D", "tv_red")]:
        residues = "+".join(iface[iface.partner == p].resnum)
        cmds += [
            f"select iface_{ch}, chain {ch} and resi {residues}",
            f"show sticks, iface_{ch} and not name N+C+O",
            f"color {col}, iface_{ch}",
        ]
    cmds.append("orient chain A+D")
    (OUT_JT / "1brs_interface.pml").write_text("\n".join(cmds) + "\n")


def _figure_1brs(t):
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.5), constrained_layout=True)
    for ax, (p, name) in zip(axes, [("P", "Barnase (chain A)"), ("Q", "Barstar (chain D)")]):
        sub = t[t.partner == p].reset_index(drop=True)
        x = np.arange(len(sub))
        ax.bar(
            x,
            sub.d_asa,
            color=[ps.REGION_COLOR[r] if r == "interface" else ps.MUTED for r in sub.region],
            width=0.9,
        )
        ax.axhline(si.INTERFACE_CUTOFF, color="k", lw=0.6, ls="--")
        for i, r in sub[sub.region == "interface"].nlargest(8, "d_asa").iterrows():
            ax.text(
                i,
                r.d_asa + 2,
                f"{r.resname.title()}{r.resnum}",
                ha="center",
                fontsize=7,
                rotation=90,
                va="bottom",
            )
        ax.set_xlim(-1, len(sub))
        ax.set_ylim(0, max(sub.d_asa.max() * 1.35, 10))
        ax.set_ylabel("ΔASA on complexation (Å²)")
        ifc = sub[sub.region == "interface"]
        ax.set_title(
            f"{name}: {len(ifc)} interface residues, {ifc.d_asa.sum():.0f} Å² buried", loc="left", fontsize=10
        )
        ax.set_xticks(x[::10])
        ax.set_xticklabels(sub.resnum[::10], fontsize=8)
    axes[1].set_xlabel("Residue number (author numbering)")
    axes[0].legend(
        handles=[
            Patch(color=ps.ORANGE, label="interface (ΔASA > 1 Å²)"),
            Line2D([], [], color="k", ls="--", lw=0.6, label="1 Å² threshold"),
        ],
        loc="upper left",
        fontsize=8,
        frameon=False,
    )
    fig.suptitle("1BRS barnase–barstar: per-residue ΔASA (FreeSASA Lee–Richards, 1.4 Å probe)", fontsize=11)
    ps.save(fig, FIGURES / "fig01_1brs_interface.png")


def _region_means(table, scale):
    t = table[table.standard]
    out = {}
    for r in REGIONS:
        values = t.loc[t.region == r, "resname"].map(scale)
        out[r] = values.mean() if len(values) else np.nan
        out[f"n_{r}"] = len(values)
    return out


def run_table2():
    """Three-state SASA and region hydrophobicity for the 59 manifest examples."""
    manifest = pd.read_csv(MANIFESTS / "jt_manifest.csv", dtype=str).fillna("")
    residue_dir = OUT_JT / "residues"
    residue_dir.mkdir(parents=True, exist_ok=True)
    rows, excluded, tables = [], [], []
    for e in manifest.itertuples():
        try:
            path = structure_path(e.pdb_used, int(e.assembly) if e.assembly else None)
            st = load_structure(path, int(e.model))
            t, s = si.analyse_pair(st, e.P.split(";"), e.Q.split(";"))
            if s["n_interface_P"] == 0 or s["n_interface_Q"] == 0:
                raise ValueError("no interface residues on one partner")
            if s["min_residue_d_asa"] < -1.0:
                raise ValueError(f"substantially negative dASA {s['min_residue_d_asa']:.2f}")
        except Exception as err:
            excluded.append({"example_id": e.example_id, "pdb_used": e.pdb_used, "reason": repr(err)})
            continue
        t.insert(0, "example_id", e.example_id)
        t.insert(1, "jt_class", e.jt_class)
        t["janin_O"] = t.resname.map(JANIN_O)
        t["janin_M"] = t.resname.map(JANIN_M)
        t.to_csv(residue_dir / f"{e.example_id}.csv", index=False)
        tables.append(t)

        row = {
            "example_id": e.example_id,
            "pdb_used": e.pdb_used,
            "jt_class": e.jt_class,
            "P": e.P,
            "Q": e.Q,
            "assembly": e.assembly or "asym_unit",
            **s,
        }
        # J&T Table 2 footnote: antibody-protein dASA is the area buried on the antigen.
        row["dasa_per_subunit"] = s["buried_Q"] if e.jt_class == "antibody_protein" else s["buried_half"]
        for tag, scale in [("O", JANIN_O), ("M", JANIN_M)]:
            for k, v in _region_means(t, scale).items():
                row[k if k.startswith("n_") else f"{k}_{tag}"] = v
        if e.jt_class == "antibody_protein":
            for k, v in _region_means(t[t.partner == "Q"], JANIN_O).items():
                row[f"antigen_{k}" if k.startswith("n_") else f"antigen_{k}_O"] = v
        row["n_interface_residues"] = row.pop("n_interface")
        rows.append(row)

    per = pd.DataFrame(rows)
    residues = pd.concat(tables, ignore_index=True)
    per.to_csv(OUT_JT / "jt_per_example.csv", index=False)
    residues.to_csv(OUT_JT / "jt_all_residues.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    pd.DataFrame(excluded, columns=["example_id", "pdb_used", "reason"]).to_csv(
        OUT_JT / "jt_excluded.csv", index=False
    )
    summary = _class_summary(per, residues)
    summary.to_csv(OUT_JT / "jt_table2_comparison.csv", index=False)
    (OUT_JT / "jt_run_settings.json").write_text(
        json.dumps(
            {
                "python": platform.python_version(),
                "gemmi": gemmi.__version__,
                "pandas": pd.__version__,
                "numpy": np.__version__,
                "algorithm": "LeeRichards",
                "probe": si.PROBE_RADIUS,
                "n_slices": si.N_SLICES,
                "radii": "ProtOr (FreeSASA default classifier)",
                "interface_cutoff_A2": si.INTERFACE_CUTOFF,
                "interior_cutoff_pct": si.INTERIOR_CUTOFF,
                "n_processed": len(per),
                "n_excluded": len(excluded),
            },
            indent=1,
        )
    )
    return per, residues, summary, excluded


def _class_summary(per, residues):
    rows = []
    for group, classes in CLASS_GROUPS.items():
        d = per[per.jt_class.isin(classes)]
        r = residues[residues.jt_class.isin(classes) & residues.standard]
        pub = JT_TABLE2[group]
        row = {
            "group": group,
            "n_examples": len(d),
            "n_published": pub["n"],
            "dasa_mean": d.dasa_per_subunit.mean(),
            "dasa_sd": d.dasa_per_subunit.std(),
            "dasa_published": pub["dasa"],
        }
        for reg in REGIONS:
            row[f"{reg}_O"] = d[f"{reg}_O"].mean()
            row[f"{reg}_O_sd"] = d[f"{reg}_O"].std()
            row[f"{reg}_published"] = pub[reg]
            row[f"{reg}_M"] = d[f"{reg}_M"].mean()
            row[f"{reg}_O_pooled"] = r.loc[r.region == reg, "janin_O"].mean()
        rows.append(row)
    return pd.DataFrame(rows)


def investigate_homodimer_interface(per, residues):
    """Alternative conventions for the homodimer interface mean (published +0.12)."""
    manifest = pd.read_csv(MANIFESTS / "jt_manifest.csv", dtype=str).fillna("")
    homo = residues[(residues.jt_class == "homodimer") & residues.standard].copy()
    homo["rel_cx"] = homo.rel_sep * homo.asa_cx / homo.asa_sep.where(homo.asa_sep > 0)
    iface = homo[homo.region == "interface"]

    def per_example_mean(df, weight=None):
        if weight is None:
            return df.groupby("example_id").janin_O.mean().mean()
        return (
            df.groupby("example_id")
            .apply(lambda g: (g.janin_O * g[weight]).sum() / g[weight].sum(), include_groups=False)
            .mean()
        )

    superseded = set(manifest.loc[manifest.jt_code != manifest.pdb_used, "example_id"])
    generated = set(manifest.loc[manifest.assembly != "", "example_id"])
    janin_area_mean = sum(JANIN_INTERFACE_AREA_PCT[k] * JANIN_O[k] for k in JANIN_O) / sum(
        JANIN_INTERFACE_AREA_PCT.values()
    )
    rows = [
        ("primary: residue mean per example, Janin O", per_example_mean(iface)),
        ("Janin M column", iface.groupby("example_id").janin_M.mean().mean()),
        ("pooled residues (no per-example averaging)", iface.janin_O.mean()),
        ("dASA-weighted per example", per_example_mean(iface, "d_asa")),
        ("separated-ASA-weighted per example", per_example_mean(iface, "asa_sep")),
        ("interface cutoff dASA > 5 A^2", per_example_mean(iface[iface.d_asa > 5])),
        ("interface cutoff dASA > 10 A^2", per_example_mean(iface[iface.d_asa > 10])),
        ("interface cutoff dASA > 20 A^2", per_example_mean(iface[iface.d_asa > 20])),
        ("interface residues buried in complex (rel ASA <= 5 %)", per_example_mean(iface[iface.rel_cx <= 5])),
        (
            "only examples whose J&T code is current",
            per_example_mean(iface[~iface.example_id.isin(superseded)]),
        ),
        (
            "only dimers present in the asymmetric unit",
            per_example_mean(iface[~iface.example_id.isin(generated)]),
        ),
        ("Janin 1988 Table 6 oligomer interfaces, area-weighted (independent data)", janin_area_mean),
    ]
    out = pd.DataFrame(rows, columns=["variant", "homodimer_interface_mean"])
    out["published"] = JT_TABLE2["homodimer"]["interface"]
    out.to_csv(OUT_JT / "jt_homodimer_interface_investigation.csv", index=False)
    n_pos = int((per[per.jt_class == "homodimer"].interface_O > 0).sum())
    return out, n_pos


def jt_figures(per, summary):
    _figure_table2(summary)
    _figure_per_example(per, summary)
    _figure_interface_size(per, summary)


def _figure_table2(summary):
    fig, ax = plt.subplots(figsize=(10, 5.2), constrained_layout=True)
    x = np.arange(len(summary))
    offset = {"interior": -0.22, "interface": 0, "exterior": 0.22}
    for reg in REGIONS:
        xs = x + offset[reg]
        col, mk = ps.REGION_COLOR[reg], ps.REGION_MARKER[reg]
        ax.scatter(
            xs,
            summary[f"{reg}_published"],
            marker=mk,
            s=90,
            facecolor="white",
            edgecolor=col,
            linewidth=1.8,
            zorder=3,
        )
        ax.scatter(
            xs, summary[f"{reg}_O"], marker=mk, s=60, color=col, zorder=4, edgecolor="white", linewidth=1
        )
        for xi, p, c in zip(xs, summary[f"{reg}_published"], summary[f"{reg}_O"]):
            ax.plot([xi, xi], [p, c], color=col, lw=1, alpha=0.6, zorder=2)
    ax.axhline(0, color=ps.MUTED, lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{CLASS_LABEL[g]}\n(n={n})" for g, n in zip(summary.group, summary.n_examples)])
    ax.set_ylabel("Mean Janin ΔG$_t$ (kcal/mol)\n← hydrophilic      hydrophobic →")
    ps.grid(ax)
    hd = summary[summary.group == "homodimer"].iloc[0]
    ax.annotate(
        f"homodimer interface:\npublished {hd.interface_published:+.2f}, computed {hd.interface_O:+.2f}",
        xy=(0.03, hd.interface_published),
        xytext=(0.12, 0.03),
        fontsize=8.5,
        color=ps.INK,
        arrowprops=dict(arrowstyle="-", color=ps.MUTED, lw=0.8),
    )
    handles = [
        Line2D([], [], marker=ps.REGION_MARKER[r], ls="", color=ps.REGION_COLOR[r], ms=8, label=r)
        for r in REGIONS
    ]
    handles += [
        Line2D([], [], marker="o", ls="", mfc=ps.INK, mec=ps.INK, ms=7, label="computed (filled)"),
        Line2D([], [], marker="o", ls="", mfc="white", mec=ps.INK, ms=8, label="J&T Table 2 (open)"),
    ]
    ax.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=5, frameon=False, fontsize=9
    )
    ax.set_title(
        f"Jones & Thornton (1996) Table 2 hydrophobicity: reproduction on {int(summary.n_examples.iloc[:2].sum())} complexes",
        loc="left",
        fontsize=11,
        color=ps.INK,
    )
    ps.save(fig, FIGURES / "fig02_jt_hydrophobicity_vs_published.png")


def _figure_per_example(per, summary):
    published_interface = summary.set_index("group")["interface_published"]
    offset = {"interior": -0.22, "interface": 0, "exterior": 0.22}
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(10, 5), constrained_layout=True)
    for i, c in enumerate(CLASSES):
        d = per[per.jt_class == c]
        for reg in REGIONS:
            jitter = rng.uniform(-0.07, 0.07, len(d))
            ax.scatter(
                i + offset[reg] + jitter,
                d[f"{reg}_O"],
                s=22,
                color=ps.REGION_COLOR[reg],
                marker=ps.REGION_MARKER[reg],
                alpha=0.85,
                edgecolor="white",
                linewidth=0.5,
                zorder=3,
            )
            m = d[f"{reg}_O"].mean()
            ax.plot([i + offset[reg] - 0.09, i + offset[reg] + 0.09], [m, m], color=ps.INK, lw=2, zorder=4)
        ax.plot([i - 0.09, i + 0.09], [published_interface[c]] * 2, color=ps.ORANGE, lw=2, ls=":", zorder=5)
    ax.axhline(0, color=ps.MUTED, lw=0.8)
    ax.set_xticks(range(len(CLASSES)))
    ax.set_xticklabels([f"{CLASS_LABEL[c]}\n(n={(per.jt_class == c).sum()})" for c in CLASSES])
    ax.set_ylabel("Mean Janin ΔG$_t$ per example (kcal/mol)")
    ax.set_ylim(-0.75, 0.75)
    ps.grid(ax)
    clipped = per[(per[[f"{r}_O" for r in REGIONS]] < -0.75).any(axis=1)]
    note = (
        "; not shown (below −0.75): "
        + ", ".join(f"{e.example_id} interior ({e.n_interior} residues)" for e in clipped.itertuples())
        if len(clipped)
        else ""
    )
    handles = [
        Line2D([], [], marker=ps.REGION_MARKER[r], ls="", color=ps.REGION_COLOR[r], ms=7, label=r)
        for r in REGIONS
    ]
    handles += [
        Line2D([], [], color=ps.INK, lw=2, label="class mean (computed)"),
        Line2D([], [], color=ps.ORANGE, lw=2, ls=":", label="J&T published interface mean"),
    ]
    ax.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=5, frameon=False, fontsize=9
    )
    ax.set_title(
        f"Per-complex distributions: each point = one complex{note}", loc="left", fontsize=11, color=ps.INK
    )
    ps.save(fig, FIGURES / "fig03_jt_per_example_hydrophobicity.png")


def _figure_interface_size(per, summary):
    rng = np.random.default_rng(0)
    s = summary.set_index("group")
    fig, ax = plt.subplots(figsize=(10, 4.6), constrained_layout=True)
    for i, c in enumerate(CLASSES):
        d = per[per.jt_class == c]
        ax.scatter(
            i + rng.uniform(-0.12, 0.12, len(d)),
            d.dasa_per_subunit,
            s=24,
            color=ps.BLUE,
            alpha=0.8,
            edgecolor="white",
            linewidth=0.5,
            zorder=3,
        )
        ax.plot([i - 0.2, i + 0.2], [s.loc[c, "dasa_mean"]] * 2, color=ps.INK, lw=2, zorder=4)
        ax.plot([i - 0.2, i + 0.2], [s.loc[c, "dasa_published"]] * 2, color=ps.ORANGE, lw=2, ls=":", zorder=5)
        ax.text(
            i + 0.24,
            s.loc[c, "dasa_mean"],
            f"{s.loc[c, 'dasa_mean']:.0f}\n({s.loc[c, 'dasa_published']:.0f})",
            fontsize=8,
            va="center",
            color=ps.INK,
        )
    ax.set_xticks(range(len(CLASSES)))
    ax.set_xticklabels([f"{CLASS_LABEL[c]}\n(n={(per.jt_class == c).sum()})" for c in CLASSES])
    ax.set_ylabel("ΔASA per subunit (Å²)")
    ps.grid(ax)
    ax.legend(
        handles=[
            Line2D([], [], color=ps.INK, lw=2, label="computed mean"),
            Line2D([], [], color=ps.ORANGE, lw=2, ls=":", label="J&T Table 2 mean (in brackets)"),
        ],
        loc="upper right",
        frameon=False,
        fontsize=9,
    )
    ax.set_title(
        "Interface size: ΔASA per subunit (antibody–protein: antigen side)",
        loc="left",
        fontsize=11,
        color=ps.INK,
    )
    ps.save(fig, FIGURES / "fig04_jt_interface_size.png")


def run():
    """Stage 1 entry point. Returns a dict of headline results for the run log."""
    OUT_JT.mkdir(parents=True, exist_ok=True)
    scale_error = check_janin_scale()
    checks = validate_1brs()
    per, residues, summary, excluded = run_table2()
    investigation, n_positive = investigate_homodimer_interface(per, residues)
    jt_figures(per, summary)
    report = [
        f"Janin scale transcription check: max |printed - recomputed| = {scale_error:.3f} kcal/mol",
        f"1BRS checks: {checks}",
        f"processed {len(per)} / 59 examples; excluded {len(excluded)}",
        summary[
            ["group", "n_examples", "dasa_mean", "dasa_published"]
            + [f"{r}_{k}" for r in REGIONS for k in ("O", "published")]
        ]
        .round(3)
        .to_string(index=False),
        "",
        "Homodimer interface investigation (published +0.12):",
        investigation.round(3).to_string(index=False),
        f"homodimer examples with a positive interface mean: {n_positive} / {(per.jt_class == 'homodimer').sum()}",
    ]
    (OUT_JT / "jt_report.txt").write_text("\n".join(report) + "\n")
    return {"n_processed": len(per), "n_excluded": len(excluded), "checks": checks}
