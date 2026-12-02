"""Stage 5: independent checks of stages 1-4. Writes outputs/05_audit/audit_checks.csv
and audit_report.txt; every check is PASS or FAIL with the measured value."""

import os
import tempfile
from pathlib import Path

import freesasa
import gemmi
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

import skempi
from benchmarks import JT_TABLE2
from janin_scale import JANIN_O
from jt_analysis import CLASS_GROUPS, REGIONS, check_janin_scale
from modern_dataset import MAX_RESOLUTION, MIN_SCORED_INTERFACE
from paths import MANIFESTS, OUT_AUDIT, OUT_BT, OUT_CT, OUT_JT, OUT_MODERN, SKEMPI_CSV
from structures import load_structure, structure_path

SAMPLE_SEED = 2026
SHRAKE_RUPLEY_EXAMPLES = [
    ("1brs", "A", "D"),
    ("2ptc", "E", "I"),
    ("1cho", "EFG", "I"),
    ("3hfm", "LH", "Y"),
    ("1atn", "A", "D"),
    ("4mdh", "A", "B"),
]
BACKBONE = {"N", "CA", "C", "O", "OXT"}


class Audit:
    def __init__(self, scratch):
        """scratch: private temporary directory for intermediate PDB files (removed by run())."""
        self.rows = []
        self.scratch = Path(scratch)

    def check(self, stage, name, passed, value="", kind="correctness"):
        """kind: 'correctness' (the code computes what it claims) or 'reproduction' (agreement with a paper)."""
        self.rows.append(
            {
                "stage": stage,
                "kind": kind,
                "check": name,
                "result": "PASS" if passed else "FAIL",
                "value": str(value),
            }
        )


def _subset_pdb(directory, st, chains, drop=None):
    """PDB file in `directory` holding the given chains; `drop` = {(chain, resnum)} residues to truncate at CB."""
    model = gemmi.Model("1")
    for ch in st[0]:
        if ch.name not in chains:
            continue
        new = gemmi.Chain(ch.name)
        for res in ch.get_polymer():
            key = (ch.name, f"{res.seqid.num}{res.seqid.icode.strip()}")
            r = res.clone()
            if drop and key in drop:
                for i in range(len(r) - 1, -1, -1):
                    if r[i].name not in BACKBONE | {"CB"}:
                        del r[i]
            new.add_residue(r)
        model.add_chain(new)
    out = gemmi.Structure()
    out.add_model(model)
    out.setup_entities()
    descriptor, path = tempfile.mkstemp(suffix=".pdb", dir=directory)
    os.close(descriptor)
    out.write_pdb(path)
    return path


def _bio_residue_sasa(path):
    model = PDBParser(QUIET=True).get_structure("s", path)[0]
    ShrakeRupley().compute(model, level="R")
    return {(r.get_parent().id, f"{r.id[1]}{r.id[2].strip()}"): r.sasa for r in model.get_residues()}


def _freesasa_side(path, chain, resnum):
    s = freesasa.Structure(path, options={"hetatm": True})
    r = freesasa.calc(
        s, freesasa.Parameters({"algorithm": freesasa.LeeRichards, "probe-radius": 1.4, "n-slices": 20})
    )
    return r.residueAreas()[chain][resnum].sideChain


def audit_jt(a):
    per = pd.read_csv(OUT_JT / "jt_per_example.csv")
    summary = pd.read_csv(OUT_JT / "jt_table2_comparison.csv").set_index("group")
    residues = pd.read_csv(OUT_JT / "jt_all_residues.csv.gz", dtype={"resnum": str})
    excluded = pd.read_csv(OUT_JT / "jt_excluded.csv")
    a.check(
        "J&T",
        "59 examples processed, none excluded",
        len(per) == 59 and len(excluded) == 0,
        f"{len(per)} / {len(excluded)}",
    )
    counts = per.jt_class.value_counts().to_dict()
    expected = {
        "homodimer": 32,
        "enzyme_inhibitor": 10,
        "antibody_protein": 6,
        "other_nonobligate": 7,
        "other_permanent": 4,
    }
    a.check("J&T", "class sizes match J&T Table 1 (32/10/6/7/4)", counts == expected, counts)
    a.check(
        "J&T",
        "Janin dG_t transcription vs composition columns (max error < 0.05)",
        check_janin_scale() < 0.05,
        f"{check_janin_scale():.3f}",
    )
    sums = residues.groupby("example_id").d_asa.sum()
    accounting = (sums - per.set_index("example_id").buried_total).abs().max()
    a.check(
        "J&T",
        "sum of residue dASA equals A_P + A_Q - A_PQ in every example",
        accounting < 1e-6,
        f"max diff {accounting:.2e}",
    )
    a.check(
        "J&T",
        "no residue dASA below -0.5 A^2",
        residues.d_asa.min() > -0.5,
        f"min {residues.d_asa.min():.3f}",
    )
    far = residues.loc[residues.region == "interface", "min_dist_partner"].max()
    a.check(
        "J&T",
        "every interface residue within contact range of partner (< 6.6 A)",
        far < 6.6,
        f"max {far:.2f} A",
    )
    regions_ok = set(residues.region) <= {"interface", "interior", "exterior", "unclassified"}
    a.check(
        "J&T",
        "regions mutually exclusive and labelled",
        regions_ok and residues.duplicated(["example_id", "chain", "resnum"]).sum() == 0,
    )

    std = residues[residues.standard].copy()
    std["h"] = std.resname.map(JANIN_O)
    worst = 0.0
    for group, classes in CLASS_GROUPS.items():
        means = std[std.jt_class.isin(classes)].groupby(["example_id", "region"]).h.mean().unstack()
        for reg in REGIONS:
            worst = max(worst, abs(means[reg].mean() - summary.loc[group, f"{reg}_O"]))
    a.check(
        "J&T",
        "class hydrophobicity means recomputed from residue tables",
        worst < 1e-9,
        f"max diff {worst:.1e}",
    )
    within = [abs(summary.loc[g, f"{r}_O"] - JT_TABLE2[g][r]) for g in JT_TABLE2 for r in REGIONS]
    a.check(
        "J&T",
        "all 18 Table 2 hydrophobicity values within 0.015 of the published values",
        sum(d <= 0.015 for d in within) == len(within),
        f"{sum(d <= 0.015 for d in within)} of {len(within)}",
        kind="reproduction",
    )
    dasa = [abs(summary.loc[g, "dasa_mean"] - JT_TABLE2[g]["dasa"]) / JT_TABLE2[g]["dasa"] for g in JT_TABLE2]
    a.check(
        "J&T",
        "all 6 Table 2 dASA means within 3 % of the published values",
        max(dasa) < 0.03,
        f"max {max(dasa):.1%}",
        kind="reproduction",
    )

    manifest = pd.read_csv(MANIFESTS / "jt_manifest.csv", dtype=str).fillna("").set_index("example_id")
    agreement, area_diff = [], []
    for code, p, q in SHRAKE_RUPLEY_EXAMPLES:
        ex = manifest.index[manifest.pdb_used == code]
        st = load_structure(structure_path(code))
        complex_sasa = _bio_residue_sasa(_subset_pdb(a.scratch, st, list(p + q)))
        separated = {
            **_bio_residue_sasa(_subset_pdb(a.scratch, st, list(p))),
            **_bio_residue_sasa(_subset_pdb(a.scratch, st, list(q))),
        }
        d = {k: separated[k] - complex_sasa[k] for k in complex_sasa}
        ours = residues[residues.example_id == ex[0]] if len(ex) else None
        if ours is None:
            from sasa_interface import analyse_pair

            ours, _ = analyse_pair(st, list(p), list(q))
        mine = set(
            zip(ours.loc[ours.region == "interface", "chain"], ours.loc[ours.region == "interface", "resnum"])
        )
        theirs = {k for k, v in d.items() if v > 1.0}
        agreement.append(len(mine & theirs) / len(mine | theirs))
        area_diff.append(abs(sum(d.values()) - ours.d_asa.sum()) / ours.d_asa.sum())
    a.check(
        "J&T",
        "independent SASA (Biopython Shrake-Rupley): interface-set Jaccard >= 0.85 on 6 complexes",
        min(agreement) >= 0.85,
        "Jaccard " + ", ".join(f"{x:.2f}" for x in agreement),
    )
    a.check(
        "J&T",
        "independent SASA: buried area within 10 % on 6 complexes",
        max(area_diff) < 0.10,
        "rel diff " + ", ".join(f"{x:.3f}" for x in area_diff),
    )
    investigation = pd.read_csv(OUT_JT / "jt_homodimer_interface_investigation.csv")
    signs = (investigation.homodimer_interface_mean > 0).sum()
    a.check(
        "J&T",
        "homodimer interface +0.12 reproduced by at least one tested convention",
        False,
        f"{signs} of {len(investigation)} variants positive (only the 'buried in complex' subset, +0.21)",
        kind="reproduction",
    )


def audit_bt(a):
    mutations = pd.read_csv(OUT_BT / "bt_mutations.csv", dtype={"resnum": str})
    dataset = pd.read_csv(OUT_BT / "bt_dataset.csv", dtype={"resnum": str})
    manifest = pd.read_csv(MANIFESTS / "bt_manifest.csv", dtype=str)
    table = skempi.load(SKEMPI_CSV)
    rows = skempi.single_alanine_rows(table, list(manifest.skempi_pdb))
    unique = rows.drop_duplicates(["#Pdb", "Mutation(s)_PDB"])
    a.check(
        "B&T",
        "every unique single-Ala mutation has exactly one status",
        len(mutations) == len(unique) and not mutations.duplicated(["skempi_pdb", "mutation"]).any(),
        f"{len(mutations)} statuses, {len(unique)} mutations",
    )
    a.check(
        "B&T",
        "Figure 5 set = status ok; enrichment set = ok + buried_lt10",
        (dataset.status.isin(["ok", "buried_lt10"])).all()
        and len(dataset) == mutations.status.isin(["ok", "buried_lt10"]).sum(),
        f"ok {int((mutations.status == 'ok').sum())}, enrichment {len(dataset)}",
    )
    a.check(
        "B&T",
        "side-chain filter: all ok residues >= 10 A^2 in separated monomer",
        dataset.loc[dataset.status == "ok", "side_sep"].min() >= 10,
        f"min {dataset.loc[dataset.status == 'ok', 'side_sep'].min():.1f}",
    )
    a.check(
        "B&T",
        "O_trans (d_side) = side_sep - side_cx",
        (dataset.d_side - (dataset.side_sep - dataset.side_cx)).abs().max() < 1e-9,
    )
    mismatches = 0
    for system in manifest.itertuples():
        st = load_structure(structure_path(system.bt_pdb))
        for r in dataset[dataset.system == system.system].itertuples():
            wt = skempi.parse_mutation(r.mutation)[0]
            res = st[0][r.chain]
            found = [x for x in res if f"{x.seqid.num}{x.seqid.icode.strip()}" == r.resnum]
            mismatches += len(found) != 1 or skempi.one_letter(found[0].name) != wt
    a.check(
        "B&T",
        "mapped residues re-read from structures: wild type matches SKEMPI",
        mismatches == 0,
        f"{mismatches} mismatches",
    )
    lower = mutations[mutations.mutation.str.match(r"^..-?\d+[a-z].$")]
    a.check(
        "B&T",
        "lower-case SKEMPI insertion codes mapped (case fix)",
        lower.status.isin(["ok", "buried_lt10"]).all(),
        ", ".join(f"{m} {s}" for m, s in zip(lower.mutation, lower.status)) or "none",
    )
    correlations = pd.read_csv(OUT_BT / "bt_correlations.csv")
    spread = correlations.pearson_r.max() - correlations.pearson_r.min()
    a.check(
        "B&T",
        "Pearson r stable across mapping sensitivity sets (range < 0.15)",
        spread < 0.15,
        ", ".join(f"{s}: {r:.3f}" for s, r in zip(correlations.set, correlations.pearson_r)),
    )


def audit_cistrans(a):
    shaves = pd.read_csv(OUT_CT / "truncation_validation_shaves.csv")
    worst = (shaves.computed - shaves.published).abs().max()
    a.check(
        "cis/trans",
        "Cβ truncation reproduces B&T alanine shaves (|diff| < 0.5 A^2)",
        worst < 0.5,
        ", ".join(
            f"{s}: {c:.1f} vs {p:.1f}" for s, c, p in zip(shaves.shave, shaves.computed, shaves.published)
        ),
    )
    validation = pd.read_csv(OUT_CT / "cistrans_validation_set.csv", dtype={"resnum": str})
    modern = pd.read_csv(OUT_MODERN / "modern_cistrans_residues.csv", dtype={"resnum": str})
    for label, df in [("validation", validation), ("modern", modern)]:
        o_cis = df[[c for c in df.columns if c.startswith("o_cis_") and "norm" not in c]]
        a.check(
            "cis/trans",
            f"{label}: O_cis >= 0 and non-decreasing with cutoff",
            (o_cis >= -0.01).all().all() and (o_cis.diff(axis=1).iloc[:, 1:] >= -0.01).all().all(),
        )
        a.check(
            "cis/trans",
            f"{label}: O_trans = side_sep - side_cx",
            (df.o_trans - (df.side_sep - df.side_cx)).abs().max() < 1e-9,
        )
        a.check(
            "cis/trans",
            f"{label}: hot = (ddG >= 2)",
            (df.hot == (df.ddg >= 2.0)).all(),
            f"{int(df.hot.sum())} hot",
        )
    stats = pd.read_csv(OUT_CT / "cistrans_validation_stats.csv")
    primary = stats[stats.set.str.startswith("primary")]
    expected = (validation.jt_region == "interface").sum()
    a.check(
        "cis/trans",
        "validation primary statistics use the interface residues only",
        (primary.n_residues == expected).all(),
        f"{int(primary.n_residues.iloc[0])} = {expected}",
    )
    modern_stats = pd.read_csv(OUT_MODERN / "modern_cistrans_stats.csv")
    a.check(
        "cis/trans",
        "modern primary statistics use all scored interface residues",
        (modern_stats[modern_stats.set.str.startswith("primary")].n_residues == len(modern)).all(),
        len(modern),
    )

    rng = np.random.default_rng(SAMPLE_SEED)
    manifest = pd.read_csv(MANIFESTS / "bt_manifest.csv", dtype=str).set_index("system")
    sample = [
        ("validation", r)
        for r in validation.iloc[rng.choice(len(validation), 15, replace=False)].itertuples()
    ]
    sample += [("modern", r) for r in modern.iloc[rng.choice(len(modern), 15, replace=False)].itertuples()]
    worst_sep, worst_trunc = 0.0, 0.0
    for label, r in sample:
        if label == "validation":
            m = manifest.loc[r.system]
            code, components = m.bt_pdb, [m.P.split(";"), m.Q.split(";")]
        else:
            code, p, q = r.system.split("_")
            components = [list(p), list(q)]
        chains = next(c for c in components if r.chain in c)
        st = load_structure(structure_path(code))
        ns = gemmi.NeighborSearch(st[0], st.cell, 7).populate()
        target = next(x for x in st[0][r.chain] if f"{x.seqid.num}{x.seqid.icode.strip()}" == r.resnum)
        neighbours = set()
        for atom in target:
            if atom.name in BACKBONE:
                continue
            for mark in ns.find_atoms(atom.pos, "\0", radius=6.0):
                cra = mark.to_cra(st[0])
                key = (cra.chain.name, f"{cra.residue.seqid.num}{cra.residue.seqid.icode.strip()}")
                if (
                    cra.chain.name == r.chain
                    and key != (r.chain, r.resnum)
                    and cra.atom.pos.dist(atom.pos) < 6.0
                ):
                    neighbours.add(key)
        sep = _freesasa_side(_subset_pdb(a.scratch, st, chains), r.chain, r.resnum)
        trunc = _freesasa_side(_subset_pdb(a.scratch, st, chains, neighbours), r.chain, r.resnum)
        worst_sep = max(worst_sep, abs(sep - r.side_sep))
        worst_trunc = max(worst_trunc, abs(trunc - r.side_trunc_6))
    a.check(
        "cis/trans",
        "independent recomputation (gemmi edit + FreeSASA file reader), 30 sampled residues, 6 A",
        worst_sep < 0.5 and worst_trunc < 0.5,
        f"max |diff| separated {worst_sep:.3f}, truncated {worst_trunc:.3f} A^2",
    )


def audit_modern(a):
    complexes = pd.read_csv(OUT_MODERN / "modern_complexes.csv")
    mutations = pd.read_csv(OUT_MODERN / "modern_mutations.csv", dtype={"resnum": str})
    included = complexes[complexes.included]
    a.check(
        "modern",
        "criterion (i): every candidate has >= 1 single-Ala SKEMPI row",
        (complexes.n_single_ala_rows >= 1).all(),
    )
    a.check(
        "modern",
        "criterion (ii): included complexes are X-ray at <= 3.0 A",
        (included.method == "X-RAY DIFFRACTION").all() and (included.resolution <= MAX_RESOLUTION).all(),
        f"max {included.resolution.max():.2f} A",
    )
    a.check(
        "modern",
        "criterion (ii): included complexes have a biological assembly without symmetry",
        included.assembly.notna().all(),
    )
    scored = mutations[mutations.status == "scored"].groupby("entry").size()
    recount = scored.reindex(included.entry).fillna(0)
    a.check(
        "modern",
        "criterion (iv): included complexes have >= 5 scored interface residues (recounted)",
        (recount >= MIN_SCORED_INTERFACE).all(),
        f"min {int(recount.min())}",
    )
    passes_but_excluded = complexes[
        ~complexes.included
        & complexes.exclusion_reason.str.startswith("iv")
        & (complexes.entry.map(scored).fillna(0) >= MIN_SCORED_INTERFACE)
    ]
    a.check(
        "modern", "no complex excluded under (iv) has >= 5 scored residues", len(passes_but_excluded) == 0
    )
    s = mutations[mutations.status == "scored"]
    a.check(
        "modern",
        "scored residues: interface, side chain >= 10 A^2, exact ddG",
        (s.jt_region == "interface").all() and (s.side_sep >= 10).all() and s.ddg.notna().all(),
    )
    a.check(
        "modern",
        "every excluded complex has a recorded reason",
        (complexes.loc[~complexes.included, "exclusion_reason"] != "").all(),
    )
    a.check(
        "modern",
        "overlap with B&T validation set identified (informational)",
        True,
        ", ".join(included.loc[included.bt_overlap, "entry"]),
    )


def run():
    OUT_AUDIT.mkdir(parents=True, exist_ok=True)
    # Intermediate PDB files live in a private directory that is deleted on exit, including after errors.
    with tempfile.TemporaryDirectory(prefix="bioe407_audit_") as scratch:
        a = Audit(scratch)
        for fn in (audit_jt, audit_bt, audit_cistrans, audit_modern):
            try:
                fn(a)
            except Exception as err:
                a.check(fn.__name__.replace("audit_", ""), "audit stage completed", False, repr(err))
    table = pd.DataFrame(a.rows)
    table.to_csv(OUT_AUDIT / "audit_checks.csv", index=False)
    lines = []
    for kind, title in [
        ("correctness", "Code correctness checks"),
        ("reproduction", "Agreement with published values"),
    ]:
        sub = table[table.kind == kind]
        lines.append(f"{title}: {(sub.result == 'PASS').sum()} PASS, {(sub.result == 'FAIL').sum()} FAIL")
        lines += [
            f"  {r.result}  [{r.stage}] {r.check}" + (f"  ({r.value})" if r.value else "")
            for r in sub.itertuples()
        ]
        lines.append("")
    (OUT_AUDIT / "audit_report.txt").write_text("\n".join(lines) + "\n")
    return table
