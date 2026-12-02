"""Modern PDB-SKEMPI 2.0 extension dataset (proposal Section 3, criteria i-iv).

A complex is a SKEMPI #Pdb entry (PDB code, partner P chains, partner Q chains).
  (i)   at least one single substitution to alanine in SKEMPI 2.0
  (ii)  current PDB entry, X-ray, resolution <= 3.0 A, and partners P and Q present together
        in one annotated biological assembly without a symmetry operation (so the
        deposited coordinates are the bound biological complex)
  (iii) mutation string maps onto the structure: chain in the complex, residue present
        with SKEMPI's numbering, and wild-type residue identical
  (iv)  at least five scored interface residues: mapped, exact ddG, side chain >= 10 A^2
        exposed in the separated component, residue dASA > 1 A^2 (J&T interface)
Criterion (iii) is applied per mutation; complexes with any mapping failure are
reported so the strict whole-complex reading can be analysed as a sensitivity set.
"""

import numpy as np
import pandas as pd

import sasa_interface as si
import skempi
from paths import MANIFESTS, OUT_MODERN, RCSB_ENTRIES, SKEMPI_CSV
from structures import load_structure, structure_path

MAX_RESOLUTION = 3.0
MIN_SCORED_INTERFACE = 5
MAPPING_FAILURES = {
    "unparseable_mutation",
    "chain_not_in_complex",
    "residue_not_in_structure",
    "wildtype_mismatch",
}


def split_entry(entry):
    code, p_chains, q_chains = entry.split("_")
    return code, list(p_chains), list(q_chains)


def assembly_without_symmetry(st, chains):
    """Name of a biological assembly holding all chains with an identity operator, else None."""
    model = st[0]
    subchain = {c: model[c].get_polymer().subchain_id() for c in chains}
    for assembly in st.assemblies:
        covered = set()
        for gen in assembly.generators:
            if not any(op.transform.is_identity() for op in gen.operators):
                continue
            for c in chains:
                if c in gen.chains or subchain[c] in gen.subchains:
                    covered.add(c)
        if covered == set(chains):
            return assembly.name
    return None


def pair_key(protein_1, protein_2):
    return " | ".join(sorted([str(protein_1).strip().lower(), str(protein_2).strip().lower()]))


def build():
    table = skempi.load(SKEMPI_CSV)
    metadata = pd.read_csv(RCSB_ENTRIES).set_index("pdb")
    bt_entries = set(pd.read_csv(MANIFESTS / "bt_manifest.csv", dtype=str).skempi_pdb)
    rows = skempi.single_alanine_rows(table)
    entries = list(dict.fromkeys(rows["#Pdb"]))
    mutations, duplicates = skempi.reconcile(rows[~rows.censored])
    censored = skempi.censored_only(rows, mutations)

    complexes, residue_records = [], []
    for entry in entries:
        code, P, Q = split_entry(entry)
        first = table[table["#Pdb"] == entry].iloc[0]
        info = {
            "entry": entry,
            "pdb": code,
            "protein_1": first["Protein 1"],
            "protein_2": first["Protein 2"],
            "pair": pair_key(first["Protein 1"], first["Protein 2"]),
            "bt_overlap": entry in bt_entries,
            "n_single_ala_rows": int((rows["#Pdb"] == entry).sum()),
            "n_censored_only": int((censored["#Pdb"] == entry).sum()),
        }
        own = mutations[mutations.skempi_pdb == entry]
        info["n_mutations_exact"] = len(own)
        meta = metadata.loc[code] if code in metadata.index else None
        info["method"] = None if meta is None else meta.method
        info["resolution"] = None if meta is None else meta.resolution
        reason = None
        if meta is None or meta.status != "CURRENT":
            reason = "ii: entry not current in PDB"
        elif meta.method != "X-RAY DIFFRACTION":
            reason = f"ii: not X-ray ({meta.method})"
        elif not (meta.resolution <= MAX_RESOLUTION):
            reason = f"ii: resolution {meta.resolution} > {MAX_RESOLUTION} A"
        residues = None
        if reason is None:
            try:
                st = load_structure(structure_path(code))
                assembly = assembly_without_symmetry(st, P + Q)
                info["assembly"] = assembly
                if assembly is None:
                    reason = "ii: partners not in one biological assembly without symmetry"
                else:
                    residues, _ = si.analyse_pair(st, P, Q)
                    residues = residues.set_index(["chain", "resnum"])
            except Exception as err:
                reason = f"ii: structure could not be processed ({err})"
        if reason is None:
            mapped = skempi.map_mutations(own, residues, {c: c for c in P + Q})
            for r in mapped:
                r["entry"] = entry
                if r["status"] == "ok" and r["jt_region"] != "interface":
                    r["status"] = "not_interface"
                elif r["status"] == "ok":
                    r["status"] = "scored"
            residue_records += mapped
            statuses = pd.Series([r["status"] for r in mapped], dtype=str)
            info.update(
                {
                    f"n_{s}": int((statuses == s).sum())
                    for s in ["scored", "not_interface", "buried_lt10", *sorted(MAPPING_FAILURES)]
                }
            )
            info["n_mapping_failures"] = int(statuses.isin(MAPPING_FAILURES).sum())
            n_mapped = len(statuses) - info["n_mapping_failures"]
            if len(own) == 0:
                reason = "iv: 0 scored interface residues (every single-Ala affinity is censored)"
            elif n_mapped == 0:
                reason = "iii: no mutation maps unambiguously"
            elif info["n_scored"] < MIN_SCORED_INTERFACE:
                reason = f"iv: {info['n_scored']} scored interface residues (< {MIN_SCORED_INTERFACE})"
        info["included"] = reason is None
        info["exclusion_reason"] = reason or ""
        complexes.append(info)

    complexes = pd.DataFrame(complexes)
    residues = pd.DataFrame(residue_records)
    residues = residues.merge(
        complexes[["entry", "included", "pdb", "pair", "bt_overlap", "resolution"]], on="entry"
    )
    return complexes, residues, duplicates, censored


def selection_counts(complexes, residues):
    """Complexes, exact-ddG mutations and scored residues remaining after each criterion.

    Scored residues are only defined once a structure has been processed (after ii).
    """
    criterion = complexes.exclusion_reason.str.split(":").str[0]
    reason = complexes.exclusion_reason
    steps = [
        ("(i) >= 1 single-Ala substitution in SKEMPI 2.0", np.ones(len(complexes), bool), False),
        (
            "(ii) current X-ray entry, resolution <= 3.0 A",
            ~reason.str.match(r"ii: (entry not current|not X-ray|resolution)"),
            False,
        ),
        ("(ii) partners in one biological assembly", criterion != "ii", True),
        ("(iii) >= 1 unambiguously mapped mutation", ~criterion.isin(["ii", "iii"]), True),
        ("(iv) >= 5 scored interface residues", complexes.included.to_numpy(), True),
    ]
    out = []
    for label, mask, structural in steps:
        kept = complexes[np.asarray(mask)]
        scored = (
            int(((residues.status == "scored") & residues.entry.isin(kept.entry)).sum())
            if structural
            else np.nan
        )
        out.append(
            {
                "step": label,
                "complexes": len(kept),
                "exact_ddg_mutations": int(kept.n_mutations_exact.sum()),
                "scored_interface_residues": scored,
            }
        )
    return pd.DataFrame(out)


def run():
    OUT_MODERN.mkdir(parents=True, exist_ok=True)
    complexes, residues, duplicates, censored = build()
    complexes.to_csv(OUT_MODERN / "modern_complexes.csv", index=False)
    residues.to_csv(OUT_MODERN / "modern_mutations.csv", index=False)
    duplicates.to_csv(OUT_MODERN / "modern_duplicates.csv", index=False)
    censored[["#Pdb", "Mutation(s)_PDB", "Affinity_mut (M)", "Affinity_wt (M)", "Reference"]].to_csv(
        OUT_MODERN / "modern_censored_mutations.csv", index=False
    )
    complexes.loc[
        ~complexes.included, ["entry", "protein_1", "protein_2", "method", "resolution", "exclusion_reason"]
    ].to_csv(OUT_MODERN / "modern_excluded_complexes.csv", index=False)
    counts = selection_counts(complexes, residues)
    counts.to_csv(OUT_MODERN / "modern_selection_counts.csv", index=False)
    return complexes, residues, counts
