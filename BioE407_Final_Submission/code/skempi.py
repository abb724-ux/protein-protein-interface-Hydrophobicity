"""SKEMPI 2.0 parsing, ddG calculation, duplicate reconciliation and mutation mapping."""

import re

import gemmi
import numpy as np
import pandas as pd
from Bio import Align

R_KCAL = 1.987204e-3  # kcal mol^-1 K^-1
HOT_SPOT = 2.0  # kcal/mol, hot spot if ddG >= 2
MIN_SIDE_SEP = 10.0  # A^2, B&T: side chains less exposed than this in the monomer are excluded
INCONSISTENT_RANGE = 1.0  # kcal/mol, twice B&T's quoted +/-0.5 measurement error

MUTATION = re.compile(r"^([A-Z])([A-Za-z0-9])(-?\d+)([A-Za-z]?)([A-Z])$")
NUMERIC = r"^[0-9.Ee+-]+$"
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def load(path):
    return pd.read_csv(path, sep=";", dtype=str)


def parse_temperature(value):
    """'298' or '298(assumed)' -> (298.0, assumed flag)."""
    if not isinstance(value, str) or not value.strip():
        return np.nan, True
    m = re.match(r"^\s*(\d+(?:\.\d+)?)", value)
    return (float(m.group(1)) if m else np.nan), ("assumed" in value)


def is_single_alanine(mutations):
    return (~mutations.str.contains(",")) & (mutations.str[-1] == "A") & (mutations.str[0] != "A")


def single_alanine_rows(skempi, entries=None):
    """Single substitutions to Ala with ddG = RT ln(Kd_mut / Kd_wt).

    Rows whose affinities are not plain numbers ('n.b', '>x', '<x') are censored and get no ddG.
    """
    rows = skempi if entries is None else skempi[skempi["#Pdb"].isin(entries)]
    rows = rows[is_single_alanine(rows["Mutation(s)_PDB"])].copy()
    temps = rows["Temperature"].apply(parse_temperature)
    rows["T"] = [t[0] for t in temps]
    rows["T_assumed"] = [t[1] for t in temps]
    exact = rows["Affinity_mut (M)"].str.match(NUMERIC, na=False) & rows["Affinity_wt (M)"].str.match(
        NUMERIC, na=False
    )
    rows["censored"] = ~exact
    kd_mut = pd.to_numeric(rows["Affinity_mut_parsed"], errors="coerce")
    kd_wt = pd.to_numeric(rows["Affinity_wt_parsed"], errors="coerce")
    rows["ddg"] = np.where(exact, R_KCAL * rows["T"] * np.log(kd_mut / kd_wt), np.nan)
    return rows


def reconcile(rows):
    """One ddG per (entry, mutation).

    Rule: drop identical re-entries (same Kd_mut, Kd_wt, T); keep 298 K measurements
    if any; keep stated over assumed temperatures; take the median of the remainder and
    flag the mutation when the remaining range exceeds INCONSISTENT_RANGE.
    Returns (mutations, log of mutations that had more than one row).
    """
    out, log = [], []
    for (entry, mutation), g in rows.groupby(["#Pdb", "Mutation(s)_PDB"], sort=False):
        n_raw = len(g)
        g = g.drop_duplicates(["Affinity_mut (M)", "Affinity_wt (M)", "T"])
        n_dedup = len(g)
        if (g["T"] == 298).any():
            g = g[g["T"] == 298]
        if (~g["T_assumed"]).any():
            g = g[~g["T_assumed"]]
        ddg = g["ddg"].median()
        spread = g["ddg"].max() - g["ddg"].min()
        out.append(
            {
                "skempi_pdb": entry,
                "mutation": mutation,
                "ddg": ddg,
                "n_rows_raw": n_raw,
                "n_after_dedup": n_dedup,
                "n_used": len(g),
                "ddg_range": spread,
                "inconsistent": bool(len(g) > 1 and spread > INCONSISTENT_RANGE),
                "references": "|".join(sorted(set(g["Reference"].astype(str)))),
                "methods": "|".join(sorted(set(g["Method"].astype(str)))),
                "temperature": "|".join(sorted(set(g["Temperature"].astype(str)))),
            }
        )
        if n_raw > 1:
            log.append(
                {
                    "skempi_pdb": entry,
                    "mutation": mutation,
                    "n_raw": n_raw,
                    "n_after_dedup": n_dedup,
                    "n_used": len(g),
                    "ddg_values_used": ";".join(f"{x:.2f}" for x in g["ddg"]),
                    "ddg_median": ddg,
                    "range": spread,
                }
            )
    return pd.DataFrame(out), pd.DataFrame(log)


def censored_only(rows, mutations):
    """Censored rows of mutations that have no exact measurement at all."""
    censored = rows[rows.censored]
    known = set(zip(mutations.skempi_pdb, mutations.mutation))
    keep = [(e, m) not in known for e, m in zip(censored["#Pdb"], censored["Mutation(s)_PDB"])]
    return censored[keep].drop_duplicates(["#Pdb", "Mutation(s)_PDB"])


def parse_mutation(text):
    """'KA27A' -> ('K', 'A', '27', 'A').

    SKEMPI writes insertion codes in lower case ('DA60aA'); PDB insertion codes are
    upper case, so the code is upper-cased to form the structure residue key ('60A').
    """
    m = MUTATION.match(text)
    if not m:
        return None
    wild_type, chain, number, icode, mutant = m.groups()
    return wild_type, chain, f"{number}{icode.upper()}", mutant


def one_letter(resname):
    info = gemmi.find_tabulated_residue(resname)
    return info.one_letter_code.upper() if info else "X"


def chain_sequence(st, chain):
    """[(residue key, one-letter code)] for the polymer of a chain."""
    return [(f"{r.seqid.num}{r.seqid.icode.strip()}", one_letter(r.name)) for r in st[0][chain].get_polymer()]


def _standard_letters(sequence):
    """Non-standard residue letters become 'A' so the alignment alphabet is valid."""
    return "".join(c if c in AMINO_ACIDS else "A" for c in sequence)


def alignment_map(source, target):
    """Residue-key map source -> target from a global BLOSUM62 alignment.

    Returns (map, identity over aligned positions / shorter sequence length).
    """
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    s1 = _standard_letters("".join(x[1] for x in source))
    s2 = _standard_letters("".join(x[1] for x in target))
    alignment = aligner.align(s1, s2)[0]
    mapping, identical = {}, 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        for i, j in zip(range(a0, a1), range(b0, b1)):
            mapping[source[i][0]] = target[j][0]
            identical += source[i][1] == target[j][1]
    return mapping, identical / max(1, min(len(s1), len(s2)))


def map_mutations(mutations, residues, chain_map, numbering=None):
    """Attach structure data to reconciled mutations of one complex.

    mutations: reconcile() rows for one SKEMPI entry.
    residues: sasa_interface.analyse_pair table indexed by (chain, resnum).
    chain_map: SKEMPI chain -> structure chain.
    numbering: optional {SKEMPI chain: {SKEMPI resnum: structure resnum}} for cross-PDB maps.
    Every mutation receives a status; 'ok' and 'buried_lt10' are mapped.
    """
    out = []
    for m in mutations.itertuples():
        row = {
            "skempi_pdb": m.skempi_pdb,
            "mutation": m.mutation,
            "ddg": m.ddg,
            "inconsistent": m.inconsistent,
            "n_used": m.n_used,
            "references": m.references,
        }
        parsed = parse_mutation(m.mutation)
        if parsed is None:
            out.append({**row, "status": "unparseable_mutation"})
            continue
        wild_type, src_chain, number, _ = parsed
        if src_chain not in chain_map:
            out.append({**row, "status": "chain_not_in_complex", "detail": src_chain})
            continue
        chain = chain_map[src_chain]
        resnum = number if numbering is None else numbering[src_chain].get(number)
        if resnum is None:
            out.append({**row, "status": "not_aligned_to_structure", "detail": f"{src_chain}{number}"})
            continue
        if (chain, resnum) not in residues.index:
            out.append({**row, "status": "residue_not_in_structure", "detail": f"{chain}{resnum}"})
            continue
        r = residues.loc[(chain, resnum)]
        if one_letter(r.resname) != wild_type:
            out.append(
                {
                    **row,
                    "status": "wildtype_mismatch",
                    "detail": f"SKEMPI {wild_type} vs {r.resname} at {chain}{resnum}",
                }
            )
            continue
        row.update(
            {
                "chain": chain,
                "resnum": resnum,
                "resname": r.resname,
                "partner": r.partner,
                "side_sep": r.asa_side_sep,
                "side_cx": r.asa_side_cx,
                "d_side": r.d_asa_side,
                "d_asa_residue": r.d_asa,
                "jt_region": r.region,
                "min_dist_partner": r.min_dist_partner,
            }
        )
        row["status"] = "ok" if r.asa_side_sep >= MIN_SIDE_SEP else "buried_lt10"
        out.append(row)
    return out
