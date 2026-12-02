"""Cis/trans decomposition of side-chain solvent occlusion.

O_trans    = SASA_side(separated) - SASA_side(complex)            (B&T side-chain dASA)
O_cis      = SASA_side(separated, same-chain neighbours truncated at CB) - SASA_side(separated)
O_cis_norm = O_cis / SASA_side(separated, truncated)

Neighbour: a residue of the target's chain with any heavy atom closer than the cutoff to
any side-chain heavy atom of the target. Truncation keeps N, CA, C, O, OXT and CB
(alanine-style, as in B&T's alanine-shaving calculation); other chains of the target's
component are left intact. Because an atom can occlude the target only within
r_i + r_j + 2 * probe (about 6.6 A), O_cis cannot change for cutoffs beyond that range.
"""

import numpy as np
from scipy.spatial import cKDTree

import sasa_interface as si
from benchmarks import BT_SHAVE_HOT_SPOT, BT_SHAVES
from structures import load_structure, structure_path

CUTOFFS = [5.0, 6.0, 8.0, 10.0]
BACKBONE = {"N", "CA", "C", "O", "OXT"}
KEPT_ON_TRUNCATION = BACKBONE | {"CB"}


def component_records(st, chains):
    records = si.atom_records(st, chains)
    si.assign_radii(records)
    return records


def side_chain_sasa(records, labels):
    table, _, _ = si.residue_sasa(records, labels)
    return table.set_index(["chain", "resnum"])["asa_side"]


def same_chain_neighbours(records, target, cutoff):
    chain, resnum = target
    side = np.array(
        [
            [a["x"], a["y"], a["z"]]
            for a in records
            if a["chain"] == chain and a["resnum"] == resnum and a["atom"] not in BACKBONE
        ]
    )
    if len(side) == 0:
        return set()
    others = [a for a in records if a["chain"] == chain and a["resnum"] != resnum]
    distance = cKDTree(side).query(np.array([[a["x"], a["y"], a["z"]] for a in others]))[0]
    return {others[k]["resnum"] for k in np.where(distance < cutoff)[0]}


def truncate(records, chain, residues):
    """Remove side-chain atoms beyond CB from the given residues of one chain."""
    return [
        a
        for a in records
        if not (a["chain"] == chain and a["resnum"] in residues and a["atom"] not in KEPT_ON_TRUNCATION)
    ]


def decompose_targets(st, chains, targets, cutoffs=CUTOFFS):
    """O_cis at each cutoff for target residues (chain, resnum) of one component."""
    records = component_records(st, chains)
    labels = si.chain_labels(chains)
    separated = side_chain_sasa(records, labels)
    rows = []
    for target in targets:
        row = {"chain": target[0], "resnum": target[1], "side_sep_check": separated.loc[target]}
        for c in cutoffs:
            neighbours = same_chain_neighbours(records, target, c)
            kept = truncate(records, target[0], neighbours)
            truncated = side_chain_sasa(kept, labels).loc[target]
            o_cis = truncated - separated.loc[target]
            row[f"n_nb_{c:g}"] = len(neighbours)
            row[f"atoms_removed_{c:g}"] = len(records) - len(kept)
            row[f"side_trunc_{c:g}"] = truncated
            row[f"o_cis_{c:g}"] = o_cis
            row[f"o_cis_norm_{c:g}"] = o_cis / truncated if truncated > 0 else np.nan
        rows.append(row)
    return rows


def decompose_complex(job):
    """Worker: job = (structure code, {component name: chains}, [(component, chain, resnum)])."""
    code, components, targets = job
    st = load_structure(structure_path(code))
    out = []
    for name, chains in components.items():
        mine = [(c, r) for comp, c, r in targets if comp == name]
        if mine:
            out += decompose_targets(st, chains, mine)
    return code, out


def validate_shaves():
    """Truncation routine vs B&T's three hGH-receptor alanine shaves (3HHR site 1, in complex).

    Returns rows of (shave, computed increase, published increase, residues absent from 3HHR).
    """
    st = load_structure(structure_path("3hhr"))
    records = component_records(st, ["A", "B"])
    labels = si.chain_labels(["A", "B"])

    def hot_spot_area(recs):
        s = side_chain_sasa(recs, labels)
        return sum(s.loc[("B", r)] for r in BT_SHAVE_HOT_SPOT)

    baseline = hot_spot_area(records)
    present = {a["resnum"] for a in records if a["chain"] == "B"}
    rows = []
    for name, (residues, published) in BT_SHAVES.items():
        shaved = set(residues.split())
        increase = hot_spot_area(truncate(records, "B", shaved)) - baseline
        rows.append(
            {
                "shave": name,
                "computed": increase,
                "published": published,
                "baseline_hot_spot_sasa": baseline,
                "absent_from_structure": " ".join(sorted(shaved - present, key=int)),
            }
        )
    return rows
