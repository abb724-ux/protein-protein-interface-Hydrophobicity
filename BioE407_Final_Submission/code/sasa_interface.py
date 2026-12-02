"""Three-state solvent accessible surface area and Jones & Thornton residue regions.

SASA: FreeSASA Lee & Richards, probe 1.4 A, 20 slices per atom, ProtOr radii
(Tsai et al. 1999). Atoms unknown to the classifier receive an element radius.
Relative ASA uses FreeSASA's ProtOr Ala-X-Ala reference areas.

Regions (J&T 1996): interface if ASA(separated) - ASA(complex) > 1 A^2;
otherwise interior if relative ASA in the separated component <= 5 %, else exterior.
Side chain = all atoms other than N, CA, C, O, OXT (B&T 1998: atoms beyond CA).
"""

import string

import freesasa
import gemmi
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

PROBE_RADIUS = 1.4
N_SLICES = 20
INTERFACE_CUTOFF = 1.0
INTERIOR_CUTOFF = 5.0

STANDARD_AA = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}
ELEMENT_RADIUS = {"C": 1.88, "N": 1.64, "O": 1.42, "S": 1.77, "SE": 1.90}
DEFAULT_RADIUS = 1.80

_CLASSIFIER = freesasa.Classifier()
# Radii are assigned explicitly (atom_radius), so FreeSASA's warnings about atoms its
# classifier does not recognise (e.g. modified residues HIC, PCA) do not apply.
freesasa.setVerbosity(freesasa.nowarnings)


def sasa_parameters(algorithm="LeeRichards", n_slices=N_SLICES, n_points=None):
    if algorithm == "ShrakeRupley":
        return freesasa.Parameters(
            {"algorithm": freesasa.ShrakeRupley, "probe-radius": PROBE_RADIUS, "n-points": n_points or 1000}
        )
    return freesasa.Parameters(
        {"algorithm": freesasa.LeeRichards, "probe-radius": PROBE_RADIUS, "n-slices": n_slices}
    )


DEFAULT_PARAMETERS = sasa_parameters()


def atom_records(st, chains):
    """Heavy atoms of the amino-acid polymer residues of the given chains."""
    model = st[0]
    present = [ch.name for ch in model]
    missing = [c for c in chains if c not in present]
    if missing:
        raise ValueError(f"chains {missing} not in structure (have {present})")
    records = []
    for chain_name in chains:
        polymer = model[chain_name].get_polymer()
        if len(polymer) == 0:
            raise ValueError(f"chain {chain_name} has no polymer residues")
        for res in polymer:
            info = gemmi.find_tabulated_residue(res.name)
            if not info or not info.is_amino_acid():
                continue
            resnum = f"{res.seqid.num}{res.seqid.icode.strip()}"
            for atom in res:
                records.append(
                    {
                        "chain": chain_name,
                        "resnum": resnum,
                        "resname": res.name,
                        "atom": atom.name,
                        "element": atom.element.name.upper(),
                        "x": atom.pos.x,
                        "y": atom.pos.y,
                        "z": atom.pos.z,
                    }
                )
    return records


def atom_radius(resname, atom, element):
    """ProtOr radius; element radius for atoms unknown to the classifier.

    Returns (radius, used_fallback).
    """
    r = _CLASSIFIER.radius(resname, atom)
    if r > 0:
        return r, False
    return ELEMENT_RADIUS.get(element, DEFAULT_RADIUS), True


def assign_radii(records):
    n_fallback = 0
    for a in records:
        a["radius"], fallback = atom_radius(a["resname"], a["atom"], a["element"])
        n_fallback += fallback
    return n_fallback


def chain_labels(chains):
    """FreeSASA accepts one-character chain labels; map arbitrary chain names onto them."""
    if len(chains) > len(string.ascii_letters):
        raise ValueError("too many chains")
    return {c: string.ascii_letters[i] for i, c in enumerate(chains)}


def residue_sasa(records, labels, parameters=None):
    """Run FreeSASA on atom records (radii already assigned).

    Returns (residue table, total area, per-atom areas).
    """
    s = freesasa.Structure()
    for a in records:
        name = a["atom"] if len(a["atom"]) == 4 else " " + a["atom"].ljust(3)
        s.addAtom(
            name, a["resname"].ljust(3)[:3], a["resnum"].rjust(5), labels[a["chain"]], a["x"], a["y"], a["z"]
        )
    for i, a in enumerate(records):
        s.setRadius(i, a["radius"])
    result = freesasa.calc(s, parameters or DEFAULT_PARAMETERS)
    inverse = {v: k for k, v in labels.items()}
    rows = []
    for label, residues in result.residueAreas().items():
        for resnum, area in residues.items():
            rows.append(
                {
                    "chain": inverse[label],
                    "resnum": resnum,
                    "asa": area.total,
                    "asa_side": area.sideChain,
                    "asa_main": area.mainChain,
                    "rel": area.relativeTotal * 100 if area.hasRelativeAreas else np.nan,
                }
            )
    atom_area = np.array([result.atomArea(i) for i in range(len(records))])
    return pd.DataFrame(rows), result.totalArea(), atom_area


def analyse_pair(st, P, Q, parameters=None):
    """Per-residue SASA of partners P and Q (chain lists) in complex and separated states.

    Returns (residue table, summary dict).
    """
    P, Q = list(P), list(Q)
    if set(P) & set(Q):
        raise ValueError("P and Q overlap")
    records = atom_records(st, P + Q)
    labels = chain_labels(P + Q)
    n_fallback = assign_radii(records)

    keys = pd.DataFrame(records)[["chain", "resnum", "resname"]].drop_duplicates()
    duplicated = keys.duplicated(["chain", "resnum"])
    if duplicated.any():
        raise ValueError(f"duplicate residue keys: {keys[duplicated].head().to_dict('records')}")

    complex_res, area_pq, _ = residue_sasa(records, labels, parameters)
    sep_p, area_p, _ = residue_sasa([a for a in records if a["chain"] in P], labels, parameters)
    sep_q, area_q, _ = residue_sasa([a for a in records if a["chain"] in Q], labels, parameters)
    separated = pd.concat([sep_p, sep_q], ignore_index=True)

    t = keys.merge(separated, on=["chain", "resnum"], how="left", validate="1:1")
    t = t.merge(
        complex_res[["chain", "resnum", "asa", "asa_side"]].rename(
            columns={"asa": "asa_cx", "asa_side": "asa_side_cx"}
        ),
        on=["chain", "resnum"],
        how="left",
        validate="1:1",
    )
    t = t.rename(columns={"asa": "asa_sep", "asa_side": "asa_side_sep", "rel": "rel_sep"})
    if t[["asa_sep", "asa_cx"]].isna().any().any():
        raise ValueError("residue missing from a SASA state")
    t["partner"] = np.where(t["chain"].isin(P), "P", "Q")
    t["d_asa"] = t["asa_sep"] - t["asa_cx"]
    t["d_asa_side"] = t["asa_side_sep"] - t["asa_side_cx"]
    t["standard"] = t["resname"].isin(STANDARD_AA)

    region = np.where(
        t["d_asa"] > INTERFACE_CUTOFF,
        "interface",
        np.where(t["rel_sep"] <= INTERIOR_CUTOFF, "interior", "exterior"),
    )
    region = np.where(t["rel_sep"].isna() & (t["d_asa"] <= INTERFACE_CUTOFF), "unclassified", region)
    t["region"] = region
    t["min_dist_partner"] = min_partner_distance(records, P, t)

    buried_total = area_p + area_q - area_pq
    summary = {
        "n_atoms": len(records),
        "n_radius_fallback": int(n_fallback),
        "n_residues": len(t),
        "n_nonstandard": int((~t["standard"]).sum()),
        "A_PQ": area_pq,
        "A_P": area_p,
        "A_Q": area_q,
        "buried_total": buried_total,
        "buried_half": buried_total / 2,
        "buried_P": t.loc[t.partner == "P", "d_asa"].sum(),
        "buried_Q": t.loc[t.partner == "Q", "d_asa"].sum(),
        "min_residue_d_asa": t["d_asa"].min(),
        "n_interface_P": int(((t.partner == "P") & (t.region == "interface")).sum()),
        "n_interface_Q": int(((t.partner == "Q") & (t.region == "interface")).sum()),
    }
    return t, summary


def min_partner_distance(records, P, table):
    """Minimum heavy-atom distance from each residue to the opposite partner."""
    xyz = np.array([[a["x"], a["y"], a["z"]] for a in records])
    in_p = np.array([a["chain"] in P for a in records])
    tree_p, tree_q = cKDTree(xyz[in_p]), cKDTree(xyz[~in_p])
    d = np.where(in_p, tree_q.query(xyz)[0], tree_p.query(xyz)[0])
    per_atom = pd.DataFrame(
        {"chain": [a["chain"] for a in records], "resnum": [a["resnum"] for a in records], "d": d}
    )
    per_residue = per_atom.groupby(["chain", "resnum"])["d"].min()
    return [per_residue[(c, r)] for c, r in zip(table["chain"], table["resnum"])]


def contact_atoms(st, chains_a, chains_b, cutoff=4.0):
    """Number of heavy-atom pairs closer than `cutoff` between two chain sets."""
    xa = np.array([[a["x"], a["y"], a["z"]] for a in atom_records(st, chains_a)])
    xb = np.array([[a["x"], a["y"], a["z"]] for a in atom_records(st, chains_b)])
    return int(cKDTree(xa).count_neighbors(cKDTree(xb), cutoff))
