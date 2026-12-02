"""Locating and cleaning PDB structures stored under data/structures/."""

import gemmi

from paths import STRUCTURES


def structure_path(code, assembly=None):
    """Path of a cached mmCIF file (asymmetric unit, or biological assembly N)."""
    code = code.lower()
    name = f"{code}.cif.gz" if assembly is None else f"{code}-assembly{assembly}.cif.gz"
    path = STRUCTURES / name
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing; data/ is incomplete (rebuild with code/prepare_data.py)")
    return path


def load_structure(path, model_index=0):
    """Read a structure and apply the fixed cleaning policy.

    First model only; hydrogens, waters and non-polymer ligands removed; first
    alternate conformer kept.
    """
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    for i in range(len(st) - 1, -1, -1):
        if i != model_index:
            del st[i]
    st.remove_hydrogens()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    st.remove_empty_chains()
    return st


def read_raw(path):
    """Unmodified structure (all models, assemblies metadata intact)."""
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    return st
