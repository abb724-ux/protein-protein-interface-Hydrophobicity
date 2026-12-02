"""Janin, Miller & Chothia (1988) J. Mol. Biol. 204:155, Table 3: surface-to-interior
transfer free energies dG_t (kcal/mol); positive = residue prefers the interior.

JANIN_O: oligomer column (used by this project). JANIN_M: monomer column (sensitivity).
COMPOSITION_O: oligomer molar composition (%) as (surface, interior), from the same
table; used only to cross-check the transcribed dG_t values (dG_t ~ RT ln(f_int/f_surf)).
"""

JANIN_O = {
    "ALA": 0.16,
    "ARG": -0.63,
    "ASN": -0.51,
    "ASP": -0.61,
    "CYS": 0.59,
    "GLN": -0.71,
    "GLU": -1.00,
    "GLY": 0.04,
    "HIS": -0.20,
    "ILE": 0.67,
    "LEU": 0.63,
    "LYS": -1.42,
    "MET": 0.40,
    "PHE": 0.60,
    "PRO": -0.58,
    "SER": -0.15,
    "THR": -0.19,
    "TRP": 0.28,
    "TYR": 0.20,
    "VAL": 0.58,
}
JANIN_M = {
    "ALA": 0.20,
    "ARG": -1.34,
    "ASN": -0.69,
    "ASP": -0.72,
    "CYS": 0.67,
    "GLN": -0.74,
    "GLU": -1.09,
    "GLY": 0.06,
    "HIS": 0.04,
    "ILE": 0.74,
    "LEU": 0.65,
    "LYS": -2.00,
    "MET": 0.71,
    "PHE": 0.67,
    "PRO": -0.44,
    "SER": -0.34,
    "THR": -0.26,
    "TRP": 0.45,
    "TYR": -0.22,
    "VAL": 0.61,
}
COMPOSITION_O = {
    "ALA": (8.1, 10.6),
    "ARG": (6.0, 2.1),
    "ASN": (5.3, 2.3),
    "ASP": (7.2, 2.6),
    "CYS": (1.0, 2.6),
    "GLN": (4.3, 1.3),
    "GLU": (7.6, 1.4),
    "GLY": (7.9, 8.5),
    "HIS": (3.2, 2.3),
    "ILE": (3.1, 9.3),
    "LEU": (5.3, 15.3),
    "LYS": (8.8, 0.8),
    "MET": (1.6, 3.0),
    "PHE": (2.4, 6.5),
    "PRO": (6.0, 2.3),
    "SER": (7.1, 5.6),
    "THR": (6.1, 4.5),
    "TRP": (1.1, 1.7),
    "TYR": (2.9, 4.0),
    "VAL": (5.1, 13.3),
}
RT_298 = 0.593
