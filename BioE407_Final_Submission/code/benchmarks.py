"""Values printed in the source papers. Used only for side-by-side comparison;
no computed quantity is read from this module."""

# Jones & Thornton (1996) PNAS 93:13, Table 2. dasa = dASA per subunit (A^2);
# interior / interface / exterior = mean Janin hydrophobicity (kcal/mol).
JT_TABLE2 = {
    "homodimer": dict(n=32, dasa=1685.03, interior=0.26, interface=0.12, exterior=-0.27),
    "all_heterocomplexes": dict(n=27, dasa=983.06, interior=0.26, interface=-0.14, exterior=-0.23),
    "enzyme_inhibitor": dict(n=10, dasa=785.10, interior=0.25, interface=-0.03, exterior=-0.21),
    "antibody_protein": dict(n=6, dasa=777.42, interior=0.28, interface=-0.22, exterior=-0.24),
    "other_nonobligate": dict(n=7, dasa=848.67, interior=0.29, interface=-0.26, exterior=-0.27),
    "other_permanent": dict(n=4, dasa=2021.59, interior=0.19, interface=-0.05, exterior=-0.19),
}

# Janin, Miller & Chothia (1988) Table 6, column A_i: amino-acid composition of oligomer
# subunit interfaces as % of interface area (23 oligomers). Independent check of the
# sign of homodimer interface hydrophobicity.
JANIN_INTERFACE_AREA_PCT = {
    "ALA": 4.1,
    "ARG": 9.9,
    "ASN": 4.6,
    "ASP": 4.8,
    "CYS": 0.8,
    "GLN": 3.5,
    "GLU": 4.1,
    "GLY": 4.2,
    "HIS": 4.5,
    "ILE": 4.6,
    "LEU": 10.5,
    "LYS": 5.4,
    "MET": 3.9,
    "PHE": 6.0,
    "PRO": 5.3,
    "SER": 4.1,
    "THR": 4.7,
    "TRP": 2.4,
    "TYR": 5.4,
    "VAL": 7.3,
}

# Bogan & Thorn (1998) J. Mol. Biol. 280:1.
BT_PEARSON_R = 0.44  # side-chain dASA vs ddG, Figure 1 (402 residues with dimer structures)
BT_N_DIMER_RESIDUES = 402
BT_HOT_SPOT_THRESHOLD = 2.0  # kcal/mol, ">= 2"
BT_EXPOSED_CUTOFF = 80.0  # A^2; no hot spot above this complexed SASA (Figure 3 legend)
BT_HOT_SPOT_BURIAL = 0.70  # hot spots ">70% burial on average" (text)

# Table 2: residue type -> (n in database, n with ddG >= 2, printed enrichment)
BT_TABLE2 = {
    "ARG": (218, 29, 2.47),
    "ASN": (99, 5, 0.93),
    "ASP": (177, 16, 1.67),
    "CYS": (3, 0, 0.0),
    "GLN": (160, 5, 0.58),
    "GLU": (220, 8, 0.68),
    "GLY": (28, 1, 0.45),
    "HIS": (50, 4, 1.49),
    "ILE": (104, 10, 1.79),
    "LEU": (242, 2, 0.01),
    "LYS": (143, 9, 1.17),
    "MET": (69, 2, 0.54),
    "PHE": (166, 5, 0.56),
    "PRO": (89, 6, 1.25),
    "SER": (178, 2, 0.21),
    "THR": (131, 2, 0.28),
    "TRP": (19, 4, 3.91),
    "TYR": (122, 15, 2.29),
    "VAL": (107, 0, 0.0),
}

# Alanine shaves of the hGH receptor site-1 hot spot (E44 W104 P106 E127 D164) in 3HHR:
# shave name -> (receptor residues truncated at CB, published increase in hot-spot SASA, A^2)
BT_SHAVES = {
    "B+C+D": ("98 102 120 121 166 167 171", 4.2),
    "A'": ("72 73 74 75 76 80", 3.3),
    "E'": ("216 217 218", 0.0),
}
BT_SHAVE_HOT_SPOT = ["44", "104", "106", "127", "164"]
