"""Project-relative locations of input data and outputs."""

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
STRUCTURES = DATA / "structures"
SKEMPI_CSV = DATA / "skempi" / "skempi_v2.csv"
MANIFESTS = DATA / "manifests"
METADATA = DATA / "metadata"
RCSB_ENTRIES = METADATA / "rcsb_entries.csv"

OUTPUTS = ROOT / "outputs"
OUT_JT = OUTPUTS / "01_jones_thornton"
OUT_BT = OUTPUTS / "02_bogan_thorn"
OUT_CT = OUTPUTS / "03_cistrans_validation"
OUT_MODERN = OUTPUTS / "04_modern_extension"
OUT_AUDIT = OUTPUTS / "05_audit"
FIGURES = OUTPUTS / "figures"

ALL_OUTPUT_DIRS = [OUT_JT, OUT_BT, OUT_CT, OUT_MODERN, OUT_AUDIT, FIGURES]
