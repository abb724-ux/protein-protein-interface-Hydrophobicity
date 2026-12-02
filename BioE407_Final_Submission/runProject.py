"""Run the complete BIOE 407 reproduction: python runProject.py (no arguments).

Execution order (all modules are in code/; all inputs are read from data/; every
output is written to outputs/, which may start empty):

  1. code/jt_analysis.py       Jones & Thornton (1996) reproduction.
     Validates the SASA module on barnase-barstar (data/structures/1brs), then computes
     three-state SASA (complex, partner P alone, partner Q alone) for the 59 complexes in
     data/manifests/jt_manifest.csv, classifies residues as interface / interior / exterior,
     averages Janin hydrophobicity per region and complex class, and compares with J&T
     Table 2 (code/benchmarks.py). Figures 1-4.
  2. code/bt_analysis.py       Bogan & Thorn (1998) reanalysis with SKEMPI 2.0 energetics.
     Reads data/skempi/skempi_v2.csv, keeps single substitutions to Ala for the ten B&T
     Table 1A complexes (data/manifests/bt_manifest.csv), computes ddG = RT ln(Kd_mut/Kd_wt),
     reconciles duplicate measurements, maps each mutation onto the structure and joins it
     to side-chain SASA. Correlations, hot-spot exposure and enrichment. Figures 5-6.
  3. code/cistrans_analysis.py Cis/trans decomposition on the B&T validation residues.
     Validates the CB-truncation routine against B&T's published alanine shaves, then
     computes O_trans and O_cis at 5, 6, 8 and 10 A and compares hot spots (ddG >= 2)
     with other interface residues. Figures 7-8.
  4. code/modern_analysis.py   Modern PDB-SKEMPI 2.0 extension.
     Selects complexes with the four proposal criteria (code/modern_dataset.py; PDB
     metadata from data/metadata/rcsb_entries.csv), repeats the B&T burial analysis and
     the cis/trans decomposition, and compares with stage 3. Figures 9-13.
  5. code/audit.py             Independent consistency and correctness checks of stages 1-4.

Bootstrap confidence intervals use fixed seeds (code/bt_analysis.py, code/cistrans_analysis.py),
so repeated runs give identical numbers. data/ is complete; code/prepare_data.py (network
access) is needed only to rebuild it and is not run here.
"""

import hashlib
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "code"))

import audit  # noqa: E402
import bt_analysis  # noqa: E402
import cistrans_analysis  # noqa: E402
import jt_analysis  # noqa: E402
import modern_analysis  # noqa: E402
from paths import ALL_OUTPUT_DIRS, OUTPUTS  # noqa: E402

STAGES = [
    ("1 Jones & Thornton reproduction", jt_analysis.run),
    ("2 Bogan & Thorn SKEMPI reanalysis", bt_analysis.run),
    ("3 Cis/trans analysis, B&T validation set", cistrans_analysis.run),
    ("4 Modern PDB-SKEMPI extension", modern_analysis.run),
    ("5 Audit", audit.run),
]


def write_manifest():
    """outputs/output_manifest.csv: every generated file with its size and SHA-256."""
    lines = ["path,bytes,sha256"]
    for path in sorted(p for p in OUTPUTS.rglob("*") if p.is_file() and p.name != "output_manifest.csv"):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        lines.append(f"{path.relative_to(OUTPUTS).as_posix()},{path.stat().st_size},{digest}")
    (OUTPUTS / "output_manifest.csv").write_text("\n".join(lines) + "\n")
    return len(lines) - 1


def main():
    for d in ALL_OUTPUT_DIRS:
        d.mkdir(parents=True, exist_ok=True)
    log = []
    start = time.time()
    for name, stage in STAGES:
        t0 = time.time()
        print(f"[stage {name}] running", flush=True)
        try:
            stage()
        except Exception:
            message = f"[stage {name}] FAILED after {time.time() - t0:.0f} s\n{traceback.format_exc()}"
            print(message, file=sys.stderr)
            log.append(message)
            (OUTPUTS / "run_log.txt").write_text("\n".join(log) + "\n")
            return 1
        line = f"[stage {name}] completed in {time.time() - t0:.0f} s"
        print(line, flush=True)
        log.append(line)
    n_files = write_manifest()
    log.append(
        f"all stages completed in {time.time() - start:.0f} s; {n_files} output files listed in outputs/output_manifest.csv"
    )
    log.append((OUTPUTS / "05_audit" / "audit_report.txt").read_text())
    (OUTPUTS / "run_log.txt").write_text("\n".join(log) + "\n")
    print(log[-2])
    return 0


if __name__ == "__main__":
    sys.exit(main())
