BIOE 407 Structural Bioinformatics - Final Project
Hydrophobicity and solvent occlusion at protein-protein interfaces
Abhiram Babu

Reproduces:  Jones S, Thornton JM (1996) Principles of protein-protein interactions.
             PNAS 93:13-20                      (OriginalPaper.pdf)
Reanalyses:  Bogan AA, Thorn KS (1998) Anatomy of hot spots in protein interfaces.
             J Mol Biol 280:1-9
Extends:     both, with a cis/trans decomposition of hot-spot solvent occlusion on
             a modern PDB / SKEMPI 2.0 dataset.


======================================================================
1. QUICK START
======================================================================

From the repository root (the folder containing runProject.py, code/ and data/):

    python -m venv .venv
    source .venv/bin/activate          (Windows: .venv\Scripts\activate)
    pip install -r requirements.txt
    python runProject.py

or with conda:  conda env create -f environment.yml ; conda activate bioe407 ;
python runProject.py

runProject.py takes no arguments and needs no network access. It runs the whole
project in about 5.5 minutes on a 10-core laptop (about 10 CPU-minutes) and writes
everything to outputs/. outputs/ may be empty or missing beforehand; deleting its
contents and re-running regenerates every file. Progress is printed per stage:

    [stage 1 Jones & Thornton reproduction] completed in 10 s
    [stage 2 Bogan & Thorn SKEMPI reanalysis] completed in 21 s
    [stage 3 Cis/trans analysis, B&T validation set] completed in 106 s
    [stage 4 Modern PDB-SKEMPI extension] completed in 181 s
    [stage 5 Audit] completed in 5 s
    all stages completed in 323 s; 111 output files listed in outputs/output_manifest.csv

The exit code is 0 on success. If a stage fails, the traceback is printed and
saved in outputs/run_log.txt, and runProject.py exits with code 1.

Tested with Python 3.9.6 on macOS and the package versions pinned in
requirements.txt (freesasa 2.2.1, gemmi 0.7.5, biopython 1.85, numpy 2.0.2,
pandas 2.3.3, scipy 1.13.1, matplotlib 3.9.4).


======================================================================
2. SCIENTIFIC QUESTION
======================================================================

Jones & Thornton (J&T) analysed 59 protein complexes and found that interface
residues are intermediate in hydrophobicity between the protein interior and the
solvent-exposed exterior, and that homodimer interfaces are more hydrophobic than
heterocomplex interfaces (whose components must also be soluble as monomers).

Bogan & Thorn (B&T) moved from whole interfaces to single side chains. With alanine-
scanning data they showed that side-chain burial correlates only weakly with the
binding energy lost on mutation to Ala (r = 0.44), that energy is concentrated in
"hot spots" (ddG >= 2 kcal/mol) enriched in Trp, Tyr and Arg, and that hot spots
are always shielded from bulk solvent (the "O-ring" hypothesis).

Connection: both papers ask how burial and hydrophobicity relate to binding. J&T
answer it for whole interfaces and B&T for individual residues, and B&T's buried-
area calculation is the J&T interface calculation applied residue by residue.
The same SASA module therefore serves both.

Extension (cis/trans): B&T's Figure 3 legend notes that a side chain can be shielded
either by neighbours on its own chain or by the binding partner, but the two are
pooled. This project separates them:
    O_trans    = side-chain SASA lost when the partner binds (B&T's dASA)
    O_cis      = side-chain SASA gained when same-chain neighbours are truncated
                 at CB, with the partner removed
    O_cis_norm = O_cis / side-chain SASA after truncation
and asks whether hot spots differ from other interface residues in either
component. This is an association analysis, not a causal or predictive model.


======================================================================
3. REPOSITORY LAYOUT
======================================================================

runProject.py        main entry point (stage order documented in its header)
readme.txt           this file
OriginalPaper.pdf    Bogan & Thornton (1998)
OriginalPaper2.pdf.  Jones & Thornton (1996)
requirements.txt     pinned pip dependencies
environment.yml      conda environment (installs requirements.txt)
code/                all Python source (section 4)
data/                all input data (section 5)
outputs/             all generated results (section 7); starts empty

Authorship and LLM use. Per the course instructions, every piece of code used to
run the project is included in code/ and runProject.py. This code was generated
with the assistance of a large language model (Anthropic Claude, through Claude
Code), working from the project proposal and at the author's direction. The
scientific design (hypothesis, datasets, selection criteria, cis/trans definitions)
follows the author's proposal.


======================================================================
4. CODE (code/)
======================================================================

Each analysis module has a run() function that runProject.py calls in this order.
They read only from data/ (and from outputs of earlier stages) and write only to
outputs/.

Core library
  paths.py             project-relative locations of data/ and outputs/
  structures.py        finds data/structures/<code>.cif.gz; applies the cleaning
                       policy (first model, no H, no water or ligands, first altloc)
  sasa_interface.py    three-state SASA with FreeSASA (Lee & Richards, probe 1.4 A,
                       20 slices, ProtOr radii); per-residue total and side-chain ASA in
                       complex and separated states; J&T region assignment (interface
                       dASA > 1 A^2; otherwise interior if relative ASA <= 5 %)
  janin_scale.py       Janin et al. (1988) Table 3 dG_t, oligomer (used) and monomer
                       columns, plus the composition columns used to cross-check them
  skempi.py            SKEMPI parsing, ddG = RT ln(Kd_mut/Kd_wt), duplicate
                       reconciliation, mutation-to-structure mapping, sequence alignment
  cistrans.py          CB truncation, same-chain neighbour search, O_cis per residue,
                       validation against B&T's alanine shaves
  stats_utils.py       Cliff's delta; bootstrap CIs that resample whole complexes
  benchmarks.py        values printed in the papers (comparison only; nothing
                       computed is read from here)
  plot_style.py        shared figure style

Analysis stages
  jt_analysis.py       stage 1: 1BRS validation, J&T Table 2 on 59 examples, homodimer
                       discrepancy investigation, figures 1-4
  bt_analysis.py       stage 2: SKEMPI reanalysis of B&T Figures 1 and 3 and Table 2,
                       mapping sensitivity checks, figures 5-6
  cistrans_analysis.py stage 3: cis/trans on the B&T validation residues, statistics
                       and figure functions shared with stage 4, figures 7-8
  modern_dataset.py    stage 4a: applies the four selection criteria to SKEMPI 2.0
  modern_analysis.py   stage 4b: burial analysis and cis/trans on the modern set,
                       comparison with stage 3, figures 9-13
  audit.py             stage 5: independent checks of stages 1-4

Data preparation (not run by runProject.py)
  prepare_data.py      rebuilds data/ from RCSB and the SKEMPI website (network needed):
                       python code/prepare_data.py
                       It keeps existing files and only fills in missing ones.

Individual stages can be run from code/ for development, in order, e.g.
  cd code && python -c "import jt_analysis; jt_analysis.run()"
but runProject.py is the supported entry point.


======================================================================
5. DATA (data/)
======================================================================

data/structures/      252 mmCIF files (gzip) from RCSB, downloaded 2026-12-01:
                      asymmetric units, plus biological assembly 1 for the 13 J&T
                      homodimers that have one chain in the asymmetric unit
data/skempi/skempi_v2.csv
                      SKEMPI 2.0 (Jankauskaite et al. 2019, life.bsc.es/pid/skempi2),
                      7085 rows, sha256 76f8e60d09eaa4f05fb265063886859a86895c0b2fb225e31fe82928a883972d
data/manifests/jt_manifest.csv
                      the 59 J&T examples: J&T code, PDB entry used, class, chains of
                      partners P and Q, assembly, model, and the reason for every
                      substitution
data/manifests/bt_manifest.csv
                      the 10 B&T Table 1A complexes: structure, partner chains, the
                      SKEMPI entry holding their measurements, chain correspondence
data/metadata/rcsb_entries.csv
                      status, experimental method, resolution and title of every PDB
                      entry used (criterion ii is evaluated from this snapshot)

Three dataset layers
  Layer 1  J&T 59 examples (32 homodimers, 10 enzyme-inhibitor, 6 antibody-protein,
           11 other heterocomplexes; 3HHR contributes two receptor sites).
  Layer 2  B&T validation set: the 10 complexes of B&T Table 1A with dimer structures
           (1BRS, 2PTC, 1CBW, 1DVF, 1VFB, 3HFM, 3HHR site 1, 1FC2, 1DFJ, 1DAN), with
           ddG from SKEMPI 2.0.
  Layer 3  Modern set: SKEMPI 2.0 complexes meeting the four proposal criteria
           (74 complexes; section 6.4).

Differences from the original datasets, and why
  J&T layer (no example excluded; all 59 processed):
   - Six J&T entries are obsolete in today's PDB and were replaced by their RCSB
     superseding entry: 1SDH->3SDH, 2SSI->3SSI, 2WRP->2OZ9, 3GAP->1G6N, 1JEL->2JEL,
     2HFL->3HFL->1YQV. The originals cannot be downloaded.
   - Five codes are misprinted or misread in the J&T PDF text and were corrected by
     protein name and matching resolution: 3ied->3ICD, lach->1ACB, lmcc->1MEE,
     Igln->1GLA (1GLN is today an unrelated tRNA synthetase), 2pch->2PCB (2PCH is
     today an unrelated protein).
   - 13 homodimers were built from biological assembly 1; DNA (2OR1, 2RVE) and a
     peptide inhibitor (5HVP) were removed; multi-copy entries use the first
     contacting pair (2SOD O/Y, 2PCB A/B, 1LYA A/B, 6RLX A/B).
  B&T layer:
   - B&T's own mutation database (motorhead.ucsf.edu, later ASEdb) is offline, so
     ddG comes from SKEMPI 2.0. THIS IS A REANALYSIS WITH SUBSTITUTE ENERGETICS, NOT
     A REPRODUCTION OF B&T's 402-RESIDUE DATASET.
   - Angiogenin-RNase inhibitor and hGH-prolactin receptor are excluded because B&T
     used only monomer coordinates for them (no dASA can be computed).
   - SKEMPI stores three systems under other PDB entries (2FTL for 2PTC, 1A22 for
     3HHR, 1Z7X for 1DFJ). Mutations were mapped onto the B&T structure by global
     sequence alignment and required to have the same wild-type residue. The RNase
     inhibitor data are human; 1DFJ is porcine (cross-species). Both are tested
     as sensitivity sets.
   - 15 mutations have censored affinities in SKEMPI ('n.b', '>x', '<x'), including
     13 of the 16 BPTI-trypsin rows; they have no defined ddG and are excluded.
   - Every mutation and its fate: outputs/02_bogan_thorn/bt_mutations.csv.


======================================================================
6. METHODS
======================================================================

6.1 SASA and interface definition (all stages)
  Partners P and Q are chain sets (e.g. a Fab is L+H). SASA is computed for the
  complex and for each partner alone, with coordinates unchanged (the bound
  conformation; side-chain rearrangement on binding is ignored, as in both papers).
  dASA = ASA(separated) - ASA(complex). Interface residue: dASA > 1 A^2 (J&T p.14).
  Relative ASA = residue ASA in the separated component / FreeSASA's ProtOr Ala-X-Ala
  reference. Interior <= 5 %, exterior > 5 % (J&T Table 2 footnote). Side chain =
  all atoms beyond CA (B&T Table 1 legend).

6.2 Stage 1 - J&T
  Hydrophobicity: Janin et al. (1988) Table 3 dG_t, oligomer column (the column is
  not stated by J&T; the monomer column is reported as a sensitivity check). Region
  mean = plain mean over standard residues; class value = mean over the examples in
  the class. dASA per subunit = (A_P + A_Q - A_PQ)/2, and the antigen side for
  antibody-protein complexes (J&T Table 2 footnote).

6.3 Stage 2 - B&T reanalysis
  Single substitutions to Ala; ddG = RT ln(Kd_mut/Kd_wt) at the reported temperature.
  Duplicate measurements: drop identical re-entries, keep 298 K if present, keep
  stated over assumed temperatures, take the median, and flag mutations whose
  remaining range exceeds 1 kcal/mol (twice B&T's quoted +/-0.5 error). B&T filter:
  side chain >= 10 A^2 exposed in the separated monomer. Hot spot: ddG >= 2.
  Confidence intervals: 5000 bootstrap resamples of complexes (seed 1).

6.4 Stages 3-4 - cis/trans
  Neighbour of a target: a residue on the target's chain with any heavy atom closer
  than the cutoff (5, 6, 8, 10 A) to any target side-chain heavy atom. Neighbours are
  truncated to N, CA, C, O, CB; other chains of the component are left intact.
  Hot spots vs other residues: medians, Cliff's delta, difference in medians and
  Spearman rho with ddG, each with 5000 complex-level bootstrap resamples (seed 7).
  The truncation code is validated against B&T's three published alanine shaves of
  the hGH receptor in 3HHR before it is used.

  Modern selection criteria (proposal Section 3), applied in order per SKEMPI entry:
   (i)   >= 1 single substitution to Ala in SKEMPI 2.0                 186 complexes
   (ii)  current PDB entry, X-ray, resolution <= 3.0 A                 148
         partners together in one biological assembly without symmetry 147
   (iii) mutation maps onto the structure (chain in complex, residue
         present with SKEMPI numbering, identical wild type)            147
   (iv)  >= 5 scored interface residues (mapped, exact ddG, side chain
         >= 10 A^2 exposed, residue dASA > 1 A^2)                       74
  Exclusions: 38 resolution > 3.0 A; 1 partners not in one assembly (3AAA); 66 with
  fewer than 5 scored interface residues; 7 whose single-Ala affinities are all
  censored (counted under iv). After the insertion-code fix (section 9) no mutation
  of any complex fails mapping, so the strict "whole complex must map" reading of
  (iii) selects the same 74 complexes. Eight included entries also supply the B&T
  validation measurements (1BRS_A_D, 1DVF_AB_CD, 1VFB_AB_C, 1CBW_FGH_I, 1Z7X_W_X,
  1A22_A_B, 1DAN_HL_UT, 3HFM_HL_Y); a sensitivity set excludes them.
  Per-complex records: outputs/04_modern_extension/modern_complexes.csv and
  modern_excluded_complexes.csv.


======================================================================
7. OUTPUTS (outputs/)
======================================================================

outputs/run_log.txt              stage timings and the audit summary
outputs/output_manifest.csv      every output file with size and SHA-256

01_jones_thornton/
  1brs_validation.txt            SASA module checks on barnase-barstar
  1brs_residues.csv              per-residue three-state SASA for 1BRS A/D
  1brs_interface.pml             PyMOL script showing the flagged interface residues
  jt_per_example.csv             one row per J&T example: areas, dASA per subunit,
                                 region counts and mean hydrophobicity (O and M columns)
  jt_table2_comparison.csv       class means beside the J&T Table 2 values
  jt_homodimer_interface_investigation.csv   alternative conventions (section 9)
  jt_all_residues.csv.gz, residues/<example>.csv   every residue of every example
  jt_excluded.csv                examples that failed (empty)
  jt_report.txt, jt_run_settings.json

02_bogan_thorn/
  bt_mutations.csv               every SKEMPI single-Ala mutation of the 10 systems
                                 with its status (ok, buried_lt10, censored_affinity, ...)
  bt_dataset.csv                 mapped mutations joined to side-chain SASA
  bt_exclusions.csv, bt_duplicates.csv, bt_counts.txt, bt_alignments.csv
  bt_correlations.csv            dASA-ddG correlations: primary and 5 sensitivity sets
  bt_per_system.csv, bt_enrichment.csv, bt_alternative_structures.csv, bt_report.txt

03_cistrans_validation/
  truncation_validation_shaves.csv   truncation routine vs B&T alanine shaves
  cistrans_validation_set.csv        O_trans and O_cis (4 cutoffs) per residue
  cistrans_validation_stats.csv      hot vs non-hot statistics, primary and 4 sensitivities
  cistrans_validation_report.txt

04_modern_extension/
  modern_selection_counts.csv    complexes / mutations / residues after each criterion
  modern_complexes.csv           every candidate complex with counts and decision
  modern_excluded_complexes.csv  excluded complexes and the criterion they failed
  modern_mutations.csv           every mutation of every candidate with its status
  modern_censored_mutations.csv, modern_duplicates.csv
  modern_burial_correlations.csv, modern_hotspot_enrichment.csv
  modern_cistrans_residues.csv   O_trans and O_cis per scored residue
  modern_cistrans_stats.csv      hot vs non-hot statistics, primary and 3 sensitivities
  validation_vs_modern_comparison.csv
  modern_report.txt

05_audit/
  audit_checks.csv, audit_report.txt   PASS/FAIL table, split into code-correctness
                                       checks and agreement with published values

figures/ (how to read each)
  fig01_1brs_interface.png       dASA per residue of barnase and barstar; orange bars
                                 are interface residues. Validates the SASA module.
  fig02_jt_hydrophobicity_vs_published.png
                                 THE J&T REPRODUCTION FIGURE. For each class, open
                                 markers = J&T Table 2, filled = this work; circles
                                 interior, squares interface, triangles exterior.
  fig03_jt_per_example_hydrophobicity.png
                                 the same quantities per complex (spread behind the means)
  fig04_jt_interface_size.png    dASA per subunit; computed mean vs J&T (in brackets)
  fig05_bt_burial_vs_ddg.png     (a) B&T Figure 1 analysis: side-chain dASA vs ddG;
                                 (b) B&T Figure 3 analysis: side-chain SASA in complex
                                 vs ddG (hot spots in orange; 80 A^2 line)
  fig06_bt_hotspot_enrichment.png  hot-spot enrichment per residue type: this
                                 reanalysis (blue) vs B&T Table 2 (orange)
  fig07_cistrans_validation_distributions.png
                                 O_trans and O_cis for hot (orange) vs non-hot (blue)
                                 interface residues; Cliff's delta with 95 % CI
  fig08_cistrans_validation_cutoff_sensitivity.png
                                 effect sizes vs neighbour cutoff; O_trans band for
                                 reference; (c) the predicted confound
  fig09_modern_dataset_selection.png  complexes remaining after each criterion
  fig10_modern_burial_vs_ddg.png      fig05 analysis on the modern set
  fig11_modern_cistrans_distributions.png  fig07 on the modern set
  fig12_modern_cutoff_sensitivity.png      fig08 on the modern set
  fig13_validation_vs_modern.png      effect sizes of both sets side by side


======================================================================
8. RESULTS: PUBLISHED VERSUS COMPUTED
======================================================================

8.1 Jones & Thornton Table 2 (59 of 59 examples; mean Janin dG_t, kcal/mol)

  class (n)              dASA/subunit A^2    interior        interface       exterior
                         paper   this work   paper  work     paper  work     paper  work
  homodimers (32)        1685    1673        +0.26  +0.27    +0.12  -0.12    -0.27  -0.27
  all hetero (27)         983     993        +0.26  +0.27    -0.14  -0.14    -0.23  -0.22
  enzyme-inhibitor (10)   785     791        +0.25  +0.25    -0.03  -0.04    -0.21  -0.21
  antibody-protein (6)    777     793        +0.28  +0.28    -0.22  -0.22    -0.24  -0.25
  other, non-oblig. (7)   849     856        +0.29  +0.29    -0.26  -0.26    -0.27  -0.26
  other, permanent (4)   2022    2036        +0.19  +0.25    -0.05  -0.05    -0.19  -0.19

  All six interface-size means agree within 2.0 %. 16 of 18 hydrophobicity values
  agree within 0.015. The ordering interior > interface > exterior holds in every
  class, and homodimer interfaces (-0.12) are more hydrophobic than heterocomplex
  interfaces (-0.14), as J&T state. The two values that differ are discussed in 9.

8.2 Bogan & Thorn (SKEMPI reanalysis, 10 complexes, 296 residues, 42 hot spots)

  quantity                                   B&T 1998              this reanalysis
  side-chain dASA vs ddG, Pearson r          0.44 (402 residues)   0.545 [0.40, 0.67]
    J&T interface residues only                                    0.439 [0.27, 0.61]
  hot spots with complexed SASA > 80 A^2     none                  0 (max 54 A^2)
  max ddG among residues > 80 A^2            -                     1.00 kcal/mol
  hot-spot side-chain burial                 > 70 % on average     80.5 %
  burial necessary but not sufficient        yes                   33 of 103 residues
                                                                   with <= 20 A^2 are hot
  enrichment Trp / Tyr                       3.91 / 2.29           2.99 / 2.63
  enrichment Arg                             2.47                  0.90 (4 of 32; not enriched)

  Mapping sensitivity (Pearson r): drop the inconsistent duplicate 0.540; same-PDB
  systems only 0.489; drop the cross-species system 0.534; cross-PDB systems on
  SKEMPI's own structures 0.547. B&T's printed Table 2 enrichments for Gly (0.45)
  and Leu (0.01) do not follow from their own printed counts (0.66 and 0.15).

8.3 Cis/trans extension (hot ddG >= 2 vs other interface residues)

                         B&T validation set          modern set
                         194 residues, 10 cplx,      1126 residues, 74 cplx,
                         42 hot                      216 hot (59 complexes)
  O_trans Cliff's delta  +0.50 [+0.36, +0.66]        +0.40 [+0.31, +0.50]
  O_cis (6 A)            +0.07 [-0.15, +0.27]        +0.20 [+0.07, +0.33]
  O_cis_norm (6 A)       -0.02 [-0.24, +0.21]        +0.13 [-0.005, +0.25]
  Spearman O_cis vs ddG  +0.08 [-0.08, +0.23]        +0.17 [+0.10, +0.25]
  rho(O_cis, SASA_sep)   -0.20                       -0.31

  Interpretation. Partner burial (O_trans) separates hot spots from other interface
  residues in both datasets. Own-chain shielding (O_cis) shows no detectable
  difference in the 10 historical complexes. In the modern set (about 6 times as
  many residues and 7 times as many complexes) it shows a small positive difference
  whose CI excludes zero, and that difference is stable when the B&T complexes are removed, when only one entry per protein pair is
  kept, and when inconsistent measurements are dropped. The normalised O_cis effect
  is weaker and its CI touches zero. O_cis is negatively correlated with the
  separated side-chain SASA (rho = -0.31), the structural dependence predicted in the
  proposal, so part of the O_cis signal may reflect which residue types and positions
  are hot spots rather than shielding as such. Results are identical for cutoffs of
  6, 8 and 10 A: an atom can only occlude the target within r_i + r_j + 2 x 1.4 A
  (about 6.6 A), so larger cutoffs add only residues that cannot contribute. These
  are associations measured on single static structures; they do not show that
  shielding causes binding energy.

  Modern set, B&T analyses: Pearson r (dASA vs ddG) = 0.451 [0.37, 0.52] on 1597
  residues; 3 hot spots have complexed side-chain SASA above 80 A^2 (maximum
  125 A^2), so B&T's "no exposed hot spot" observation holds for 99 % but not all
  hot spots in the larger set; Trp 3.05 and Tyr 2.80 remain the most enriched,
  Arg 1.09.


======================================================================
9. VERIFICATION, DISCREPANCIES AND LIMITATIONS
======================================================================

Code-correctness checks (outputs/05_audit/audit_report.txt), all PASS:
  - 59/59 J&T examples processed; class sizes 32/10/6/7/4; residue dASA sums equal
    A_P + A_Q - A_PQ in every example; every interface residue within contact range
  - Janin values match RT ln(f_int/f_surf) from the same table (max error 0.03)
  - an independent SASA program (Biopython Shrake-Rupley, different radii) agrees on
    six complexes: interface-set Jaccard 0.92-0.98, buried area within 3.4 %
  - 1BRS: all literature contact residues flagged; three ASU copies consistent
  - every SKEMPI mutation has exactly one status; mapped wild types re-read from
    the structures match SKEMPI
  - CB truncation reproduces B&T's shaves: +4.3 / +3.4 / 0.0 A^2 vs +4.2 / +3.3 / 0
  - O_cis recomputed by an independent route (gemmi atom deletion + FreeSASA file
    reader + gemmi neighbour search) for 30 random residues: max difference 0.000 A^2
  - O_cis >= 0 and non-decreasing with cutoff; O_trans = SASA_sep - SASA_complex;
    hot = (ddG >= 2); statistics use the intended residue sets
  - modern criteria re-checked from the outputs (resolution, method, assembly, >= 5
    scored residues; no excluded complex qualifies)

Reproducibility: the project was run twice from fresh copies with empty outputs/
folders using "python runProject.py"; both completed with exit code 0 and produced
the same 111 files, with every CSV and text result byte-identical between runs.

Unresolved discrepancies
  1. Homodimer interface hydrophobicity: J&T print +0.12; this work gives -0.12.
     The scanned table clearly reads +0.12. No tested convention reproduces it
     (outputs/01_jones_thornton/jt_homodimer_interface_investigation.csv): monomer
     column -0.21, dASA-weighted -0.10, cutoffs 5/10/20 A^2 -0.12/-0.12/-0.11, only
     current J&T codes -0.11, only asymmetric-unit dimers -0.14; only the subset of
     interface residues fully buried in the complex is positive (+0.21), which is not
     J&T's interface definition. 27 of 32 homodimers individually have negative
     interface means. Independently, the oligomer interface composition printed by
     Janin et al. (1988, Table 6) gives an area-weighted mean of -0.09. These
     results are consistent with a sign error in the printed value, but that cannot
     be proven; it is reported as an unresolved discrepancy.
  2. Permanent heterocomplex interior: +0.25 vs +0.19 (3 complexes; relaxin 6RLX has
     no interior residues, so the class mean rests on three values).

Limitations
  - Modern SASA (FreeSASA, ProtOr radii and reference areas) replaces Hubbard's
    ACCESS/NACCESS; superseded PDB entries replace six 1993 entries.
  - Separated partners keep their bound conformation in all analyses.
  - SKEMPI ddG replaces B&T's lost database; different measurements, mutation sets
    and duplicate handling mean B&T's numbers cannot be reproduced exactly.
  - "Same chain" in O_cis follows the proposal literally: the other chain of a
    two-chain component (e.g. the Fab light chain for a heavy-chain residue) is not
    truncated.
  - SKEMPI is concentrated in protease-inhibitor and antibody-antigen systems; CIs
    resample complexes to account for clustering, but the modern set is not a
    random sample of interfaces.
  - Mann-Whitney p-values in the statistics files treat residues as independent and
    are given for reference only; inference uses the complex-level bootstrap.

Correction relative to the earlier development run. SKEMPI writes insertion codes in
lower case (e.g. RD100bA) while the PDB uses upper case (100B). The first version of
the mapping code was case-sensitive and dropped such mutations. The fix adds one
B&T residue (1DVF D100B, ddG 4.09), changing B&T r from 0.539 to 0.545 and the
validation O_cis delta (6 A) from +0.09 to +0.07. In the modern set it recovers 32
mutations that would otherwise be counted as mapping failures. All other values are
unchanged.
