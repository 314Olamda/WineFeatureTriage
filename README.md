# 🧪 Wine FeatureTriage — Family Classification & 2-10 AA Peptide Scoring for UHPLC-RP Feature Tables

> *Step 3c of the Wine Peptidome series — family triage (pesticides, lipids, polysaccharides, sugars, proteins, peptides) and a/b/y/immonium fragment-informed scoring of 2-10 AA peptide candidates, applied to full untargeted UHPLC-RP feature tables from wine lees.*

[![Python](https://img.shields.io/badge/Python-3.8%2B-blue?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/314Olamda/WineFeatureTriage/blob/main/LICENSE)
[![Pyteomics](https://img.shields.io/badge/Pyteomics-mass%20engine-8B0000)](https://pyteomics.readthedocs.io/)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0002--7720--3733-a6ce39?logo=orcid)](https://orcid.org/0000-0002-7720-3733)
[![Streamlit App](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://314olamda-winefeaturetriage.streamlit.app)

---

## 🩹 Changelog

**[Unreleased] — nitrogen-compound triage (`nitrogen_class.py`) + ppm wiring completed**

- **New module `nitrogen_class.py`**, run on every feature after the family step. It answers two questions:
  1. *Does the compound contain N?* CHNOPS formula enumeration on the neutral mass (5 ppm, Seven-Golden-Rules-style filters), or the exact N count when the input has an optional `Formula` column. Reported as `N_status` (present / likely / possible / absent) plus N parity (nitrogen rule).
  2. *What kind of N compound is it?* Nucleobase · Nucleoside (RNA/DNA) · Nucleotide (RNA/DNA; NMP/NDP/NTP/cNMP) · Oligonucleotide (DNA/RNA, 2–6 nt) · Amino acid (20 + Orn, citrulline, GABA, pGlu, Hyp, taurine) · Amino-acid derivative (N-acetyl, N-methyl ×1–3, Amadori) · Peptide · Peptide derivative (pyroGlu, N-acetyl, Amadori, Met-ox) · Diketopiperazine · Biogenic amine · `N_compound_unclassified`.
  - Evidence is exact mass **plus diagnostic MS2**: BH₂⁺/[B−H]⁻ base ions, neutral loss of ribose (132.0423) / deoxyribose (116.0473) / their phosphates (212.0086 / 196.0137), H₃PO₄/HPO₃, PO₃⁻/H₂PO₄⁻, residue-mass ladders for oligos, HCOOH/NH₃ losses for amino acids, NH₃ loss for amines, immonium ions for DKPs. Each call gets an identification level: **2b** (mass + diagnostic MS2), **3** (tentative), **4** (formula only).
  - Peptide derivatives need ≥ 2 matched ions **that carry the mass shift** (or a diagnostic marker) and must explain the spectrum ≥ 10 points better than any unmodified peptide of the same mass — y-ion sharing alone does not make a derivative call.
  - N-terminal Glu peptides with 130.0499 / −129.0426 are flagged *"gamma-Glu possible"*, not reclassified: the same ions are the b1 / y(n−1) of an α-linked Glu.
  - A specific N class replaces the mass-window family label (stronger evidence); the original label is kept in `Family_mass_window`. New sheets `Nitrogen_Compounds` and `Summary_Nitrogen`; the web app shows both.
  - Self-test with synthetic diagnostic spectra for every class: `python nitrogen_class.py` (`--make-example` also writes `Nitrogen_Example.xlsx`, same input layout).
- **ppm wiring completed:** `linear_denovo.identify_linear_peptide()` and both call sites in `wine_feature_classifier.py` now pass `tol_ppm`/`tol_da_floor` to fragment matching (`tol` in Da is kept only for the precursor composition search). This also fixes a crash on the current `main` (`score_spectrum_vs_linear() got an unexpected keyword argument 'tol'`).
- **Adduct fix:** the 2-10 AA tier now searches at the [M+H]⁺-equivalent of the neutral mass, so `[M+Na]+`/`[M+NH4]+` features are no longer searched at the wrong mass. Negative-mode adducts (`[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`) are accepted; b/y peptide scoring is skipped for them (positive-mode ion series).

**Previous — ppm-scaled ion matching tolerance**

Fixes the issue flagged below under *Known limitations* ("Fixed Da tolerance, not ppm-scaled"), caught via the `Ion_Evidence` sheet: a MEDIUM-tier call had several ions matching only at 21–27 ppm error while still passing the old flat 0.02 Da window — far looser than the sub-1 ppm seen on HIGH-tier calls, because a flat Da tolerance is simultaneously too loose at high mass and too tight at low mass.

- `linear_peptide_scoring.py`: `score_spectrum_vs_linear()` and `ion_evidence_table()` now take `tol_ppm` (default 15) and `tol_da_floor` (default 0.008 Da, protecting low-mass immonium ions from an unrealistically tight ppm window) instead of a single flat `tol` in Da. `Ion_Evidence` output gains a `match_window_Da` column showing the actual per-ion window used, so a borderline call is visible directly in the sheet.
- Caller wiring completed in the release above.

---

## 🌐 Try it online — no Python required

**[314olamda-winefeaturetriage.streamlit.app](https://314olamda-winefeaturetriage.streamlit.app)** *(update this link once deployed — see Deployment section below)*

Upload a filled feature table, click Run, download the results workbook. No installation, no command line, no cloning this repo. This is the fastest way to use the tool if you're not planning to modify the code.

The sections below cover running it locally instead (for development, customization, or if you want to raise the search-thoroughness parameters beyond what the web version exposes).

---

## 🍷 Where this fits in the Wine Peptidome series

| Step   | Repository                                                  | What it does                                                                                                                                              |
| ------ | ------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------ |
| 1      | [WinePeptidome](https://github.com/314Olamda/WinePeptidome)  | Retrieves *S. cerevisiae* & *V. vinifera* proteins (500 Da – 100 kDa) from UniProt REST API + Proteins API                                               |
| 2      | [WineStructure](https://github.com/314Olamda/WineStructure)  | AlphaFold 3D structures + per-residue pLDDT confidence                                                                                                    |
| 3      | [WineCycloPep](https://github.com/314Olamda/WineCycloPep)    | De novo **cyclic** peptide detection from Bruker `.d` files — bn-ion rotations, FDR, 3D conformers                                                       |
| 3b     | [WineLinearPep](https://github.com/314Olamda/WineLinearPep)  | De novo **linear** peptide identification for a single spectrum — a/b/y/immonium scoring, target-decoy FDR                                              |
| **3c** | **WineFeatureTriage ← you are here**                          | Applies WineLinearPep's engine across a **whole untargeted feature table** — family triage first, then 2-10 AA scoring on the peptide-consistent subset |

---

## 🔬 Why this sits above WineLinearPep rather than inside it

WineLinearPep answers *"is this one spectrum a 2-10 AA peptide, and which sequence?"* — it needs a precursor mass and a fragment list already isolated as a candidate. Real UHPLC-RP untargeted runs don't hand you that: a single feature table mixes pesticides, lipids, polysaccharide fragments, sugars, intact proteins, long oligopeptides, and short peptides together, with **no prior annotation**. WineFeatureTriage is the layer that takes a raw, unannotated feature table and decides *which* features are even worth handing to WineLinearPep's scoring engine — plus classifies everything else into its likely chemical family for a first-pass overview.

---

## 🧬 Pipeline architecture

```mermaid
graph TD
    A[Uploaded feature table\nRT, m/z, adduct, charge, CCS, MS fragments] --> B[classify_family per feature]

    B --> C{2-10 AA mass window?}
    C -->|No| D[Mass-window heuristic triage]
    D --> D1[Pesticide / Sugar / Lipid /\nPolysaccharide / Protein]
    D --> D2[Peptide_11-50AA / Oligopeptide_>50AA\nheuristic only, not scored]

    C -->|Yes, AND fragments present| E[identify_linear_peptide\na/b/y/immonium scoring]
    E --> F{composite >= 0.40?}
    F -->|No| D
    F -->|Yes| G[Peptide_2-10AA\nconfirmed by fragment evidence]

    D1 & D2 & G --> H[(Results workbook)]
    H --> I[Sheet 1: Summary_Families]
    H --> J[Sheet 2: Oligopeptides_gt50AA]
    H --> K[Sheet 3: Peptides_2to10AA\nsequence, composite, tier, q_storey]
```

---

## ⚡ Quick start (local / command line)

If you want to run this yourself rather than using the hosted web app:

```bash
# 1. Clone
git clone https://github.com/314Olamda/WineFeatureTriage.git
cd WineFeatureTriage

# 2. Install dependencies
pip install pyteomics numpy scipy pandas openpyxl

# 3. Generate a synthetic test feature table (no real data needed)
python generate_template.py
# -> UHPLC_RP_Wine_Template.xlsx (unannotated, 77 features across all families)

# 4. Run the triage + scoring tool on it
python wine_feature_classifier.py UHPLC_RP_Wine_Template.xlsx WineFeature_Results.xlsx
```

To run on your own uploaded feature table, it just needs to match the same column layout (see **Input format** below) — point the script at it instead of the generated template.

Running locally lets you set `n_decoys`, `max_perms_per_composition`, and `max_compositions` higher than the web app's sliders allow, trading runtime for recall (see **Scaling for production**).

---

## 🖥️ Running the web app locally (optional)

To test `streamlit_app.py` on your own machine before or instead of deploying:

```bash
pip install -r requirements.txt
streamlit run streamlit_app.py
```

Opens at `http://localhost:8501`.

---

## 🚀 Deploying your own instance

1. Push `streamlit_app.py`, `requirements.txt`, `wine_feature_classifier.py`, `linear_denovo.py`, `mass_utils.py`, `linear_peptide_scoring.py`, and `nitrogen_class.py` to this repo
2. Go to [share.streamlit.io](https://share.streamlit.io), sign in with GitHub, click **New app**
3. Point it at this repo, branch `main`, file `streamlit_app.py`
4. Deploy — you'll get a permanent URL (e.g. `314olamda-winefeaturetriage.streamlit.app`)
5. Update the badge link and the **Try it online** link at the top of this README to match

---

## 📦 Repository structure

| File                                       | Role                                                                                                                                                       |
| ------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `mass_utils.py`                            | Pyteomics-backed mass/ion layer (shared with WineLinearPep)                                                                                               |
| `linear_peptide_scoring.py`                | `score_spectrum_vs_linear()` — a/b/y/immonium coverage scoring (shared with WineLinearPep). **Now ppm-scaled (`tol_ppm`/`tol_da_floor`) — see Changelog.** |
| `linear_denovo.py`                         | Composition search + target-decoy FDR pipeline (shared with WineLinearPep, includes two performance fixes — see below)                                    |
| `wine_feature_classifier.py`               | **This repo's core tool** — family triage + nitrogen triage + results workbook generation                                                                  |
| `nitrogen_class.py`                        | N presence (formula enumeration / given formula) and N class: nucleobase, nucleoside, nucleotide, DNA/RNA oligo, amino acid (+derivative), peptide (+derivative), DKP, biogenic amine |
| `generate_template.py`                     | Synthetic unannotated feature table generator, for testing without real data                                                                              |
| `streamlit_app.py`                         | Web UI — upload, run, download, no local Python needed (see **Try it online** above)                                                                      |
| `requirements.txt`                         | Dependencies for Streamlit Cloud deployment                                                                                                               |
| `example_data/UHPLC_RP_Wine_Template.xlsx` | Example input — 77 synthetic features across all families                                                                                                 |

---

## 📥 Input format

The tool expects an Excel file with a sheet named `Features` and these columns:

| Column                        | Description                                                              |
| ------------------------------ | -------------------------------------------------------------------------- |
| `Feature_ID`                  | Unique identifier                                                        |
| `RT_min`                      | Retention time, minutes                                                  |
| `m/z`                         | Observed m/z                                                             |
| `Adduct`                      | `[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M+K]+`, `[M-H]-`, `[M+Cl]-`, `[M+HCOO]-` |
| `Charge`                      | Charge state                                                             |
| `CCS_A2`                      | Collision cross-section, Å²                                              |
| `MS_Fragments (mz:intensity)` | Semicolon-separated `mz:intensity` pairs, e.g. `44.049:1000;72.045:5000` |
| `Formula` *(optional)*        | Molecular formula if known (e.g. from MS-DIAL/SIRIUS); makes the N count exact |

No `Compound_name`, `Sequence_peptide`, or annotation columns are expected or used — this tool is designed for **pre-annotation** triage.

---

## 📊 Output: the results workbook

| Sheet                     | Content                                                                                                                                                                       |
| --------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Summary\_Families**     | Feature count and % of total per predicted family (Pesticide, Lipid, Polysaccharide, Sugar, Protein, Peptide\_11-50AA, Oligopeptide\_>50AA, Peptide\_2-10AA)                |
| **Oligopeptides\_gt50AA** | Features consistent with a linear peptide >50 AA — flagged, not scored (outside this tool's fragment-scoring scope)                                                         |
| **Peptides\_2to10AA**     | Every feature confirmed as a 2-10 AA peptide by fragment evidence, with top candidate sequence, composite score, confidence tier, `q_storey`, and isobaric-tie flags        |
| **Nitrogen\_Compounds**   | Every feature with N present/likely or an N class: `N_status`, fraction of candidate formulas with N, best formula (ppm), N parity, `N_class`, `N_candidate`, `N_level` (2b/3/4), mass error, the MS2 evidence used and isobaric alternatives (e.g. adenosine / deoxyguanosine, AMP / dGMP) |
| **Summary\_Nitrogen**     | Feature counts per N class × identification level |
| **Ion\_Evidence**         | The audit trail behind each score: one row per a/b/y/immonium ion checked for every top candidate — theoretical m/z, observed m/z, Δ Da, Δ ppm, **match window (Da)**, intensity, and matched/not |

The web app also displays `Ion_Evidence` inline as an expandable table per feature, so you can see exactly why a sequence was called before downloading anything.

---

## ⚙️ Classification logic — and why it isn't mass-alone

Family triage for pesticide/lipid/sugar/polysaccharide/protein uses **mass-window heuristics only** — a reasonable first-pass filter, not a substitute for real identification. Real triage needs spectral library matching (GNPS, MassBank, mzCloud) plus formula/isotope confirmation.

The 2-10 AA peptide tier is stricter: a feature is only called `Peptide_2-10AA` if its **fragment ions actually support** a b/y/a/immonium composite score ≥ 0.40 — a matching precursor mass alone is not sufficient. This was a real bug caught during development: at masses in the 700-1500 Da range, hundreds to thousands of amino-acid compositions can match a given mass within 0.02 Da purely by coincidence, so mass-only classification mislabeled sugars and lipids as peptides. Requiring fragment-supported scoring above threshold fixed this.

**Validated accuracy** (synthetic test set, 77 features): **100% precision**, **~12% recall** on 2-10 AA calls. The precision means every call the tool makes is trustworthy; the recall gap is a direct consequence of runtime caps (`max_compositions=15`, `max_perms_per_composition=15`) needed for interactive use — see **Scaling for production** below. Every call's reasoning is auditable via the `Ion_Evidence` sheet / in-app expander (see Output section above) — nothing is a black-box score. *(Re-measured after the ppm wiring + adduct fix on a freshly generated template (`generate_template.py`, seed 42): 8 of 17 true 2-10 AA peptides called (≈47 % recall), 8/8 correct family (100 % precision); 6/8 with the exact sequence up to I/L, the other 2 mass-equivalent alternatives (N ↔ GG isobaric; W ↔ GE within the 0.02 Da precursor window). The nitrogen layer made no false derivative calls on that set.)*

---

## 🚀 Scaling for production

This tool is deliberately capped for fast, synchronous use. At masses where thousands of isobaric compositions exist, the capped search won't always surface the true composition. The **web app exposes `n_decoys`, `max_perms_per_composition`, and `max_compositions` as sliders** — raise them there for better recall on a real dataset, at the cost of a slower run. Running locally or via a background job (e.g. GitHub Actions) removes the practical ceiling on how high you can push them:

```python
process_feature_table(
    input_path, output_path,
    n_decoys=100,
    max_perms_per_composition=200,
    max_compositions=500,   # matches linear_denovo.py's original defaults
)
```

This trades runtime (minutes instead of seconds for a full feature table) for substantially higher recall, with no change to the underlying scoring logic.

---

## 🐛 Two performance fixes in `linear_denovo.py`

Found and fixed while building this tool — both are real algorithmic issues, not specific to this repo:

1. **Branch-and-bound composition search iterated alphabetically, not by mass.** This made mass-based pruning unsafe and left real queries taking 2-16 seconds at mid-range masses. Fixed by sorting residues by mass ascending, enabling early `break` once a residue would overshoot the target, plus an upper-bound prune on remaining slots.
2. **Factorial blowup in permutation/decoy generation.** `itertools.permutations()` was called on the full sequence before sampling — for a 10-residue composition with distinct residues, that's up to 3.6 million permutations enumerated to keep a handful. Fixed with a length threshold (exact enumeration ≤ 8 residues, direct random sampling above that).

---

## ⚠️ Known limitations

- **Recall vs. runtime tradeoff** (see Scaling for production above).
- **I/L isobaric ambiguity** is reported, not resolved — expect tied top candidates when a composition contains I or L. Disambiguation requires orthogonal evidence (retention time, ion mobility 1/K₀, chemical derivatization). *Note: the feature table already carries a `CCS_A2` column that isn't currently used anywhere in `classify_family()` or scoring — a natural next step toward resolving this, not yet implemented.*
- **Non-peptide family triage is heuristic**, not a confirmed identification — treat `Summary_Families` as a first-pass overview to prioritize what needs real spectral library confirmation, not a final annotation.
- ~~**Fixed Da tolerance, not ppm-scaled.**~~ **Fixed pipeline-wide** — see Changelog.
- **N presence from mass alone is weak above ~500 Da**: at 5 ppm most masses admit N-containing formulas, so `N_status = likely/present` there is a flag, not proof (`N_compound_unclassified`, level 4). Supply a `Formula` column (or isotope-checked formulas from SIRIUS/MS-DIAL) for a firm answer.
- **Nucleic-acid isobars** are not separable by mass: adenosine = deoxyguanosine, AMP residue = dGMP residue. MS2 base ions decide when present; otherwise both are listed in `N_alternatives`.
- **gamma- vs alpha-Glu peptides** cannot be told apart by these MS2 markers (flag only).
- **Oligonucleotides** are limited to 2–6 nt, 5'-OH or 5'-P, singly charged; longer DNA/RNA fragments need a dedicated (multiply-charged, negative-mode) search.

---

## 🔗 Series & related resources

- **Step 3b (single-spectrum scoring engine):** [WineLinearPep](https://github.com/314Olamda/WineLinearPep)
- **Step 3 (cyclic counterpart):** [WineCycloPep](https://github.com/314Olamda/WineCycloPep)
- [Pyteomics](https://pyteomics.readthedocs.io/) — mass calculation engine underlying this pipeline
- [GNPS molecular networking](https://gnps.ucsd.edu/) — downstream spectral annotation
- [reLees project](https://relees.uniwa.gr) — wine lees circular economy research

---

## 📄 Citation

```bibtex
@software{gimenez_gil_wine_featuretriage_2025,
  author  = {Giménez-Gil, Pol},
  title   = {Wine FeatureTriage: Family Classification and 2-10 AA Peptide Scoring for UHPLC-RP Feature Tables},
  year    = {2025},
  url     = {https://github.com/314Olamda/WineFeatureTriage},
  orcid   = {0000-0002-7720-3733},
  note    = {Step 3c of the Wine Peptidome series. Scoring engine: github.com/314Olamda/WineLinearPep}
}
```

---

## 👤 Author

**Pol Giménez-Gil**, PhD
Postdoctoral Researcher — ISVV, Université de Bordeaux
Scopus ID: 57219336109 · ORCID: [0000-0002-7720-3733](https://orcid.org/0000-0002-7720-3733) · ResearchGate: [Pol_Gimenez2](https://www.researchgate.net/profile/Pol_Gimenez2)

---

## 📜 License

MIT — see [LICENSE](https://github.com/314Olamda/WineFeatureTriage/blob/main/LICENSE)
