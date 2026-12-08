#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nitrogen_class.py — Nitrogen-compound triage for UHPLC-HRMS features
════════════════════════════════════════════════════════════════════

Second triage layer for WineFeatureTriage. For every feature it answers
two questions:

  1. Does the compound contain nitrogen?
     CHNOPS formula enumeration on the neutral monoisotopic mass
     (ppm window + Seven-Golden-Rules-style filters). If the table has a
     "Formula" column, that formula is used instead and the N count is
     exact. Reported as N_status: present / likely / possible / absent,
     plus the parity of N from the best formula (nitrogen rule).

  2. If it does, what kind of N compound is it?
       Nucleobase              A, G, C, U, T, hypoxanthine, xanthine (+methyl)
       Nucleoside_RNA / _DNA   BH2+ fragment + neutral loss of ribose
                               (132.0423) or deoxyribose (116.0473)
       Nucleotide_RNA / _DNA   BH2+ + loss of (deoxy)ribose-phosphate
                               (212.0086 / 196.0137) or H3PO4 / HPO3;
                               NMP, NDP, NTP and cyclic NMP by exact mass
       Oligonucleotide_DNA/RNA 2-6 nt composition match + base ions
                               + residue-mass ladder in MS2
       Amino_acid              20 proteinogenic + wine-relevant non-
                               proteinogenic (Orn, citrulline, GABA, pGlu…);
                               MS2: loss of HCOOH (immonium) / NH3 / H2O
       Amino_acid_derivative   N-acetyl, N-methyl(1-3), Amadori (fructosyl)
       Peptide                 passed in from the 2-10 AA scoring tier
       Peptide_derivative      pyroGlu-, N-acetyl-, Amadori-, Met-oxidised
                               peptides (needs >=2 ions carrying the shift
                               or a marker, and must beat every unmodified
                               peptide of the same mass); N-terminal Glu
                               peptides flagged "gamma-Glu possible"
       Diketopiperazine        cyclic dipeptide (Σ2 residues, no H2O)
                               + immonium ions of both residues
       Biogenic_amine          histamine, tyramine, putrescine, cadaverine,
                               spermidine, spermine, phenylethylamine,
                               tryptamine, serotonin, agmatine, ethanolamine
       N_compound_unclassified N present/likely but no class matched

Every call carries an identification level (Schymanski-style):
  2b = exact mass + diagnostic MS2 evidence for the class/structure
  3  = tentative: exact mass only, or partial MS2 evidence
  4  = formula level only (N present, class unknown)

Limits
──────
• Positive mode is the main target ([M+H]+, [M+Na]+, [M+NH4]+); negative
  mode ([M-H]-, [M+Cl]-, [M+HCOO]-) uses [B-H]-, PO3- and H2PO4- markers.
• dGMP residue and AMP residue are isobaric (C10H12N5O6P); so are
  deoxyguanosine and adenosine. These are reported as ambiguous.
• Formula enumeration without isotope pattern is weak above ~500 Da: the
  N_status there is a probability flag, not proof.
• Library hits are exact-mass matches; isomers (Leu/Ile, beta-Ala/Ala/
  sarcosine, etc.) are reported together.

Requirements: numpy, pyteomics (already needed by the rest of the repo).

Author : Pol Giménez-Gil — ISVV, Université de Bordeaux
ORCID  : 0000-0002-7720-3733
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np
from pyteomics import mass as _m

from mass_utils import RESIDUE_MASS, PROTON, H2O

# ══════════════════════════════════════════════════════════════════════════
# TOLERANCES
# ══════════════════════════════════════════════════════════════════════════

PREC_TOL_PPM = 10.0      # precursor / library matching
PREC_TOL_DA_FLOOR = 0.003
FRAG_TOL_PPM = 15.0      # same default as linear_peptide_scoring
FRAG_TOL_DA_FLOOR = 0.008

STANDARD_AA = "ACDEFGHIKLMNPQRSTVWY"


def _F(formula: str) -> float:
    return _m.calculate_mass(formula=formula)


def _win(m: float, ppm: float, floor: float) -> float:
    return max(abs(m) * ppm * 1e-6, floor)


def _ppm(obs: float, theo: float) -> float:
    return (obs - theo) / theo * 1e6 if theo else np.nan


# ══════════════════════════════════════════════════════════════════════════
# CONSTANTS — neutral monoisotopic masses
# ══════════════════════════════════════════════════════════════════════════

HPO3 = _F("HPO3")          # 79.96633
H3PO4 = _F("H3PO4")        # 97.97690
NH3 = _F("NH3")
HCOOH = _F("CH2O2")        # 46.00548
RIBOSE = _F("C5H10O5") - H2O     # 132.04226  (neutral loss from nucleoside)
DEOXYRIBOSE = _F("C5H10O4") - H2O  # 116.04734
RIBOSE_P = RIBOSE + HPO3         # 212.00859
DEOXYRIBOSE_P = DEOXYRIBOSE + HPO3  # 196.01367
METHYL = _F("CH2")               # 14.01565
ACETYL = _F("C2H2O")             # 42.01057
HEXOSE_AMADORI = _F("C6H10O5")   # 162.05282 (Amadori / fructosyl adduct)
OXIDATION = _F("O")
PYROGLU_FROM_Q = NH3             # N-terminal Gln -> pGlu loses NH3
PYROGLU_FROM_E = H2O             # N-terminal Glu -> pGlu loses H2O

NUCLEOBASES = {   # name: (formula, one-letter, ribonucleoside name, deoxy name)
    "adenine":      ("C5H5N5",   "A", "adenosine",  "deoxyadenosine"),
    "guanine":      ("C5H5N5O",  "G", "guanosine",  "deoxyguanosine"),
    "cytosine":     ("C4H5N3O",  "C", "cytidine",   "deoxycytidine"),
    "uracil":       ("C4H4N2O2", "U", "uridine",    "deoxyuridine"),
    "thymine":      ("C5H6N2O2", "T", "5-methyluridine", "thymidine"),
    "hypoxanthine": ("C5H4N4O",  "I", "inosine",    "deoxyinosine"),
    "xanthine":     ("C5H4N4O2", "X", "xanthosine", "deoxyxanthosine"),
}
BASE_MASS = {name: _F(f) for name, (f, *_rest) in NUCLEOBASES.items()}
# Methylated bases (m1A, m6A, m5C, m7G, m1G …) — positional isomers merged
for _b in ("adenine", "guanine", "cytosine", "uracil"):
    BASE_MASS[f"methyl-{_b}"] = BASE_MASS[_b] + METHYL

NON_PROTEINOGENIC_AA = {
    "ornithine": "C5H12N2O2", "citrulline": "C6H13N3O3",
    "GABA": "C4H9NO2", "pyroglutamic acid": "C5H7NO3",
    "hydroxyproline": "C5H9NO3", "taurine": "C2H7NO3S",
    "beta-alanine/sarcosine": "C3H7NO2",  # isobaric with Ala; reported together
}

BIOGENIC_AMINES = {
    "histamine": "C5H9N3", "tyramine": "C8H11NO", "putrescine": "C4H12N2",
    "cadaverine": "C5H14N2", "spermidine": "C7H19N3", "spermine": "C10H26N4",
    "2-phenylethylamine": "C8H11N", "tryptamine": "C10H12N2",
    "serotonin": "C10H12N2O", "agmatine": "C5H14N4", "ethanolamine": "C2H7NO",
}

AA_NAMES = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe", "G": "Gly",
    "H": "His", "I": "Ile", "K": "Lys", "L": "Leu", "M": "Met", "N": "Asn",
    "P": "Pro", "Q": "Gln", "R": "Arg", "S": "Ser", "T": "Thr", "V": "Val",
    "W": "Trp", "Y": "Tyr",
}


def _build_library() -> list[dict]:
    """Exact-mass library: (name, class, subclass, neutral mass)."""
    lib: list[dict] = []
    add = lambda name, cls, sub, m: lib.append(
        {"name": name, "class": cls, "subclass": sub, "mass": m})

    for name, (f, code, rnuc, dnuc) in NUCLEOBASES.items():
        b = BASE_MASS[name]
        add(name, "Nucleobase", code, b)
        for sugar, nuc_name, tag in ((RIBOSE, rnuc, "RNA"), (DEOXYRIBOSE, dnuc, "DNA")):
            nuc = b + sugar
            add(nuc_name, f"Nucleoside_{tag}", code, nuc)
            for k, suffix in ((1, "MP"), (2, "DP"), (3, "TP")):
                pre = "d" if tag == "DNA" else ""
                add(f"{pre}{code}{suffix} ({nuc_name} {k}-phosphate)",
                    f"Nucleotide_{tag}", code, nuc + k * HPO3)
            pre = "d" if tag == "DNA" else ""
            add(f"c{pre}{code}MP (cyclic)", f"Nucleotide_{tag}", code, nuc + HPO3 - H2O)
    for name in ("methyl-adenine", "methyl-guanine", "methyl-cytosine", "methyl-uracil"):
        add(name, "Nucleobase", "modified", BASE_MASS[name])
        add(f"{name} riboside",
            "Nucleoside_RNA", "modified", BASE_MASS[name] + RIBOSE)

    for aa in STANDARD_AA:
        add(AA_NAMES[aa], "Amino_acid", aa, RESIDUE_MASS[aa] + H2O)
    for name, f in NON_PROTEINOGENIC_AA.items():
        add(name, "Amino_acid", "non-proteinogenic", _F(f))
    for aa in STANDARD_AA:
        free = RESIDUE_MASS[aa] + H2O
        add(f"N-acetyl-{AA_NAMES[aa]}", "Amino_acid_derivative", "N-acetyl", free + ACETYL)
        add(f"Fructosyl-{AA_NAMES[aa]} (Amadori)", "Amino_acid_derivative", "Amadori",
            free + HEXOSE_AMADORI)
        for k in (1, 2, 3):
            add(f"N-{'mono' if k==1 else 'di' if k==2 else 'tri'}methyl-{AA_NAMES[aa]}",
                "Amino_acid_derivative", f"N-methyl x{k}", free + k * METHYL)
    for name, f in BIOGENIC_AMINES.items():
        add(name, "Biogenic_amine", "amine", _F(f))
    return lib


LIBRARY = _build_library()
_LIB_MASSES = np.array([e["mass"] for e in LIBRARY])

# Oligonucleotide residues (NMP - H2O), positive-ion chain bookkeeping
_OLIGO_RES = {
    "RNA": {c: BASE_MASS[n] + RIBOSE + HPO3 - H2O
            for n, (f, c, *_x) in NUCLEOBASES.items() if c in "ACGU"},
    "DNA": {c: BASE_MASS[n] + DEOXYRIBOSE + HPO3 - H2O
            for n, (f, c, *_x) in NUCLEOBASES.items() if c in "ACGT"},
}
_BASE_BY_CODE = {c: BASE_MASS[n] for n, (f, c, *_x) in NUCLEOBASES.items()}


# ══════════════════════════════════════════════════════════════════════════
# ADDUCTS / POLARITY
# ══════════════════════════════════════════════════════════════════════════

ADDUCT_SHIFT = {
    "[M+H]+": PROTON, "[M+Na]+": 22.989218, "[M+NH4]+": 18.033823,
    "[M+K]+": 38.963158,
    "[M-H]-": -PROTON, "[M+Cl]-": 34.969402,
    "[M+HCOO]-": 44.998201, "[M+FA-H]-": 44.998201,
}


def polarity_of(adduct: str) -> str:
    return "neg" if str(adduct).strip().endswith("-") else "pos"


def neutral_from_mz(mz: float, adduct: str, charge: int) -> float:
    z = abs(int(charge)) or 1
    return mz * z - z * ADDUCT_SHIFT.get(str(adduct).strip(), PROTON)


def protonated_equivalent(neutral: float, polarity: str) -> float:
    """[M+H]+ (pos) or [M-H]- (neg) m/z of the neutral, used for neutral-loss maths."""
    return neutral + PROTON if polarity == "pos" else neutral - PROTON


# ══════════════════════════════════════════════════════════════════════════
# 1. DOES IT CONTAIN NITROGEN? — CHNOPS formula enumeration
# ══════════════════════════════════════════════════════════════════════════

_MC, _MH, _MN, _MO, _MP, _MS = (_F("C"), _F("H"), _F("N"), _F("O"), _F("P"), _F("S"))


def enumerate_formulas(neutral_mass: float, tol_ppm: float = 5.0,
                       max_c: int = 90, max_n: int = 15, max_o: int = 30,
                       max_p: int = 3, max_s: int = 3) -> list[dict]:
    """
    Vectorised CHNOPS enumeration for an even-electron neutral molecule.
    Filters: integer RDBE >= 0, H/C 0.2–3.1, N/C <= 4, O/C <= 3, P/C <= 2,
    S/C <= 3 (C >= 1), plus the "N/O need C" rule. Returns candidates sorted
    by |ppm|.
    """
    tol = neutral_mass * tol_ppm * 1e-6
    n, o, p, s = np.meshgrid(np.arange(max_n + 1), np.arange(max_o + 1),
                             np.arange(max_p + 1), np.arange(max_s + 1), indexing="ij")
    n, o, p, s = (a.ravel() for a in (n, o, p, s))
    hetero = n * _MN + o * _MO + p * _MP + s * _MS
    out = []
    for c in range(1, max_c + 1):
        rem = neutral_mass - c * _MC - hetero
        h = np.rint(rem / _MH).astype(int)
        err = rem - h * _MH
        ok = (h >= 0) & (np.abs(err) <= tol)
        if not ok.any():
            continue
        hh, nn, oo, pp, ss, ee = h[ok], n[ok], o[ok], p[ok], s[ok], err[ok]
        rdbe2 = 2 * c + 2 + nn + pp - hh          # 2*RDBE (P treated trivalent)
        keep = ((rdbe2 >= 0) & (rdbe2 % 2 == 0)
                & (hh / c >= 0.2) & (hh / c <= 3.1)
                & (nn / c <= 4) & (oo / c <= 3) & (pp / c <= 2) & (ss / c <= 3))
        for H, N, O, P, S, E, R in zip(hh[keep], nn[keep], oo[keep], pp[keep],
                                       ss[keep], ee[keep], rdbe2[keep]):
            f = f"C{c}" + (f"H{H}" if H else "") + (f"N{N}" if N else "") \
                + (f"O{O}" if O else "") + (f"P{P}" if P else "") + (f"S{S}" if S else "")
            out.append({"formula": f, "C": c, "H": int(H), "N": int(N), "O": int(O),
                        "P": int(P), "S": int(S), "rdbe": R / 2,
                        "ppm": float(-E / neutral_mass * 1e6)})
    out.sort(key=lambda d: abs(d["ppm"]))
    return out


def _count_N(formula: str) -> int | None:
    try:
        return int(_m.Composition(formula=str(formula).replace(" ", "")).get("N", 0))
    except Exception:
        return None


def nitrogen_status(neutral_mass: float, formula: str | None = None,
                    tol_ppm: float = 5.0) -> dict:
    """N presence from a given formula (exact) or from formula enumeration."""
    if formula and isinstance(formula, str) and formula.strip():
        nN = _count_N(formula)
        if nN is not None:
            return {"N_status": "present" if nN > 0 else "absent",
                    "N_frac_formulas": 1.0 if nN > 0 else 0.0,
                    "N_formula_candidates": 1, "Best_formula": formula.strip(),
                    "Best_formula_ppm": round(_ppm(neutral_mass, _F(formula.strip())), 2),
                    "N_count_best": nN,
                    "N_parity": "odd" if nN % 2 else "even",
                    "N_source": "given formula"}
    if neutral_mass <= 0 or neutral_mass > 2000:
        return {"N_status": "not evaluated", "N_frac_formulas": np.nan,
                "N_formula_candidates": 0, "Best_formula": "", "Best_formula_ppm": np.nan,
                "N_count_best": np.nan, "N_parity": "", "N_source": "mass out of range"}
    cands = enumerate_formulas(neutral_mass, tol_ppm=tol_ppm)
    if not cands:
        return {"N_status": "no formula", "N_frac_formulas": np.nan,
                "N_formula_candidates": 0, "Best_formula": "", "Best_formula_ppm": np.nan,
                "N_count_best": np.nan, "N_parity": "", "N_source": "enumeration"}
    frac = float(np.mean([c["N"] > 0 for c in cands]))
    status = ("present" if frac == 1.0 else "likely" if frac >= 0.8
              else "possible" if frac > 0 else "absent")
    parities = {c["N"] % 2 for c in cands}
    best = cands[0]
    return {"N_status": status, "N_frac_formulas": round(frac, 3),
            "N_formula_candidates": len(cands), "Best_formula": best["formula"],
            "Best_formula_ppm": round(best["ppm"], 2), "N_count_best": best["N"],
            "N_parity": ("odd" if 1 in parities else "even") if len(parities) == 1 else "mixed",
            "N_source": "enumeration"}


# ══════════════════════════════════════════════════════════════════════════
# 2. WHAT KIND OF N COMPOUND? — diagnostic logic
# ══════════════════════════════════════════════════════════════════════════

@dataclass
class NClass:
    n_class: str = ""
    subclass: str = ""
    name: str = ""
    level: str = ""
    mass_error_ppm: float = np.nan
    evidence: list[str] = field(default_factory=list)
    alternatives: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"N_class": self.n_class, "N_subclass": self.subclass,
                "N_candidate": self.name, "N_level": self.level,
                "N_mass_error_ppm": (round(self.mass_error_ppm, 2)
                                     if not np.isnan(self.mass_error_ppm) else np.nan),
                "N_evidence": "; ".join(self.evidence),
                "N_alternatives": "; ".join(self.alternatives[:6])}


def _has(mz_obs: np.ndarray, target: float) -> tuple[bool, float]:
    if len(mz_obs) == 0:
        return False, np.nan
    d = np.abs(mz_obs - target)
    i = int(np.argmin(d))
    return bool(d[i] <= _win(target, FRAG_TOL_PPM, FRAG_TOL_DA_FLOOR)), float(mz_obs[i])


def _base_ions(mz_obs, polarity: str) -> list[tuple[str, float]]:
    """Which nucleobase ions (BH2+ or [B-H]-) are present in MS2."""
    hits = []
    for name, b in BASE_MASS.items():
        ion = b + PROTON if polarity == "pos" else b - PROTON
        ok, _ = _has(mz_obs, ion)
        if ok:
            hits.append((name, ion))
    return hits


def _neutral_loss(prec_ion: float, mz_obs, loss: float) -> bool:
    return _has(mz_obs, prec_ion - loss)[0]


def library_hits(neutral_mass: float) -> list[dict]:
    w = _win(neutral_mass, PREC_TOL_PPM, PREC_TOL_DA_FLOOR)
    idx = np.where(np.abs(_LIB_MASSES - neutral_mass) <= w)[0]
    hits = [dict(LIBRARY[i], ppm=_ppm(neutral_mass, LIBRARY[i]["mass"])) for i in idx]
    hits.sort(key=lambda h: abs(h["ppm"]))
    return hits


def _nucleo_logic(neutral, prec_ion, mz_obs, polarity) -> NClass | None:
    """Nucleoside / nucleotide by fragment logic (works for modified ones too)."""
    bases = _base_ions(mz_obs, polarity)
    if not bases:
        return None
    ev, cls, sub = [], "", ""
    for bname, bion in bases:
        b = BASE_MASS[bname]
        for loss, c, s in ((RIBOSE_P, "Nucleotide_RNA", "NMP"),
                           (DEOXYRIBOSE_P, "Nucleotide_DNA", "dNMP"),
                           (RIBOSE, "Nucleoside_RNA", "ribonucleoside"),
                           (DEOXYRIBOSE, "Nucleoside_DNA", "deoxyribonucleoside")):
            if abs((neutral - b) - loss) <= _win(neutral, PREC_TOL_PPM, PREC_TOL_DA_FLOOR):
                ev.append(f"{bname} ion {bion:.4f} + neutral loss {loss:.4f} ({s})")
                cls, sub = c, f"{s}; base={bname}"
                break
        if cls:
            break
    if not cls:
        # Larger nucleotide (NDP/NTP, dinucleotide cofactors...) — base ion + phosphate evidence
        phos = []
        if polarity == "pos":
            for lname, l in (("H3PO4", H3PO4), ("HPO3", HPO3)):
                if _neutral_loss(prec_ion, mz_obs, l):
                    phos.append(f"neutral loss {lname}")
        else:
            for lname, ion in (("PO3-", 78.95905), ("H2PO4-", 96.96962)):
                if _has(mz_obs, ion)[0]:
                    phos.append(f"{lname} ion")
        if phos:
            cls, sub = "Nucleotide_unspecified", f"base={bases[0][0]}"
            ev.append(f"{bases[0][0]} ion {bases[0][1]:.4f} + " + ", ".join(phos))
        else:
            return None
    return NClass(n_class=cls, subclass=sub, name="", level="2b", evidence=ev,
                  alternatives=[b for b, _ in bases[1:]])


def _oligo_logic(neutral, mz_obs, polarity, max_len: int = 6) -> NClass | None:
    """Short DNA/RNA oligonucleotides (2–max_len nt, 5'-OH/3'-OH or 5'-P)."""
    bases = _base_ions(mz_obs, polarity)
    w = _win(neutral, PREC_TOL_PPM, PREC_TOL_DA_FLOOR)
    found = []
    for tag, res in _OLIGO_RES.items():
        codes = sorted(res)
        for n in range(2, max_len + 1):
            for comp in itertools.combinations_with_replacement(codes, n):
                core = sum(res[c] for c in comp) - HPO3 + H2O     # 5'-OH, 3'-OH
                for term, extra in (("5'-OH", 0.0), ("5'-P", HPO3)):
                    if abs(core + extra - neutral) <= w:
                        found.append((tag, "".join(comp), term, _ppm(neutral, core + extra)))
    if not found:
        return None
    base_codes = {NUCLEOBASES[b][1] for b, _ in bases if b in NUCLEOBASES}
    # MS2 ladder: differences between fragments equal to a residue mass
    ladder = 0
    if len(mz_obs) > 1:
        all_res = {**{f"r{c}": m for c, m in _OLIGO_RES["RNA"].items()},
                   **{f"d{c}": m for c, m in _OLIGO_RES["DNA"].items()}}
        mz_sorted = np.sort(mz_obs)
        for i in range(len(mz_sorted)):
            for j in range(i + 1, len(mz_sorted)):
                d = mz_sorted[j] - mz_sorted[i]
                if any(abs(d - m) <= _win(m, FRAG_TOL_PPM, FRAG_TOL_DA_FLOOR) for m in all_res.values()):
                    ladder += 1
    scored = []
    for tag, comp, term, ppm in found:
        support = len(set(comp) & base_codes)
        scored.append((support, -abs(ppm), tag, comp, term, ppm))
    scored.sort(reverse=True)
    support, _, tag, comp, term, ppm = scored[0]
    if support == 0 and ladder == 0:
        return None          # mass-only oligo calls are too promiscuous
    ev = [f"composition {comp} ({tag}, {term}) at {ppm:.1f} ppm"]
    if support:
        ev.append(f"base ions: {', '.join(sorted(set(comp) & base_codes))}")
    if ladder:
        ev.append(f"{ladder} MS2 residue-mass ladder step(s)")
    level = "2b" if (support and ladder) else "3"
    alts = [f"{c} ({t}, {te})" for _s, _p, t, c, te, _pp in scored[1:]]
    return NClass(n_class=f"Oligonucleotide_{tag}", subclass=f"{len(comp)}-mer, {term}",
                  name=f"composition {comp}", level=level, mass_error_ppm=ppm,
                  evidence=ev, alternatives=alts)


def _aa_fragment_evidence(prec_ion, mz_obs, polarity) -> list[str]:
    ev = []
    if polarity == "pos":
        for lname, l in (("HCOOH (immonium)", HCOOH), ("NH3", NH3), ("H2O", H2O)):
            if _neutral_loss(prec_ion, mz_obs, l):
                ev.append(f"neutral loss {lname}")
    else:
        for lname, l in (("CO2", _F("CO2")), ("NH3", NH3)):
            if _neutral_loss(prec_ion, mz_obs, l):
                ev.append(f"neutral loss {lname}")
    return ev


def _deriv_peptide_logic(neutral, prec_ion, mz_obs, polarity,
                         n_min: int = 2, n_max: int = 6) -> NClass | None:
    """Modified short peptides. Requires MS2 support (b+Δ / y coverage or marker)."""
    if polarity != "pos" or len(mz_obs) == 0:
        return None
    from linear_denovo import compositions_for_linear_mass, all_permutations_linear
    from linear_peptide_scoring import b_ions, y_ions
    w = _win(neutral, PREC_TOL_PPM, PREC_TOL_DA_FLOOR)
    mods = [
        ("pyroGlu (from Gln)", -PYROGLU_FROM_Q, "Q", [("pGlu immonium", 84.04439)]),
        ("pyroGlu (from Glu)", -PYROGLU_FROM_E, "E", [("pGlu immonium", 84.04439)]),
        ("N-acetyl", ACETYL, "", []),
        ("Amadori (fructosyl)", HEXOSE_AMADORI, "", [("loss 3H2O+HCHO", None)]),
        ("Met-oxidised", OXIDATION, "M", [("loss CH4SO", None)]),
    ]
    def _light_score(seq, b_shift, y_shift):
        """Fraction of b/y matched + number of matched ions that carry the
        modification (the only ions that can tell a derivative from an
        unmodified peptide sharing the same y-ion suffixes)."""
        bs, ys = b_ions(seq), y_ions(seq)
        tb = [b + b_shift(i) for i, b in enumerate(bs)]
        ty = [y + y_shift(i) for i, y in enumerate(ys)]
        hit_b = [_has(mz_obs, t)[0] for t in tb]
        hit_y = [_has(mz_obs, t)[0] for t in ty]
        n_mod = sum(h for h, i in zip(hit_b, range(len(tb))) if b_shift(i) != 0) + \
            sum(h for h, i in zip(hit_y, range(len(ty))) if y_shift(i) != 0)
        theo = hit_b + hit_y
        return (float(np.mean(theo)) if theo else 0.0), int(n_mod)

    # Baseline: how well does an UNMODIFIED peptide of this mass explain MS2?
    unmod_cov = 0.0
    for comp in compositions_for_linear_mass(neutral, n_min=n_min, n_max=n_max, tol=w,
                                             allowed_aa=STANDARD_AA, max_results=40):
        for seq in all_permutations_linear(comp, max_perms=60):
            unmod_cov = max(unmod_cov, _light_score(seq, lambda i: 0.0, lambda i: 0.0)[0])

    best: tuple | None = None
    for mod_name, delta, need, markers in mods:
        base_mass = neutral - delta
        comps = compositions_for_linear_mass(base_mass, n_min=n_min, n_max=n_max,
                                             tol=w, allowed_aa=STANDARD_AA, max_results=40)
        comps = [c for c in comps if (not need or need in c)]
        if not comps:
            continue
        mk = []
        for lab, ion in markers:
            if lab == "loss 3H2O+HCHO":
                if _neutral_loss(prec_ion, mz_obs, 3 * H2O + _F("CH2O")) or \
                   _neutral_loss(prec_ion, mz_obs, HEXOSE_AMADORI):
                    mk.append("Amadori neutral loss (162.05 or 84.02)")
            elif lab == "loss CH4SO":
                if _neutral_loss(prec_ion, mz_obs, _F("CH4SO")):
                    mk.append("neutral loss CH4SO (MetO)")
            elif ion is not None and _has(mz_obs, ion)[0]:
                mk.append(lab)
        for comp in comps:
            for seq in all_permutations_linear(comp, max_perms=60):
                if mod_name.startswith("pyroGlu") and seq[0] != need:
                    continue
                if mod_name == "Met-oxidised":
                    pos = seq.index("M"); L = len(seq)
                    bsh = lambda i, pos=pos: OXIDATION if i >= pos else 0.0
                    ysh = lambda i, pos=pos, L=L: OXIDATION if L - 1 - i <= pos else 0.0
                else:                                   # N-terminal modifications
                    bsh = lambda i, d=delta: d
                    ysh = lambda i: 0.0
                cov, n_mod = _light_score(seq, bsh, ysh)
                key = (cov + 0.1 * n_mod + 0.25 * len(mk), cov, n_mod, mod_name, seq, mk)
                if best is None or key[0] > best[0]:
                    best = key
    if best is None:
        return None
    _score, cov, n_mod, mod_name, seq, mk = best
    # Derivative needs modification-specific evidence: >=2 matched ions that
    # carry the mass shift, or a diagnostic marker; AND it must explain the
    # spectrum clearly better than any unmodified peptide of the same mass.
    if not (n_mod >= 2 or mk) or cov < 0.3 or cov < unmod_cov + 0.10:
        return None
    level = "2b" if (n_mod >= 2 and mk and cov >= 0.4) else "3"
    ev = [f"{mod_name} {seq}: b/y coverage {cov:.0%}, {n_mod} ion(s) carrying the shift "
          f"(best unmodified: {unmod_cov:.0%})"] + mk
    return NClass(n_class="Peptide_derivative", subclass=mod_name,
                  name=f"{mod_name.split(' ')[0]}-{seq}", level=level, evidence=ev)


def _gamma_glu_logic(prec_ion, mz_obs, peptide_seq: str) -> list[str]:
    """gamma-glutamyl peptides: 130.0499 (pGlu+H / gammaGlu marker) + loss of 129.0426."""
    ev = []
    if peptide_seq and "E" in peptide_seq[:1]:
        if _has(mz_obs, 130.04987)[0]:
            ev.append("130.0499 ion (gamma-Glu marker)")
        if _neutral_loss(prec_ion, mz_obs, 129.04259):
            ev.append("neutral loss 129.0426 (gamma-Glu)")
    return ev


def _dkp_logic(neutral, mz_obs) -> NClass | None:
    """Cyclic dipeptide = residue_i + residue_j (no water)."""
    w = _win(neutral, PREC_TOL_PPM, PREC_TOL_DA_FLOOR)
    from mass_utils import immonium_ions
    pairs = []
    for a, b in itertools.combinations_with_replacement(STANDARD_AA, 2):
        m = RESIDUE_MASS[a] + RESIDUE_MASS[b]
        if abs(m - neutral) <= w:
            imm = immonium_ions(a + b)
            hits = [k for k, v in imm.items() if _has(mz_obs, v)[0]]
            pairs.append((len(hits), a + b, _ppm(neutral, m), hits))
    if not pairs:
        return None
    pairs.sort(key=lambda t: (-t[0], abs(t[2])))
    nh, pair, ppm, hits = pairs[0]
    if nh == 0:
        return None
    return NClass(n_class="Diketopiperazine", subclass="cyclic dipeptide",
                  name=f"cyclo({AA_NAMES[pair[0]]}-{AA_NAMES[pair[1]]})",
                  level="3", mass_error_ppm=ppm,
                  evidence=[f"immonium ions: {', '.join(map(str, hits))}"],
                  alternatives=[f"cyclo({p[1]})" for p in pairs[1:]])


def classify_nitrogen(neutral_mass: float, adduct: str, charge: int,
                      mz_obs: np.ndarray, int_obs: np.ndarray,
                      formula: str | None = None,
                      peptide_seq: str | None = None) -> dict:
    """
    Full N triage for one feature. `peptide_seq` is the top 2-10 AA call
    from WineFeatureTriage's scoring tier (or None).
    Returns a flat dict ready to merge into the feature table.
    """
    mz_obs = np.asarray(mz_obs, dtype=float)
    pol = polarity_of(adduct)
    prec_ion = protonated_equivalent(neutral_mass, pol)
    ns = nitrogen_status(neutral_mass, formula)
    res: NClass | None = None

    # 0) Peptide from the scoring tier — only check gamma-Glu bonding
    if peptide_seq:
        gg = _gamma_glu_logic(prec_ion, mz_obs, peptide_seq)
        # 130.0499 is also the b1 ion of an alpha-linked N-terminal Glu, and
        # the 129.0426 loss also gives its y(n-1): MS2 alone cannot tell
        # gamma from alpha, so this is a flag, not a class change.
        res = NClass(n_class="Peptide",
                     subclass=("linear 2-10 AA; N-term Glu: gamma-Glu possible "
                               "(not distinguishable from alpha by MS2)") if gg
                     else "linear 2-10 AA",
                     name=peptide_seq, level="2b",
                     evidence=["a/b/y/immonium scoring tier"] + gg)

    # 1) Exact-mass library + class-specific MS2 evidence
    if res is None:
        hits = library_hits(neutral_mass)
        if hits:
            h = hits[0]
            ev, lvl = [f"exact mass {h['ppm']:.1f} ppm"], "3"
            cls = h["class"]
            if cls.startswith(("Nucleoside", "Nucleotide", "Nucleobase")):
                nl = _nucleo_logic(neutral_mass, prec_ion, mz_obs, pol)
                if nl and nl.n_class.startswith(("Nucleoside", "Nucleotide")):
                    # isobars (adenosine/deoxyguanosine, AMP/dGMP): let MS2 pick
                    base = nl.subclass.split("base=")[-1]
                    code = NUCLEOBASES.get(base, ("", "modified"))[1]
                    for x in hits:
                        if x["class"] == nl.n_class and x["subclass"] == code:
                            h = x; cls = x["class"]; break
                if nl and nl.n_class.split("_")[0] == cls.split("_")[0]:
                    ev += nl.evidence; lvl = "2b"
                elif cls == "Nucleobase" and _base_ions(mz_obs, pol):
                    ev.append("base ion"); lvl = "3"
            elif cls in ("Amino_acid", "Amino_acid_derivative"):
                fe = _aa_fragment_evidence(prec_ion, mz_obs, pol)
                if cls == "Amino_acid_derivative" and h["subclass"] == "Amadori":
                    if _neutral_loss(prec_ion, mz_obs, HEXOSE_AMADORI) or \
                       _neutral_loss(prec_ion, mz_obs, 3 * H2O + _F("CH2O")):
                        fe.append("Amadori neutral loss")
                if fe:
                    ev += fe; lvl = "2b" if len(fe) >= 2 or "immonium" in fe[0] or \
                        "Amadori" in fe[-1] else "3"
            elif cls == "Biogenic_amine":
                if _neutral_loss(prec_ion, mz_obs, NH3):
                    ev.append("neutral loss NH3"); lvl = "2b"
            alts = [f"{x['name']} ({x['class']})" for x in hits if x is not h]
            # isobaric note: adenosine / deoxyguanosine, AMP / dGMP
            res = NClass(n_class=cls, subclass=str(h["subclass"]), name=h["name"],
                         level=lvl, mass_error_ppm=h["ppm"], evidence=ev, alternatives=alts)

    # 2) Fragment logic for nucleosides/nucleotides not in the library
    if res is None:
        res = _nucleo_logic(neutral_mass, prec_ion, mz_obs, pol)
    # 3) Oligonucleotides
    if res is None and 500 < neutral_mass < 2200:
        res = _oligo_logic(neutral_mass, mz_obs, pol)
    # 4) Peptide derivatives and DKPs
    if res is None and 150 < neutral_mass < 900:
        res = _deriv_peptide_logic(neutral_mass, prec_ion, mz_obs, pol)
    if res is None and 110 < neutral_mass < 420:
        res = _dkp_logic(neutral_mass, mz_obs)
    # 5) Anything else with N
    if res is None and ns["N_status"] in ("present", "likely"):
        res = NClass(n_class="N_compound_unclassified", level="4",
                     evidence=[f"N {ns['N_status']} ({ns['N_status'] and ns['N_source']})"])

    out = dict(ns)
    out["Polarity"] = pol
    out.update((res or NClass()).as_dict())
    return out


# Classes that are allowed to replace the mass-window family label
OVERRIDE_CLASSES = {
    "Nucleobase", "Nucleoside_RNA", "Nucleoside_DNA", "Nucleotide_RNA",
    "Nucleotide_DNA", "Nucleotide_unspecified", "Oligonucleotide_RNA",
    "Oligonucleotide_DNA", "Amino_acid", "Amino_acid_derivative",
    "Peptide_derivative", "Diketopiperazine", "Biogenic_amine",
}


# ══════════════════════════════════════════════════════════════════════════
# SELF-TEST + EXAMPLE TABLE
# ══════════════════════════════════════════════════════════════════════════

def _example_features() -> list[dict]:
    """Synthetic features with realistic diagnostic MS2 for each class."""
    P = PROTON
    from linear_peptide_scoring import b_ions, y_ions
    from mass_utils import immonium_ions
    ex = []

    def row(name, neutral, frags, adduct="[M+H]+", expected=""):
        mz = neutral + ADDUCT_SHIFT[adduct]
        ex.append({"name": name, "neutral": neutral, "mz": round(mz, 5), "adduct": adduct,
                   "frags": frags, "expected": expected})

    A, G = BASE_MASS["adenine"], BASE_MASS["guanine"]
    C_, U = BASE_MASS["cytosine"], BASE_MASS["uracil"]
    row("adenine", A, [(A + P - NH3, 30)], expected="Nucleobase")
    row("adenosine", A + RIBOSE, [(A + P, 100)], expected="Nucleoside_RNA")
    row("deoxyguanosine (isobar of adenosine)", G + DEOXYRIBOSE, [(G + P, 100)],
        expected="Nucleoside_DNA")
    row("deoxycytidine", C_ + DEOXYRIBOSE, [(C_ + P, 100)], expected="Nucleoside_DNA")
    row("AMP", A + RIBOSE + HPO3, [(A + P, 100), (A + RIBOSE + HPO3 + P - H3PO4, 20)],
        expected="Nucleotide_RNA")
    row("N6-methyladenosine", BASE_MASS["methyl-adenine"] + RIBOSE,
        [(BASE_MASS["methyl-adenine"] + P, 100)], expected="Nucleoside_RNA")
    dinuc = _OLIGO_RES["RNA"]["A"] + _OLIGO_RES["RNA"]["U"] - HPO3 + H2O
    row("ApU dinucleotide", dinuc, [(A + P, 60), (U + P, 40), (dinuc + P - _OLIGO_RES["RNA"]["U"], 30),
                                    (dinuc + P - _OLIGO_RES["RNA"]["U"] - _OLIGO_RES["RNA"]["A"] + 400, 1)],
        expected="Oligonucleotide_RNA")
    phe = RESIDUE_MASS["F"] + H2O
    row("Phe", phe, [(phe + P - HCOOH, 100), (phe + P - NH3, 30)], expected="Amino_acid")
    ac_leu = RESIDUE_MASS["L"] + H2O + ACETYL
    row("N-acetyl-Leu", ac_leu, [(ac_leu + P - HCOOH, 50), (ac_leu + P - H2O, 40)],
        expected="Amino_acid_derivative")
    tyr = _F("C8H11NO")
    row("tyramine", tyr, [(tyr + P - NH3, 100)], expected="Biogenic_amine")
    seq = "QLL"
    pg = sum(RESIDUE_MASS[a] for a in seq) + H2O - NH3
    frags = [(b - NH3, 50) for b in b_ions(seq)] + [(y, 60) for y in y_ions(seq)] + [(84.04439, 80)]
    row("pGlu-Leu-Leu", pg, frags, expected="Peptide_derivative")
    dkp = RESIDUE_MASS["P"] + RESIDUE_MASS["F"]
    row("cyclo(Pro-Phe)", dkp, [(v, 50) for v in immonium_ions("PF").values()],
        expected="Diketopiperazine")
    row("AMP [M-H]-", A + RIBOSE + HPO3, [(A - P, 100), (78.95905, 40), (96.96962, 20)],
        adduct="[M-H]-", expected="Nucleotide_RNA")
    row("glucose (no N)", _F("C6H12O6"), [(_F("C6H12O6") + P - H2O, 50)], expected="")
    return ex


def write_example_table(path: str = "Nitrogen_Example.xlsx") -> str:
    """Same column layout as generate_template.py, blind (no annotations)."""
    import pandas as pd
    rows = []
    for i, e in enumerate(_example_features(), 1):
        rows.append({
            "Feature_ID": f"N_{i:04d}", "RT_min": round(0.8 + 0.6 * i, 2),
            "m/z": e["mz"], "Adduct": e["adduct"], "Charge": 1, "CCS_A2": np.nan,
            "MS_Fragments (mz:intensity)": ";".join(f"{m:.4f}:{int(x * 100)}" for m, x in e["frags"]),
            "Compound_name": "", "Sequence_peptide": "", "Annotation_level": "",
        })
    pd.DataFrame(rows).to_excel(path, sheet_name="Features", index=False)
    return path


def _self_test() -> int:
    fails = 0
    print(f"{'feature':24s} {'expected':24s} {'got':24s} lvl  N_status")
    for e in _example_features():
        mz = np.array([f for f, _ in e["frags"]]); it = np.array([x for _, x in e["frags"]])
        r = classify_nitrogen(e["neutral"], e["adduct"], 1, mz, it)
        got = r["N_class"]
        ok = (got == e["expected"]) or (not e["expected"] and got in ("", "N_compound_unclassified"))
        fails += (not ok)
        print(f"{e['name']:24s} {e['expected'] or '(none)':24s} {got or '(none)':24s} "
              f"{r['N_level']:4s} {r['N_status']}{'' if ok else '   <-- FAIL'}")
    print(f"\n{'ALL OK' if not fails else f'{fails} FAIL(S)'}")
    return fails


if __name__ == "__main__":
    import sys
    if "--make-example" in sys.argv:
        print("wrote", write_example_table())
    sys.exit(_self_test())
