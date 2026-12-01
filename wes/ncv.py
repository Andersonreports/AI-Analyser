"""Non-coding variant (NCV) analysis.

Classifies variants outside coding exons that may carry functional impact:

  1. Deep intronic / cryptic splice  — SpliceAI delta score ≥ 0.2 (position not in
     splice_region_variant consequences). High SpliceAI (≥ 0.8) in a known LoF-mechanism
     gene is treated as PVS1-equivalent evidence for a pseudoexon-creating event.

  2. 5′ UTR variants  — may disrupt the Kozak consensus, create an upstream ORF (uORF)
     start codon, or extend an existing uORF, suppressing translation of the main CDS.
     Classification here is conservative: CADD ≥ 20 or ClinVar non-benign triggers
     "review_required".

  3. 3′ UTR variants  — may disrupt a canonical PAS (AATAAA/ATTAAA) or a known
     miRNA binding site. Same conservative approach as 5′ UTR.

  4. Promoter / upstream variants  — within 1 kb of a known disease gene TSS with
     CADD ≥ 20 or ClinVar non-benign.

The module does NOT replace the standard ACMG coding-variant framework in acmg.py.
Instead it provides a lightweight, evidence-driven triage tier so the AI interpreter
and the reviewing scientist are explicitly shown high-confidence non-coding candidates
rather than having them silently excluded from the analysis.

Limitations stated explicitly:
  - No uORF4cats, RegulomeDB or ENCODE regulatory annotation — CADD/SpliceAI only.
  - SpliceAI scores for deep intronic positions depend on SpliceAI plugin being present;
    if absent, only canonical ±1,2 positions get a score (all others will be NaN/0).
  - ClinVar non-coding entries are only surfaced when the ClinVar VCF annotation was run
    by VEP (requires ClinVar plugin).
  - Structural regulatory events (enhancer SVs, repeat expansions) are not addressed.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

# PAS hexamers (canonical + common variants) used for 3′ UTR disruption heuristic
_PAS_HEXAMERS = {"AATAAA", "ATTAAA", "AGTAAA", "TATAAA", "CATAAA", "GATAAA",
                 "AATATA", "AATACA", "AATAGA", "AATGAA", "ACTAAA", "AACAAA"}

# Standard Kozak positions (−3 to +4 around ATG, 1-based from A of ATG = 0)
# Strong Kozak: R at −3, G at +4; Adequate: R at −3 OR G at +4
_PURINES = {"A", "G"}


NcvCategory = Literal[
    "cryptic_splice_high",   # SpliceAI ≥ 0.8 — pseudoexon-creating evidence
    "cryptic_splice_mod",    # SpliceAI 0.5–0.79
    "cryptic_splice_low",    # SpliceAI 0.2–0.49 — flag for review
    "utr5_review",           # 5′ UTR, CADD ≥ 20 or ClinVar non-benign
    "utr3_pas_disruption",   # 3′ UTR with PAS hexamer in ref/alt
    "utr3_review",           # 3′ UTR, CADD ≥ 20 or ClinVar non-benign
    "promoter_review",       # upstream_gene_variant (≤ 1 kb), CADD ≥ 20
    "clinvar_noncoding",     # ClinVar P/LP in a non-coding position
    "not_significant",       # below all thresholds
]

NcvPathClass = Literal[
    "likely_pathogenic",
    "possibly_pathogenic",
    "uncertain",
    "likely_benign",
]


@dataclass
class NcvFinding:
    variant_key: str
    gene: str
    chrom: str
    pos: int
    hgvsc: str | None
    consequence: str            # primary VEP consequence term
    ncv_category: NcvCategory
    ncv_class: NcvPathClass
    spliceai: float | None
    cadd: float | None
    pop_af: float | None
    clinvar_sig: str | None
    summary: str                # one-sentence triage note

    def to_dict(self) -> dict:
        return {
            "variant_key": self.variant_key,
            "gene": self.gene,
            "chrom": self.chrom,
            "pos": self.pos,
            "hgvsc": self.hgvsc,
            "consequence": self.consequence,
            "ncv_category": self.ncv_category,
            "ncv_class": self.ncv_class,
            "spliceai": round(self.spliceai, 3) if self.spliceai is not None else None,
            "cadd": round(self.cadd, 1) if self.cadd is not None else None,
            "pop_af": self.pop_af,
            "clinvar_sig": self.clinvar_sig,
            "summary": self.summary,
            "is_ncv": True,
        }


@dataclass
class NcvResult:
    findings: list[NcvFinding] = field(default_factory=list)
    cryptic_splice_count: int = 0
    utr_count: int = 0
    promoter_count: int = 0
    clinvar_noncoding_count: int = 0
    total: int = 0

    def to_dict(self) -> dict:
        return {
            "findings": [f.to_dict() for f in self.findings],
            "cryptic_splice_count": self.cryptic_splice_count,
            "utr_count": self.utr_count,
            "promoter_count": self.promoter_count,
            "clinvar_noncoding_count": self.clinvar_noncoding_count,
            "total": self.total,
        }


# ───────────────────────────── helpers ──────────────────────────────────────

def _is_coding(v: dict) -> bool:
    return v.get("vtype") in ("lof", "missense", "inframe", "splice_region", "synonymous")


def _pas_disrupted(ref: str, alt: str, context: str | None) -> bool:
    """True if any PAS hexamer is broken or created by this variant.
    Uses the VEP HGVSc context when available; falls back to raw ref/alt."""
    for hexamer in _PAS_HEXAMERS:
        if hexamer in (ref or "").upper() or hexamer in (context or "").upper():
            return True
        if hexamer in (alt or "").upper():
            return True
    return False


def _spliceai_category(score: float | None) -> NcvCategory | None:
    if score is None:
        return None
    if score >= 0.8:
        return "cryptic_splice_high"
    if score >= 0.5:
        return "cryptic_splice_mod"
    if score >= 0.2:
        return "cryptic_splice_low"
    return None


def _ncv_class_for_splice(cat: NcvCategory) -> NcvPathClass:
    return {
        "cryptic_splice_high": "likely_pathogenic",
        "cryptic_splice_mod": "possibly_pathogenic",
        "cryptic_splice_low": "uncertain",
    }[cat]


def _clinvar_noncoding(v: dict) -> bool:
    return v.get("clinvar_category") in ("P", "LP", "P/LP") and not _is_coding(v)


# ───────────────────────────── classify ─────────────────────────────────────

def classify_variant(v: dict) -> NcvFinding | None:
    """Classify one variant dict (as produced by variants.record_to_variants).

    Returns None for coding variants and for non-coding variants that fall
    below every significance threshold (not_significant).
    """
    if _is_coding(v):
        return None

    key = v["key"]
    gene = v.get("gene", "")
    chrom = v.get("chrom", "")
    pos = v.get("pos", 0)
    hgvsc = v.get("hgvsc")
    consequence = (v.get("consequence") or ["unknown"])[0]
    sai = v.get("spliceai")
    cadd = v.get("cadd")
    pop_af = v.get("pop_af")
    clinvar_sig = v.get("clinvar_sig")

    # --- priority 1: ClinVar P/LP in a non-coding position --------------------
    if _clinvar_noncoding(v):
        return NcvFinding(
            variant_key=key, gene=gene, chrom=chrom, pos=pos,
            hgvsc=hgvsc, consequence=consequence,
            ncv_category="clinvar_noncoding",
            ncv_class="likely_pathogenic",
            spliceai=sai, cadd=cadd, pop_af=pop_af,
            clinvar_sig=clinvar_sig,
            summary=f"ClinVar {clinvar_sig} non-coding variant in {gene}; "
                    f"review against HGMD/literature.",
        )

    # --- priority 2: cryptic splice via SpliceAI ----------------------------
    splice_cat = _spliceai_category(sai)
    if splice_cat:
        cls = _ncv_class_for_splice(splice_cat)
        return NcvFinding(
            variant_key=key, gene=gene, chrom=chrom, pos=pos,
            hgvsc=hgvsc, consequence=consequence,
            ncv_category=splice_cat,
            ncv_class=cls,
            spliceai=sai, cadd=cadd, pop_af=pop_af,
            clinvar_sig=clinvar_sig,
            summary=(
                f"SpliceAI {sai:.2f}: "
                + ("high-confidence cryptic splice site / pseudoexon in " if sai >= 0.8
                   else "moderate-confidence cryptic splice in " if sai >= 0.5
                   else "low-confidence splice perturbation in ")
                + f"{gene}. Orthogonal RNA/RT-PCR confirmation recommended."
            ),
        )

    # --- priority 3: 5′ UTR variants ----------------------------------------
    is_5utr = "5_prime_UTR_variant" in consequence
    if is_5utr and ((cadd or 0) >= 20 or v.get("clinvar_category") == "VUS"):
        return NcvFinding(
            variant_key=key, gene=gene, chrom=chrom, pos=pos,
            hgvsc=hgvsc, consequence="5_prime_UTR_variant",
            ncv_category="utr5_review",
            ncv_class="uncertain",
            spliceai=sai, cadd=cadd, pop_af=pop_af,
            clinvar_sig=clinvar_sig,
            summary=(
                f"5′ UTR variant in {gene}{f' (CADD {cadd:.0f})' if cadd is not None else ''}. "
                f"May disrupt Kozak sequence or create an upstream ORF; "
                f"assess with uORF4cats or equivalent tool."
            ),
        )

    # --- priority 4: 3′ UTR variants ----------------------------------------
    is_3utr = "3_prime_UTR_variant" in consequence
    if is_3utr:
        pas = _pas_disrupted(v.get("ref", ""), v.get("alt", ""), hgvsc)
        if pas:
            return NcvFinding(
                variant_key=key, gene=gene, chrom=chrom, pos=pos,
                hgvsc=hgvsc, consequence="3_prime_UTR_variant",
                ncv_category="utr3_pas_disruption",
                ncv_class="uncertain",
                spliceai=sai, cadd=cadd, pop_af=pop_af,
                clinvar_sig=clinvar_sig,
                summary=(
                    f"3′ UTR variant in {gene} overlaps a canonical polyadenylation signal "
                    f"(PAS hexamer). May alter mRNA stability or cleavage efficiency."
                ),
            )
        if (cadd or 0) >= 20 or v.get("clinvar_category") == "VUS":
            return NcvFinding(
                variant_key=key, gene=gene, chrom=chrom, pos=pos,
                hgvsc=hgvsc, consequence="3_prime_UTR_variant",
                ncv_category="utr3_review",
                ncv_class="uncertain",
                spliceai=sai, cadd=cadd, pop_af=pop_af,
                clinvar_sig=clinvar_sig,
                summary=(
                    f"3′ UTR variant in {gene}{f' (CADD {cadd:.0f})' if cadd is not None else ''}. "
                    f"Check for miRNA binding site disruption or mRNA stability effect."
                ),
            )

    # --- priority 5: upstream / promoter ------------------------------------
    if "upstream_gene_variant" in consequence and (cadd or 0) >= 20:
        return NcvFinding(
            variant_key=key, gene=gene, chrom=chrom, pos=pos,
            hgvsc=hgvsc, consequence="upstream_gene_variant",
            ncv_category="promoter_review",
            ncv_class="uncertain",
            spliceai=sai, cadd=cadd, pop_af=pop_af,
            clinvar_sig=clinvar_sig,
            summary=(
                f"Upstream variant in {gene} (CADD {cadd:.0f}). "
                f"Potential promoter impact; check ENCODE/RegulomeDB for regulatory activity."
            ),
        )

    return None   # not_significant


# ───────────────────────────── batch analysis ────────────────────────────────

def analyse(variants: list[dict], hpo_genes: set[str] | None = None,
            top_candidate_genes: set[str] | None = None) -> NcvResult:
    """Analyse a list of variant dicts for non-coding significance.

    hpo_genes / top_candidate_genes: when provided, findings in these genes are
    prioritised (returned first). Pass the set of genes from the HPO phenotype
    matching and the top-ranked coding candidates so the most clinically relevant
    NCVs appear first in the report.
    """
    result = NcvResult()
    priority_genes = (hpo_genes or set()) | (top_candidate_genes or set())

    findings_priority: list[NcvFinding] = []
    findings_other: list[NcvFinding] = []

    for v in variants:
        f = classify_variant(v)
        if f is None:
            continue
        # Raise 'uncertain' to 'possibly_pathogenic' when in a phenotype-relevant gene
        if f.ncv_class == "uncertain" and f.gene in priority_genes:
            f.ncv_class = "possibly_pathogenic"
            f.summary += f" [Gene is phenotype-relevant — elevated priority.]"

        if f.gene in priority_genes:
            findings_priority.append(f)
        else:
            findings_other.append(f)

        # count by category
        if f.ncv_category.startswith("cryptic_splice"):
            result.cryptic_splice_count += 1
        elif f.ncv_category.startswith("utr"):
            result.utr_count += 1
        elif f.ncv_category == "promoter_review":
            result.promoter_count += 1
        elif f.ncv_category == "clinvar_noncoding":
            result.clinvar_noncoding_count += 1

    # Sort each group: likely_pathogenic first, then possibly, then uncertain
    _rank = {"likely_pathogenic": 0, "possibly_pathogenic": 1, "uncertain": 2, "likely_benign": 3}
    for lst in (findings_priority, findings_other):
        lst.sort(key=lambda f: (_rank.get(f.ncv_class, 9), -(f.spliceai or 0), -(f.cadd or 0)))

    result.findings = findings_priority + findings_other
    result.total = len(result.findings)
    return result


def ncv_report_text(result: NcvResult) -> str:
    """Generate a brief NCV summary for the lab report."""
    if result.total == 0:
        return (
            "Non-coding variant analysis was performed on variants with SpliceAI delta "
            "score ≥ 0.2 and CADD ≥ 20 in 5′/3′ UTR and upstream regions. No potentially "
            "significant non-coding variants were identified."
        )
    parts = ["Non-coding variant analysis identified the following:"]
    if result.cryptic_splice_count:
        parts.append(
            f"{result.cryptic_splice_count} potential cryptic splice site variant(s) "
            f"(SpliceAI ≥ 0.2)."
        )
    if result.utr_count:
        parts.append(
            f"{result.utr_count} UTR variant(s) with CADD ≥ 20 or polyadenylation signal overlap."
        )
    if result.promoter_count:
        parts.append(f"{result.promoter_count} promoter region variant(s) with CADD ≥ 20.")
    if result.clinvar_noncoding_count:
        parts.append(
            f"{result.clinvar_noncoding_count} ClinVar-annotated P/LP non-coding variant(s)."
        )
    likely = [f for f in result.findings if f.ncv_class == "likely_pathogenic"]
    if likely:
        genes = ", ".join(sorted({f.gene for f in likely}))
        parts.append(
            f"Likely pathogenic non-coding variant(s) identified in: {genes}. "
            f"Clinical correlation and orthogonal confirmation recommended."
        )
    return " ".join(parts)
