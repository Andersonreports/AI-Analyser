"""Skill: Mitochondrial variant analysis.

Wraps wes/mito.py classify_from_fields() to produce a structured MitoResult
from the variants already extracted from the VCF.  This is a purely additive
analysis step — it never modifies the nuclear coding-variant candidates.

Mitochondrial variants are NOT classified with the standard ACMG/AMP framework
(which assumes diploid Mendelian inheritance).  Instead this skill uses:
  1. A curated list of confirmed-pathogenic mtDNA point mutations (KNOWN_PATHOGENIC
     in mito.py) with disease labels and minimum heteroplasmy thresholds.
  2. Heteroplasmy level from the variant caller's AD field.
  3. Near-homoplasmic non-known variants are flagged as likely haplogroup markers.
  4. All remaining variants are classified VUS with a recommendation to cross-check
     against MITOMAP (mitomap.org).
"""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from ..mito import MitoFinding, analyse as mito_analyse


class MitoAnalysisSkill(BaseSkill):
    name = "mito_analysis"
    description = (
        "Classifies mitochondrial (chrMT) variants against known pathogenic mtDNA "
        "mutations using heteroplasmy level, with MITOMAP-consistent categories."
    )
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]   — full variant pool including MT variants
        Outputs:
            mito_findings: list[dict]
            mito_flag: str         — POSITIVE | INCONCLUSIVE | NEGATIVE | NOT_PERFORMED
            pathogenic_count: int
            vus_count: int
            mito_total: int
        """
        r = self._start()
        try:
            variants = inputs.get("variants", [])
            mt_variants = [v for v in variants if v.get("chrom") == "MT"]

            mito_result = mito_analyse(mt_variants)

            findings_dicts = []
            for f in mito_result.findings:
                findings_dicts.append({
                    "pos": f.pos,
                    "ref": f.ref,
                    "alt": f.alt,
                    "gene": f.gene,
                    "hgvsc": f.hgvsc,
                    "heteroplasmy": round(f.heteroplasmy, 3) if f.heteroplasmy is not None else None,
                    "classification": f.classification,
                    "disease": f.disease,
                    "note": f.note,
                    "is_mito": True,
                })

            pathogenic = sum(1 for f in mito_result.findings if f.classification == "Pathogenic")
            vus = sum(1 for f in mito_result.findings if f.classification == "Uncertain Significance")

            r.output = {
                "mito_findings": findings_dicts,
                "mito_flag": mito_result.flag,
                "pathogenic_count": pathogenic,
                "vus_count": vus,
                "mito_total": len(mito_result.findings),
            }

            for f in mito_result.findings:
                confidence = "high" if f.classification == "Pathogenic" else "low"
                r.evidence.append(Evidence(
                    source="MITOMAP curated pathogenic mutations",
                    key=f"MT:{f.pos}{f.ref}>{f.alt}",
                    value={"classification": f.classification, "disease": f.disease,
                           "heteroplasmy": f.heteroplasmy},
                    confidence=confidence,
                    note=f.note[:120] if f.note else None,
                ))

            if not mito_result.data_available:
                r.log.append("Mito analysis: no MT variants found in this case.")
                r.warnings.append(
                    "No mitochondrial variants were detected. If a mtDNA disorder "
                    "is suspected, consider dedicated mtDNA sequencing."
                )
            elif pathogenic:
                r.log.append(
                    f"Mito analysis: {pathogenic} confirmed-pathogenic mtDNA variant(s) "
                    f"identified. Flag: {mito_result.flag}."
                )
            else:
                r.log.append(
                    f"Mito analysis: {len(mito_result.findings)} finding(s) ({vus} VUS). "
                    f"Flag: {mito_result.flag}."
                )

            self._finish(r, True)

        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {
                "mito_findings": [], "mito_flag": "NOT_PERFORMED",
                "pathogenic_count": 0, "vus_count": 0, "mito_total": 0,
            }
            self._finish(r, False)
        return r


register(MitoAnalysisSkill())
