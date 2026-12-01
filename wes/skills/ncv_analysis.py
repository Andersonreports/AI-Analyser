"""Skill: Non-coding variant (NCV) analysis.

Analyses the full variant pool for potentially significant non-coding variants:
  - Deep intronic cryptic splice variants (SpliceAI ≥ 0.2)
  - 5′/3′ UTR variants (CADD ≥ 20 or PAS disruption)
  - Upstream/promoter variants (CADD ≥ 20) in known disease genes
  - ClinVar P/LP non-coding variants

Results are additive — coding-variant candidates are unchanged.
"""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from ..ncv import NcvFinding, analyse as ncv_analyse, ncv_report_text
from ..resources import kb as load_kb


class NcvAnalysisSkill(BaseSkill):
    name = "ncv_analysis"
    description = (
        "Analyses non-coding variants (deep intronic SpliceAI-flagged, 5′/3′ UTR, "
        "promoter, ClinVar non-coding P/LP) for potential functional significance."
    )
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]      — full variant pool (coding + non-coding)
            hpo_ids: list[str]        — active patient HPO term IDs
            candidates: list[dict]    — top-ranked coding candidates (for gene context)
        Outputs:
            ncv_findings: list[dict]
            ncv_report_text: str
            cryptic_splice_count: int
            utr_count: int
            promoter_count: int
            clinvar_noncoding_count: int
            ncv_total: int
            priority_genes_checked: list[str]
        """
        r = self._start()
        try:
            variants = inputs.get("variants", [])
            hpo_ids = inputs.get("hpo_ids", [])
            candidates = inputs.get("candidates", [])

            # Build phenotype-relevant gene set from HPO matching
            kb = load_kb()
            hpo_genes: set[str] = set()
            if hpo_ids:
                hpo_set = set(hpo_ids)
                for sym, g in kb.genes.items():
                    if g.hpo & hpo_set:
                        hpo_genes.add(sym)

            top_candidate_genes = {v["gene"] for v in candidates[:20]}

            # Run NCV analysis
            result = ncv_analyse(variants, hpo_genes=hpo_genes,
                                 top_candidate_genes=top_candidate_genes)
            text = ncv_report_text(result)

            r.output = {
                "ncv_findings": [f.to_dict() for f in result.findings],
                "ncv_report_text": text,
                "cryptic_splice_count": result.cryptic_splice_count,
                "utr_count": result.utr_count,
                "promoter_count": result.promoter_count,
                "clinvar_noncoding_count": result.clinvar_noncoding_count,
                "ncv_total": result.total,
                "priority_genes_checked": sorted(hpo_genes | top_candidate_genes),
            }

            for f in result.findings[:10]:
                r.evidence.append(Evidence(
                    source=f"NCV ({f.ncv_category})",
                    key=f.variant_key,
                    value={"spliceai": f.spliceai, "cadd": f.cadd, "class": f.ncv_class},
                    confidence=(
                        "high" if f.ncv_class == "likely_pathogenic"
                        else "medium" if f.ncv_class == "possibly_pathogenic"
                        else "low"
                    ),
                    note=f.summary[:120],
                ))

            if result.total:
                r.log.append(
                    f"NCV analysis: {result.total} non-coding finding(s) — "
                    f"{result.cryptic_splice_count} cryptic splice, "
                    f"{result.utr_count} UTR, "
                    f"{result.promoter_count} promoter, "
                    f"{result.clinvar_noncoding_count} ClinVar non-coding"
                )
            else:
                r.log.append("NCV analysis: no significant non-coding variants identified.")

            self._finish(r, True)

        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {
                "ncv_findings": [], "ncv_report_text": "",
                "cryptic_splice_count": 0, "utr_count": 0,
                "promoter_count": 0, "clinvar_noncoding_count": 0,
                "ncv_total": 0, "priority_genes_checked": [],
            }
            self._finish(r, False)
        return r


register(NcvAnalysisSkill())
