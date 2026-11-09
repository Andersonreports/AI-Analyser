"""Skill: HPO phenotype extraction and gene-phenotype matching."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from ..resources import kb as load_kb
from ..phenotype import extract_from_text, validate_terms, gene_score


class HpoMatchingSkill(BaseSkill):
    name = "hpo_matching"
    description = "Extracts HPO terms from clinical text and scores gene-phenotype similarity."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            clinical_text: str
            manual_hpo: list[dict]  — {id, name, excluded}
            genes: list[str]        — genes to score (optional)
        Outputs:
            hpo_terms: list[dict]
            gene_scores: dict[str, {score, matches}]
            matched_count: int
            active_terms: int
        """
        r = self._start()
        try:
            kb = load_kb()
            text = inputs.get("clinical_text", "")
            manual = inputs.get("manual_hpo", [])
            genes = inputs.get("genes", [])

            terms = list(manual)
            if text:
                local_terms = extract_from_text(kb, text)
                terms.extend(local_terms)
                r.log.append(f"Direct text matching: {len(local_terms)} terms found")

            validated = validate_terms(kb, terms)
            hpo_ids = [t["id"] for t in validated if not t.get("excluded")]

            gene_scores: dict[str, dict] = {}
            for sym in genes:
                score, matches = gene_score(kb, hpo_ids, sym)
                gene_scores[sym] = {"score": score, "matches": matches[:3]}

            r.output = {
                "hpo_terms": validated,
                "gene_scores": gene_scores,
                "matched_count": len(validated),
                "active_terms": len(hpo_ids),
            }
            for t in validated[:5]:
                r.evidence.append(Evidence(
                    source="HPO ontology",
                    key=t["id"],
                    value=t["name"],
                    confidence="high" if not t.get("excluded") else "low",
                    note="excluded" if t.get("excluded") else None,
                ))
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {"hpo_terms": [], "gene_scores": {}, "matched_count": 0, "active_terms": 0}
            self._finish(r, False)
        return r


register(HpoMatchingSkill())
