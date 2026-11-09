"""Skill: Gene-disease association analysis using the knowledge base."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from ..resources import kb as load_kb


class GeneDiseaseSkill(BaseSkill):
    name = "gene_disease"
    description = "Retrieves gene-disease associations from HPO/OMIM via the knowledge base."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            genes: list[str]
            hpo_terms: list[str]   — active patient HPO IDs (optional, for scoring)
        Outputs:
            gene_info: dict[gene, {diseases, inheritance, loeuf, pli, clingen_hi, phenotype_score?}]
            genes_with_disease: int
            phenotype_relevant_genes: list[str]
        """
        r = self._start()
        try:
            from ..phenotype import gene_score
            genes = inputs.get("genes", [])
            # Accept either list of HPO ID strings or list of {id, name} dicts
            raw_hpo = inputs.get("hpo_terms", [])
            if raw_hpo and isinstance(raw_hpo[0], dict):
                hpo_ids = [t["id"] for t in raw_hpo if not t.get("excluded")]
            else:
                hpo_ids = list(raw_hpo)

            kb = load_kb()
            gene_info: dict[str, dict] = {}
            relevant: list[str] = []

            for sym in genes:
                g = kb.gene(sym)
                info = g.to_dict()
                if hpo_ids:
                    score, matches = gene_score(kb, hpo_ids, sym)
                    info["phenotype_score"] = score
                    info["top_matches"] = matches[:3]
                    if score >= 0.3:
                        relevant.append(sym)
                gene_info[sym] = info
                if g.diseases:
                    r.evidence.append(Evidence(
                        source="HPO/OMIM gene-disease associations",
                        key=sym,
                        value=[d["name"] for d in info["diseases"][:3]],
                        confidence="high",
                    ))

            r.output = {
                "gene_info": gene_info,
                "genes_with_disease": sum(1 for v in gene_info.values() if v.get("diseases")),
                "phenotype_relevant_genes": relevant,
            }
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {}
            self._finish(r, False)
        return r


register(GeneDiseaseSkill())
