"""Skill: Inheritance pattern analysis (AR, AD, XLR, de novo, compound-het, MT)."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from .. import inheritance as inh_mod
from ..resources import kb as load_kb


class InheritanceAnalysisSkill(BaseSkill):
    name = "inheritance_analysis"
    description = "Analyses inheritance patterns: AD, AR hom, AR compound-het, XLR/XLD, de novo, MT."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]
            case_type: str
            sexes: dict[role, sex]
            affected: dict[role, bool]
            assumed_ref_roles: list[str]
        Outputs:
            candidates: list[dict]   — with models, model_notes, comphet_partners
            models_found: list[str]
            de_novo_count: int
            comphet_genes: list[str]
            total_candidates: int
        """
        r = self._start()
        try:
            kb = load_kb()
            variants = inputs.get("variants", [])
            case_type = inputs.get("case_type", "single")
            sexes = inputs.get("sexes", {})
            affected = inputs.get("affected", {})
            assumed = set(inputs.get("assumed_ref_roles", []))

            candidates = inh_mod.analyse(variants, case_type, kb, sexes, affected, assumed)
            all_models: set[str] = set()
            for v in candidates:
                all_models |= set(v.get("models", []))
            de_novo = sum(
                1 for v in candidates
                if "de_novo" in v.get("models", []) or "XL_de_novo" in v.get("models", [])
            )
            comphet_genes = sorted({v["gene"] for v in candidates if "AR_comphet" in v.get("models", [])})

            r.output = {
                "candidates": candidates,
                "models_found": sorted(all_models),
                "de_novo_count": de_novo,
                "comphet_genes": comphet_genes,
                "total_candidates": len(candidates),
            }
            if de_novo:
                r.evidence.append(Evidence(
                    source="Inheritance analysis",
                    key="de_novo",
                    value=de_novo,
                    confidence="high" if case_type == "trio" else "medium",
                    note="parentage confirmed by QC" if case_type == "trio"
                    else "parentage not confirmed",
                ))
            if comphet_genes:
                r.evidence.append(Evidence(
                    source="Inheritance analysis",
                    key="AR_comphet",
                    value=comphet_genes,
                    confidence="medium",
                    note="Compound-heterozygous gene(s)",
                ))
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {
                "candidates": [],
                "models_found": [],
                "de_novo_count": 0,
                "comphet_genes": [],
                "total_candidates": 0,
            }
            self._finish(r, False)
        return r


register(InheritanceAnalysisSkill())
