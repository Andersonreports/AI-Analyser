"""Skill: ACMG/AMP criteria evaluation with evidence provenance tracking."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from .. import acmg as acmg_mod
from ..resources import kb as load_kb


class AcmgEvaluationSkill(BaseSkill):
    name = "acmg_evaluation"
    description = (
        "Evaluates ACMG/AMP criteria using the Tavtigian 2020 Bayesian points system. "
        "Evidence-based and deterministic. Tracks provenance of every criterion."
    )
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            candidates: list[dict]   — variant dicts with models, gene, etc.
            case_type: str
            parentage_confirmed: bool
        Outputs:
            classified: list[dict]   — with acmg dict added
            classification_summary: dict   — counts per class
            audit_items: list[str]   — ACMG self-audit flags
            total: int
        """
        r = self._start()
        try:
            kb = load_kb()
            candidates = inputs.get("candidates", [])
            case_type = inputs.get("case_type", "single")
            parentage = inputs.get("parentage_confirmed", False)
            classified: list[dict] = []
            counts: dict[str, int] = {}
            all_audit: list[str] = []

            for v in candidates:
                g = kb.gene(v["gene"])
                acmg_result = acmg_mod.evaluate(v, g, case_type, parentage)
                v = dict(v, acmg=acmg_result)
                classified.append(v)
                cls = acmg_result["classification"]
                counts[cls] = counts.get(cls, 0) + 1
                for criterion in acmg_result["criteria"]:
                    r.evidence.append(Evidence(
                        source=f"ACMG {criterion['code']}_{criterion['strength']}",
                        key=v["key"],
                        value=criterion["points"],
                        confidence="high",
                        note=criterion["reason"][:120] if criterion.get("reason") else None,
                    ))
                for audit_note in acmg_result.get("audit", []):
                    all_audit.append(f"{v['gene']} {v.get('hgvsc')}: {audit_note}")

            r.output = {
                "classified": classified,
                "classification_summary": counts,
                "audit_items": all_audit,
                "total": len(classified),
            }
            if all_audit:
                r.warnings.extend(all_audit)
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {
                "classified": [],
                "classification_summary": {},
                "audit_items": [],
                "total": 0,
            }
            self._finish(r, False)
        return r


register(AcmgEvaluationSkill())
