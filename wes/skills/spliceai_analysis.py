"""Skill: SpliceAI splice impact analysis from VEP-annotated variants."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register


class SpliceAISkill(BaseSkill):
    name = "spliceai_analysis"
    description = "Analyses SpliceAI delta scores for splice impact from VEP-annotated variants."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]
        Outputs:
            splice_summary: dict[key, {score, tier}]
            high_impact_count: int
            moderate_impact_count: int
            assessed_count: int
        """
        r = self._start()
        try:
            variants = inputs.get("variants", [])
            summary: dict[str, dict] = {}
            high, moderate = 0, 0
            for v in variants:
                sai = v.get("spliceai")
                if sai is None:
                    continue
                if sai >= 0.5:
                    tier = "high"
                    high += 1
                elif sai >= 0.2:
                    tier = "moderate"
                    moderate += 1
                else:
                    tier = "low"
                summary[v["key"]] = {"score": sai, "tier": tier, "gene": v.get("gene")}
                if tier in ("high", "moderate"):
                    r.evidence.append(Evidence(
                        source="SpliceAI (via VEP)",
                        key=v["key"],
                        value=sai,
                        confidence="high" if tier == "high" else "medium",
                        note=f"SpliceAI delta score {sai:.2f} ({tier} splice impact)",
                    ))
            r.output = {
                "splice_summary": summary,
                "high_impact_count": high,
                "moderate_impact_count": moderate,
                "assessed_count": len(summary),
            }
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {}
            self._finish(r, False)
        return r


register(SpliceAISkill())
