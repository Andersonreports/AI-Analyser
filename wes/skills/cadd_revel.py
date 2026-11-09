"""Skill: CADD and REVEL functional prediction analysis."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register


class CaddRevelSkill(BaseSkill):
    name = "cadd_revel"
    description = "Analyses CADD and REVEL functional prediction scores from VEP-annotated variants."
    version = "1.0"

    # ClinGen-calibrated REVEL thresholds (Pejaver et al. 2022)
    REVEL_PATHOGENIC_STRONG = 0.932
    REVEL_PATHOGENIC_MODERATE = 0.773
    REVEL_PATHOGENIC_SUPPORTING = 0.644
    REVEL_BENIGN_STRONG = 0.016
    REVEL_BENIGN_MODERATE = 0.183
    REVEL_BENIGN_SUPPORTING = 0.290
    # CADD PHRED >=15 is above average deleteriousness; >=20 high impact
    CADD_HIGH = 20.0
    CADD_MODERATE = 15.0

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]
        Outputs:
            revel_summary: dict[key, {score, tier}]
            cadd_summary: dict[key, {score, tier}]
            high_impact_missense: list[str]   — variant keys
            revel_assessed: int
            cadd_assessed: int
        """
        r = self._start()
        try:
            variants = inputs.get("variants", [])
            revel_summary: dict[str, dict] = {}
            cadd_summary: dict[str, dict] = {}
            high_impact: list[str] = []

            for v in variants:
                vtype = v.get("vtype")
                revel = v.get("revel")
                cadd = v.get("cadd")

                if revel is not None and vtype == "missense":
                    if revel >= self.REVEL_PATHOGENIC_STRONG:
                        tier = "pathogenic_strong"
                    elif revel >= self.REVEL_PATHOGENIC_MODERATE:
                        tier = "pathogenic_moderate"
                    elif revel >= self.REVEL_PATHOGENIC_SUPPORTING:
                        tier = "pathogenic_supporting"
                    elif revel <= self.REVEL_BENIGN_STRONG:
                        tier = "benign_strong"
                    elif revel <= self.REVEL_BENIGN_MODERATE:
                        tier = "benign_moderate"
                    elif revel <= self.REVEL_BENIGN_SUPPORTING:
                        tier = "benign_supporting"
                    else:
                        tier = "uncertain"
                    revel_summary[v["key"]] = {"score": revel, "tier": tier, "gene": v.get("gene")}
                    if tier.startswith("pathogenic"):
                        r.evidence.append(Evidence(
                            source="REVEL (via VEP)",
                            key=v["key"],
                            value=revel,
                            confidence="high" if tier == "pathogenic_strong" else "medium",
                            note=f"ClinGen {tier} threshold (Pejaver et al. 2022)",
                        ))

                if cadd is not None:
                    if cadd >= self.CADD_HIGH:
                        ctier = "high"
                    elif cadd >= self.CADD_MODERATE:
                        ctier = "moderate"
                    else:
                        ctier = "low"
                    cadd_summary[v["key"]] = {"score": cadd, "tier": ctier, "gene": v.get("gene")}
                    if ctier == "high" and v["key"] not in high_impact:
                        high_impact.append(v["key"])
                        r.evidence.append(Evidence(
                            source="CADD (via VEP)",
                            key=v["key"],
                            value=cadd,
                            confidence="medium",
                            note=f"CADD PHRED {cadd:.1f} (high deleteriousness)",
                        ))

            r.output = {
                "revel_summary": revel_summary,
                "cadd_summary": cadd_summary,
                "high_impact_missense": high_impact,
                "revel_assessed": len(revel_summary),
                "cadd_assessed": len(cadd_summary),
            }
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {}
            self._finish(r, False)
        return r


register(CaddRevelSkill())
