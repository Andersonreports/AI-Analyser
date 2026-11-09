"""Skill: ClinVar clinical significance evidence extraction from annotated variants."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from ..variants import established_pathogenic


class ClinvarEvidenceSkill(BaseSkill):
    name = "clinvar_evidence"
    description = "Extracts ClinVar clinical significance from VEP-annotated variants."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]
        Outputs:
            clinvar_summary: dict[key, {sig, stars, disease, category, is_established}]
            pathogenic_count: int
            vus_count: int
            benign_count: int
            conflicting_count: int
        """
        r = self._start()
        try:
            variants = inputs.get("variants", [])
            summary: dict[str, dict] = {}
            p_count, vus_count, b_count, conf_count = 0, 0, 0, 0
            for v in variants:
                cat = v.get("clinvar_category")
                if not cat:
                    continue
                entry = {
                    "sig": v.get("clinvar_sig"),
                    "stars": v.get("clinvar_stars"),
                    "disease": v.get("clinvar_disease"),
                    "category": cat,
                    "is_established": established_pathogenic(v),
                    "clinvar_id": v.get("clinvar_id"),
                }
                summary[v["key"]] = entry
                if cat in ("P", "LP", "P/LP"):
                    p_count += 1
                    r.evidence.append(Evidence(
                        source=f"ClinVar ({v.get('clinvar_stars', 0)}★)",
                        key=v["key"],
                        value=v.get("clinvar_sig"),
                        confidence="high" if (v.get("clinvar_stars") or 0) >= 2 else "medium",
                        note=v.get("clinvar_disease"),
                    ))
                elif cat == "VUS":
                    vus_count += 1
                elif cat in ("B", "LB"):
                    b_count += 1
                elif cat == "conflicting":
                    conf_count += 1
            r.output = {
                "clinvar_summary": summary,
                "pathogenic_count": p_count,
                "vus_count": vus_count,
                "benign_count": b_count,
                "conflicting_count": conf_count,
            }
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {}
            self._finish(r, False)
        return r


register(ClinvarEvidenceSkill())
