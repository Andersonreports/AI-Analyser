"""Skill: Variant prioritization combining phenotype, ACMG classification and inheritance."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from ..analysis import (
    carrier_findings,
    couple_analysis,
    prioritise,
    rule_based_flag,
    secondary_findings,
)
from ..resources import kb as load_kb


class VariantPrioritizationSkill(BaseSkill):
    name = "variant_prioritization"
    description = "Ranks candidate variants by phenotype fit, ACMG classification and inheritance."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]
            case_type: str
            hpo_ids: list[str]
            sexes: dict[role, sex]
            affected: dict[role, bool]
            parentage_confirmed: bool
            assumed_ref_roles: list[str]
            consent_secondary: bool
            consent_carrier: bool
        Outputs:
            candidates: list[dict]   — ranked with rank_score, rank
            secondary: dict[role, list]
            carrier: list[dict]
            couple: dict
            rule_flag: dict
            top_candidate_count: int
        """
        r = self._start()
        try:
            kb = load_kb()
            variants = inputs.get("variants", [])
            case_type = inputs.get("case_type", "single")
            hpo_ids = inputs.get("hpo_ids", [])
            sexes = inputs.get("sexes", {})
            affected = inputs.get("affected", {})
            parentage = inputs.get("parentage_confirmed", False)
            assumed = set(inputs.get("assumed_ref_roles", []))
            primary_role = "partner1" if case_type == "couple" else "proband"
            candidates: list[dict] = []
            secondary: dict = {}
            carrier: list[dict] = []
            couple: dict = {}

            if case_type == "couple":
                couple = couple_analysis(variants, kb, sexes)
                flag = rule_based_flag("couple", [], couple, bool(hpo_ids))
            else:
                candidates = prioritise(variants, case_type, kb, hpo_ids, sexes,
                                        affected, parentage, assumed)
                flag = rule_based_flag(case_type, candidates, None, bool(hpo_ids))

            if inputs.get("consent_secondary"):
                roles = ["partner1", "partner2"] if case_type == "couple" else [primary_role]
                secondary = {
                    role: secondary_findings(variants, kb, role, sexes.get(role), case_type)
                    for role in roles
                }

            if inputs.get("consent_carrier") and case_type != "couple":
                carrier = carrier_findings(variants, kb, primary_role, sexes.get(primary_role),
                                           case_type)

            top5 = candidates[:5]
            for v in top5:
                r.evidence.append(Evidence(
                    source="Variant prioritization",
                    key=v["key"],
                    value={
                        "rank": v.get("rank"),
                        "score": v.get("rank_score"),
                        "classification": v.get("acmg", {}).get("classification"),
                    },
                    confidence="high" if v.get("acmg", {}).get("short") in ("P", "LP") else "medium",
                ))

            r.output = {
                "candidates": candidates,
                "secondary": secondary,
                "carrier": carrier,
                "couple": couple,
                "rule_flag": flag,
                "top_candidate_count": min(5, len(candidates)),
            }
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {
                "candidates": [],
                "secondary": {},
                "carrier": [],
                "couple": {},
                "rule_flag": {},
                "top_candidate_count": 0,
            }
            self._finish(r, False)
        return r


register(VariantPrioritizationSkill())
