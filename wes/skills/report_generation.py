"""Skill: Report generation — combines analysis results into a structured report draft."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register


class ReportGenerationSkill(BaseSkill):
    name = "report_generation"
    description = "Generates a structured report draft from analysis results."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            case_type: str
            candidates: list[dict]
            rule_flag: dict
            hpo_terms: list[dict]
            qc: dict
            secondary: dict
            carrier: list[dict]
        Outputs:
            draft: dict   — {flag, findings, summary_line, source}
            reportable_count: int
            flag: str
        """
        r = self._start()
        try:
            from ..pipeline import draft_from_rules

            candidates = inputs.get("candidates", [])
            rule_flag = inputs.get("rule_flag") or {"flag": "NEGATIVE", "keys": [], "reason": ""}
            secondary = inputs.get("secondary", {})
            carrier = inputs.get("carrier", [])

            pool: dict[str, dict] = {}
            for v in candidates:
                pool[v["key"]] = v
            for vs in secondary.values():
                for v in vs:
                    pool.setdefault(v["key"], v)
            for v in carrier:
                pool.setdefault(v["key"], v)

            # Build a minimal Case-like object for draft_from_rules
            case_type = inputs.get("case_type", "single")

            class _FakeCase:
                results = {
                    "rule_flag": rule_flag,
                    "candidates": candidates,
                    "secondary": secondary,
                    "carrier": carrier,
                }

            draft = draft_from_rules(_FakeCase(), pool)
            reportable = sum(1 for f in draft.get("findings", []) if f.get("include"))

            r.output = {
                "draft": draft,
                "reportable_count": reportable,
                "flag": draft.get("flag"),
                "source": "rules",
            }
            r.evidence.append(Evidence(
                source="Rule-based draft",
                key="report",
                value=draft.get("flag"),
                confidence="high",
            ))
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {"draft": {}, "reportable_count": 0, "flag": None}
            self._finish(r, False)
        return r


register(ReportGenerationSkill())
