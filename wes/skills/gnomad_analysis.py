"""Skill: gnomAD population allele frequency analysis on candidate variants."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register

GRPMAX_POPS = ("AFR", "AMR", "EAS", "NFE", "SAS")


class GnomadAnalysisSkill(BaseSkill):
    name = "gnomad_analysis"
    description = "Analyses gnomAD v4.1 population allele frequencies from VEP-annotated variants."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            variants: list[dict]   — variant dicts with pop_af, gnomad_exome_af, etc.
        Outputs:
            frequency_summary: dict[key, {pop_af, pop, category, gnomad_exome_af, gnomad_genome_af}]
            rare_count: int
            absent_count: int
            common_count: int
            low_frequency_count: int
            total: int
        """
        r = self._start()
        try:
            variants = inputs.get("variants", [])
            summary: dict[str, dict] = {}
            rare, absent, common, low_freq = 0, 0, 0, 0
            for v in variants:
                af = v.get("pop_af")
                pop = v.get("pop_af_pop", "")
                if af is None:
                    cat = "absent"
                    absent += 1
                elif af > 0.05:
                    cat = "common"
                    common += 1
                elif af > 0.001:
                    cat = "low-frequency"
                    low_freq += 1
                else:
                    cat = "rare"
                    rare += 1
                summary[v["key"]] = {
                    "pop_af": af,
                    "pop": pop,
                    "category": cat,
                    "gnomad_exome_af": v.get("gnomad_exome_af"),
                    "gnomad_genome_af": v.get("gnomad_genome_af"),
                }
            r.output = {
                "frequency_summary": summary,
                "rare_count": rare,
                "absent_count": absent,
                "common_count": common,
                "low_frequency_count": low_freq,
                "total": len(variants),
            }
            r.evidence.append(Evidence(
                source="gnomAD v4.1 exome+genome (via VEP)",
                key="population_frequency",
                value={"rare": rare, "absent": absent, "common": common, "low_frequency": low_freq},
                confidence="high",
            ))
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {}
            self._finish(r, False)
        return r


register(GnomadAnalysisSkill())
