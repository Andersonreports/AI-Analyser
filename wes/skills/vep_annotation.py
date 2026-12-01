"""Skill: VEP annotation audit — reports which tools/plugins were used, never re-runs."""
from __future__ import annotations

from . import BaseSkill, Evidence, SkillResult, register
from ..annotate import tools_available


class VepAnnotationSkill(BaseSkill):
    name = "vep_annotation"
    description = "Audits VEP annotation: reports tool availability and which plugins were active."
    version = "1.1"
    dependencies = []  # no hard deps — REST fallback covers missing local VEP

    def run(self, inputs: dict) -> SkillResult:
        """
        Checks which annotation tools are available and reports the annotation method used.
        Does NOT re-run annotation — the pipeline has already annotated the variants.

        Outputs:
            tools_available: dict
            plugins_used: list[str]
            annotation_method: "local_vep" | "rest_api" | "unknown"
        """
        r = self._start()
        avail = tools_available()
        plugins_used = [k for k in ("clinvar", "alphamissense", "revel", "spliceai", "cadd")
                        if avail.get(k)]

        if avail.get("vep") and avail.get("vep_cache"):
            method = "local_vep"
        else:
            method = "rest_api"
            r.warnings.append(
                "Local VEP or its cache is not installed — annotation was performed via "
                "Ensembl VEP REST API. Install VEP + cache for REVEL, CADD and SpliceAI scores."
            )

        r.output = {
            "tools_available": avail,
            "plugins_used": plugins_used,
            "annotation_method": method,
        }
        r.evidence.append(Evidence(
            source="VEP annotation audit",
            key="annotation_method",
            value={"method": method, "plugins": plugins_used, "tools": avail},
            confidence="high",
        ))
        r.log.append(f"Annotation method: {method}  |  plugins active: {plugins_used or 'none (REST API)'}")
        self._finish(r, True)
        return r


register(VepAnnotationSkill())
