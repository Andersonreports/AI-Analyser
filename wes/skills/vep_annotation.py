"""Skill: VEP annotation pipeline (bcftools normalise + VEP annotate)."""
from __future__ import annotations

from pathlib import Path

from . import BaseSkill, Evidence, SkillResult, register
from ..annotate import prepare_case_vcf, tools_available, SampleInput


class VepAnnotationSkill(BaseSkill):
    name = "vep_annotation"
    description = "Normalises VCF with bcftools and annotates with Ensembl VEP offline."
    version = "1.0"
    dependencies = ["bcftools", "vep", "vep_cache"]

    def check_dependencies(self) -> list[str]:
        avail = tools_available()
        return [name for name, ok in avail.items() if not ok and name in ("bcftools", "vep", "vep_cache")]

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            sample_inputs: list of {role, vcf_path, sample_id}
            work_dir: str
            log_file: str
        Outputs:
            annotated_vcf: str   — path to annotated VCF
            tools_available: dict
            plugins_used: list[str]
        """
        r = self._start()
        missing = self.check_dependencies()
        if missing:
            r.warnings.append(f"Missing dependencies: {missing}")
        try:
            si_list = [SampleInput(s["role"], Path(s["vcf_path"]), s["sample_id"])
                       for s in inputs["sample_inputs"]]
            work = Path(inputs["work_dir"])
            log_file = Path(inputs["log_file"])
            annotated = prepare_case_vcf(si_list, work, log_file)
            avail = tools_available()
            plugins_used = [k for k in ("clinvar", "alphamissense", "revel", "spliceai", "cadd")
                            if avail.get(k)]
            r.output = {
                "annotated_vcf": str(annotated),
                "tools_available": avail,
                "plugins_used": plugins_used,
            }
            r.evidence.append(Evidence(
                source="Ensembl VEP 116 (offline)",
                key=str(annotated),
                value={"plugins": plugins_used},
                confidence="high",
            ))
            r.log.append(f"VEP plugins active: {plugins_used}")
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {"annotated_vcf": None}
            self._finish(r, False)
        return r


register(VepAnnotationSkill())
