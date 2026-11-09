"""Skill: VCF validation and preprocessing checks."""
from __future__ import annotations

from pathlib import Path

from . import BaseSkill, Evidence, SkillResult, register
from ..vcf import read_header


class VcfValidationSkill(BaseSkill):
    name = "vcf_validation"
    description = "Validates VCF file format, genome build, and sample column presence."
    version = "1.0"

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            vcf_path: str
            sample_id: str
            role: str
        Outputs:
            valid: bool
            build: str | None
            samples_found: list[str]
            issues: list[str]
        """
        r = self._start()
        vcf_path = inputs.get("vcf_path")
        sample_id = inputs.get("sample_id")
        role = inputs.get("role", "unknown")
        issues = []
        try:
            hdr = read_header(Path(vcf_path))
            build = hdr.guess_build()
            if build == "GRCh37":
                issues.append(f"{role}: GRCh37 input detected — pipeline requires GRCh38")
            if build is None:
                issues.append(f"{role}: genome build not stated in VCF header — assumed GRCh38")
            if sample_id not in hdr.samples:
                issues.append(f"{role}: sample '{sample_id}' not found in {Path(vcf_path).name}")
            r.output = {
                "valid": not any("GRCh37" in i for i in issues) and sample_id in hdr.samples,
                "build": build,
                "samples_found": list(hdr.samples),
                "issues": issues,
            }
            r.evidence.append(Evidence(
                source="VCF header", key=str(vcf_path),
                value={"build": build, "samples": len(hdr.samples)},
                confidence="high",
            ))
            r.warnings.extend(issues)
            self._finish(r, r.output["valid"])
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {"valid": False, "issues": [str(exc)]}
            self._finish(r, False)
        return r


register(VcfValidationSkill())
