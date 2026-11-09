"""Skill: CNV calling using CNVkit on a BAM file."""
from __future__ import annotations

from pathlib import Path

from . import BaseSkill, Evidence, SkillResult, register
from ..cnv import cnvkit_available, run_cnvkit, parse_cnv_calls, cnv_report_text


class CnvAnalysisSkill(BaseSkill):
    name = "cnv_analysis"
    description = "Calls CNVs from a BAM file using CNVkit (flat reference, no matched normal required)."
    version = "1.0"
    dependencies = ["cnvkit"]

    def check_dependencies(self) -> list[str]:
        return [] if cnvkit_available() else ["cnvkit"]

    def run(self, inputs: dict) -> SkillResult:
        """
        Inputs:
            bam_path: str             — absolute path to BAM file on this server
            work_dir: str
            log_file: str
            role: str                 — e.g. "proband"
            sex: str | None
        Outputs:
            cnv_calls: list[dict]
            cnv_text: str
            significant_count: int
            uncertain_count: int
            cnvkit_available: bool
        """
        r = self._start()
        bam = inputs.get("bam_path")
        avail = cnvkit_available()
        if not bam or not Path(bam).exists():
            r.output = {
                "cnv_calls": [], "cnv_text": "",
                "cnvkit_available": avail,
                "significant_count": 0, "uncertain_count": 0,
            }
            r.warnings.append("No BAM path provided or file not found — CNV analysis skipped")
            self._finish(r, True)
            return r
        try:
            work = Path(inputs["work_dir"])
            log_file = Path(inputs["log_file"])
            role = inputs.get("role", "proband")
            sex = inputs.get("sex")
            call_cns = run_cnvkit(Path(bam), work, log_file, role)
            calls = parse_cnv_calls(call_cns, sex) if call_cns else []
            text = cnv_report_text(calls)
            sig = sum(1 for c in calls if c.significance == "likely_significant")
            unc = sum(1 for c in calls if c.significance == "uncertain")
            r.output = {
                "cnv_calls": [c.to_dict() for c in calls],
                "cnv_text": text,
                "significant_count": sig,
                "uncertain_count": unc,
                "cnvkit_available": True,
            }
            for c in calls[:5]:
                r.evidence.append(Evidence(
                    source="CNVkit (flat reference WES)",
                    key=c.key,
                    value={"type": c.var_type, "cn": c.cn, "size_kb": c.size_kb},
                    confidence="medium" if c.significance == "likely_significant" else "low",
                    note=c.significance,
                ))
            r.log.append(f"CNVkit: {len(calls)} calls ({sig} likely significant, {unc} uncertain)")
            self._finish(r, True)
        except Exception as exc:
            r.errors.append(str(exc))
            r.output = {
                "cnv_calls": [], "cnv_text": "",
                "cnvkit_available": avail,
                "significant_count": 0, "uncertain_count": 0,
            }
            self._finish(r, False)
        return r


register(CnvAnalysisSkill())
