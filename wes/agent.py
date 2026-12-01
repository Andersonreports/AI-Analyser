"""Autonomous analysis agent for genomic variant interpretation.

The agent plans and executes a skill-based analysis workflow. It is currently
deterministic — all decisions are rule-based. The architecture is designed so that
the plan() and evaluate_intermediate() methods can be replaced with LLM-based
reasoning in a future phase without changing the execution interface.

Agent lifecycle:
  1. plan()                 — Build an ordered list of AgentSteps from case metadata
  2. run()                  — Execute each step, capture results
  3. evaluate_intermediate() — After key steps, decide if additional steps are needed
  4. The agent records its full execution log (plan, results, decisions) for transparency
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from datetime import datetime, timezone

from .skills import get as get_skill, SkillResult

log = logging.getLogger(__name__)


@dataclass
class AgentStep:
    """A single step in the agent's execution plan."""
    step_id: str
    skill_name: str
    inputs: dict
    rationale: str                # why this step was selected
    phase: str                    # "phenotype" | "annotation" | "analysis" | "evaluation"
    result: dict | None = None    # serialised SkillResult once completed
    skipped: bool = False
    skip_reason: str = ""
    added_dynamically: bool = False   # True if added during intermediate evaluation


@dataclass
class AgentPlan:
    """The agent's execution plan for a case."""
    case_type: str
    case_id: int | None
    steps: list[AgentStep] = field(default_factory=list)
    reasoning: str = ""           # why this plan was chosen
    created_at: datetime = field(default_factory=lambda: datetime.now(timezone.utc))

    def to_dict(self) -> dict:
        return {
            "case_type": self.case_type,
            "case_id": self.case_id,
            "steps": [
                {
                    "step_id": s.step_id,
                    "skill": s.skill_name,
                    "phase": s.phase,
                    "rationale": s.rationale,
                    "skipped": s.skipped,
                    "skip_reason": s.skip_reason,
                    "added_dynamically": s.added_dynamically,
                    "result_summary": {
                        "success": s.result.get("success") if s.result else None,
                        "warnings": (s.result or {}).get("warnings", []),
                    } if s.result else None,
                }
                for s in self.steps
            ],
            "reasoning": self.reasoning,
            "created_at": self.created_at.isoformat(),
        }


class AnalysisAgent:
    """Deterministic genomic analysis orchestrator.

    Architecture note: plan() and evaluate_intermediate() use deterministic rules now.
    In a future phase, these can be replaced with an LLM reasoning call without
    changing the skill execution interface.
    """

    def __init__(self):
        self._step_counter = 0
        self.execution_log: list[dict] = []

    def _step_id(self, skill: str) -> str:
        self._step_counter += 1
        return f"step_{self._step_counter:02d}_{skill}"

    def plan(self, case_info: dict) -> AgentPlan:
        """Build an ordered execution plan based on case characteristics.

        Rule-based logic: selects and sequences skills based on case type,
        available tools, and clinical context.

        Future extension point: replace rule logic with an LLM call that
        receives case_info and returns a list of skill invocations.
        """
        self._step_counter = 0
        case_type = case_info.get("case_type", "single")
        has_history = bool(case_info.get("clinical_history", "").strip())
        has_hpo = bool(case_info.get("manual_hpo"))
        is_trio = case_type == "trio"
        is_couple = case_type == "couple"

        steps: list[AgentStep] = []
        reasoning_parts: list[str] = []

        # Phase 1: Phenotype — always run for single/trio; skip for couple
        if not is_couple:
            steps.append(AgentStep(
                step_id=self._step_id("hpo_matching"),
                skill_name="hpo_matching",
                inputs={},
                rationale="Extract HPO terms from clinical history to guide phenotype-driven ranking.",
                phase="phenotype",
            ))
            reasoning_parts.append("HPO phenotype matching scheduled.")

        # Phase 2: Annotation — always required
        steps.append(AgentStep(
            step_id=self._step_id("vep_annotation"),
            skill_name="vep_annotation",
            inputs={},
            rationale=(
                "Annotate VCF with VEP (gnomAD, ClinVar, AlphaMissense, SIFT, PolyPhen) "
                "+ optional REVEL/SpliceAI/CADD."
            ),
            phase="annotation",
        ))
        reasoning_parts.append("VEP annotation is mandatory.")

        # Phase 3: Analysis — inheritance + ACMG + prioritisation
        steps.append(AgentStep(
            step_id=self._step_id("inheritance_analysis"),
            skill_name="inheritance_analysis",
            inputs={},
            rationale=(
                f"Identify {case_type} inheritance patterns "
                "(AD/AR/XLR/de novo/comphet/MT)."
            ),
            phase="analysis",
        ))
        steps.append(AgentStep(
            step_id=self._step_id("acmg_evaluation"),
            skill_name="acmg_evaluation",
            inputs={},
            rationale="Apply ACMG/AMP Bayesian criteria to classified candidates.",
            phase="analysis",
        ))
        steps.append(AgentStep(
            step_id=self._step_id("variant_prioritization"),
            skill_name="variant_prioritization",
            inputs={},
            rationale="Rank candidates by phenotype fit, ACMG classification and inheritance.",
            phase="analysis",
        ))

        # Phase 4: Auxiliary evidence evaluation on ranked candidates
        steps.append(AgentStep(
            step_id=self._step_id("gnomad_analysis"),
            skill_name="gnomad_analysis",
            inputs={},
            rationale="Summarise population frequency distribution of candidates.",
            phase="evaluation",
        ))
        steps.append(AgentStep(
            step_id=self._step_id("clinvar_evidence"),
            skill_name="clinvar_evidence",
            inputs={},
            rationale="Retrieve and validate ClinVar clinical significance for candidates.",
            phase="evaluation",
        ))
        steps.append(AgentStep(
            step_id=self._step_id("cadd_revel"),
            skill_name="cadd_revel",
            inputs={},
            rationale="Analyse CADD/REVEL functional prediction scores for missense candidates.",
            phase="evaluation",
        ))

        # Phase 5: Non-coding and mitochondrial analysis — single/trio only
        if not is_couple:
            steps.append(AgentStep(
                step_id=self._step_id("ncv_analysis"),
                skill_name="ncv_analysis",
                inputs={},
                rationale=(
                    "Analyse non-coding variants: deep intronic cryptic splice (SpliceAI ≥ 0.2), "
                    "5′/3′ UTR (CADD ≥ 20), promoter regions, and ClinVar non-coding P/LP."
                ),
                phase="evaluation",
            ))
            steps.append(AgentStep(
                step_id=self._step_id("mito_analysis"),
                skill_name="mito_analysis",
                inputs={},
                rationale=(
                    "Classify mitochondrial variants against curated MITOMAP-consistent "
                    "confirmed-pathogenic mutations with heteroplasmy level assessment."
                ),
                phase="evaluation",
            ))
            reasoning_parts.append("NCV and mitochondrial analysis enabled.")

        # Phase 6: CNV analysis — when BAM file(s) are available
        if case_info.get("has_bam"):
            steps.append(AgentStep(
                step_id=self._step_id("cnv_analysis"),
                skill_name="cnv_analysis",
                inputs={},
                rationale="BAM file detected: run CNVkit to call copy number variants.",
                phase="evaluation",
            ))
            reasoning_parts.append("BAM file available: CNV analysis scheduled.")

        if is_trio:
            reasoning_parts.append("Trio case: de novo detection and segregation enabled.")
        if has_history or has_hpo:
            reasoning_parts.append(
                "Clinical phenotype data available: phenotype-driven ranking active."
            )
        else:
            reasoning_parts.append("No phenotype data: ranking will be evidence-only.")

        return AgentPlan(
            case_type=case_type,
            case_id=case_info.get("case_id"),
            steps=steps,
            reasoning=" ".join(reasoning_parts),
        )

    def evaluate_intermediate(
        self,
        plan: AgentPlan,
        completed_steps: list[AgentStep],
        context: dict,
    ) -> list[AgentStep]:
        """After variant prioritisation, decide if additional steps are needed.

        Current: deterministic rules based on candidate composition and
        annotation availability.

        Future extension point: replace with an LLM call for adaptive planning.

        Returns list of additional AgentSteps to append to the plan.
        """
        additional: list[AgentStep] = []
        candidates = context.get("candidates", [])
        completed_names = {s.skill_name for s in completed_steps}

        annotation_result = next(
            (s.result for s in completed_steps if s.skill_name == "vep_annotation"),
            {},
        )
        plugins_used = (annotation_result or {}).get("output", {}).get("plugins_used", [])

        # If SpliceAI was available and there are LOF candidates, run splice analysis
        has_lof = any(v.get("vtype") == "lof" for v in candidates)
        if "spliceai" in plugins_used and has_lof and "spliceai_analysis" not in completed_names:
            additional.append(AgentStep(
                step_id=self._step_id("spliceai_analysis"),
                skill_name="spliceai_analysis",
                inputs={},
                rationale="SpliceAI available and LOF candidates found: validating splice impacts.",
                phase="evaluation",
                added_dynamically=True,
            ))
            self.execution_log.append({
                "type": "dynamic_step",
                "reason": "SpliceAI available and LOF candidates present",
                "added": "spliceai_analysis",
            })

        # If many VUS candidates, add gene-disease association check
        vus_count = sum(1 for v in candidates if v.get("acmg", {}).get("short") == "VUS")
        if vus_count > 5 and "gene_disease" not in completed_names:
            additional.append(AgentStep(
                step_id=self._step_id("gene_disease"),
                skill_name="gene_disease",
                inputs={},
                rationale=(
                    f"Many VUS found ({vus_count}): running gene-disease association "
                    "analysis to identify strongest candidates."
                ),
                phase="evaluation",
                added_dynamically=True,
            ))
            self.execution_log.append({
                "type": "dynamic_step",
                "reason": f"VUS count {vus_count} > 5 threshold",
                "added": "gene_disease",
            })

        # If SpliceAI available and no coding explanation, upgrade NCV analysis priority
        has_coding_hit = any(
            v.get("acmg", {}).get("short") in ("P", "LP") for v in candidates
        )
        variants_all = context.get("variants", candidates)
        has_ncv = any(
            v.get("vtype") == "other" and (v.get("spliceai") or 0) >= 0.2
            for v in variants_all
        )
        if has_ncv and not has_coding_hit and "ncv_analysis" not in completed_names:
            additional.append(AgentStep(
                step_id=self._step_id("ncv_analysis"),
                skill_name="ncv_analysis",
                inputs={},
                rationale=(
                    "No P/LP coding variant found but high-SpliceAI non-coding variants "
                    "present: escalating NCV analysis."
                ),
                phase="evaluation",
                added_dynamically=True,
            ))
            self.execution_log.append({
                "type": "dynamic_step",
                "reason": "High-SpliceAI NCV present without coding explanation",
                "added": "ncv_analysis",
            })

        return additional

    def run(self, case_info: dict, runtime_inputs: dict) -> dict:
        """Execute the analysis workflow.

        Args:
            case_info: metadata (case_type, clinical_history, manual_hpo, case_id, etc.)
            runtime_inputs: pre-computed data (variants, candidates, hpo_ids, etc.)
                            merged into inputs for each skill

        Returns:
            {plan, step_results, execution_log, summary}
        """
        plan = self.plan(case_info)
        self.execution_log.append({
            "type": "plan_created",
            "case_type": plan.case_type,
            "step_count": len(plan.steps),
            "reasoning": plan.reasoning,
            "at": plan.created_at.isoformat(),
        })

        completed_steps: list[AgentStep] = []
        intermediate_evaluated = False

        # Iterate over plan.steps dynamically — evaluate_intermediate can append new steps
        idx = 0
        while idx < len(plan.steps):
            step = plan.steps[idx]
            idx += 1

            skill = get_skill(step.skill_name)
            if skill is None:
                step.skipped = True
                step.skip_reason = f"Skill '{step.skill_name}' not registered"
                self.execution_log.append({
                    "type": "step_skipped",
                    "step": step.step_id,
                    "reason": step.skip_reason,
                })
                completed_steps.append(step)
                continue

            merged_inputs = {**runtime_inputs, **step.inputs}
            self.execution_log.append({
                "type": "step_start",
                "step": step.step_id,
                "skill": step.skill_name,
            })

            try:
                result: SkillResult = skill.run(merged_inputs)
                step.result = result.to_dict()
                # Feed skill outputs into runtime_inputs for downstream steps
                runtime_inputs.update(result.output)
                self.execution_log.append({
                    "type": "step_complete",
                    "step": step.step_id,
                    "success": result.success,
                    "warnings": result.warnings,
                })
            except Exception as exc:
                log.exception("Agent step %s failed", step.step_id)
                step.result = {"success": False, "errors": [str(exc)]}
                self.execution_log.append({
                    "type": "step_error",
                    "step": step.step_id,
                    "error": str(exc),
                })

            completed_steps.append(step)

            # After variant prioritisation: evaluate intermediate results and
            # dynamically append any additional steps
            if step.skill_name == "variant_prioritization" and not intermediate_evaluated:
                intermediate_evaluated = True
                extra = self.evaluate_intermediate(plan, completed_steps, runtime_inputs)
                plan.steps.extend(extra)
                if extra:
                    self.execution_log.append({
                        "type": "intermediate_evaluation",
                        "added_steps": [s.skill_name for s in extra],
                    })

        summary = self._summarise(plan, completed_steps, runtime_inputs)
        self.execution_log.append({"type": "workflow_complete", "summary": summary})

        return {
            "plan": plan.to_dict(),
            "step_results": {s.step_id: s.result for s in completed_steps if s.result},
            "execution_log": self.execution_log,
            "summary": summary,
        }

    def _summarise(
        self,
        plan: AgentPlan,
        steps: list[AgentStep],
        context: dict,
    ) -> dict:
        """Build a compact summary of agent execution."""
        success_count = sum(1 for s in steps if s.result and s.result.get("success"))
        skip_count = sum(1 for s in steps if s.skipped)
        fail_count = len(steps) - success_count - skip_count
        rule_flag = context.get("rule_flag") or {}
        candidates = context.get("candidates", [])
        return {
            "total_steps": len(steps),
            "successful": success_count,
            "skipped": skip_count,
            "failed": fail_count,
            "dynamic_steps_added": sum(1 for s in steps if s.added_dynamically),
            "candidate_count": len(candidates),
            "rule_flag": rule_flag.get("flag"),
            "flag_reason": rule_flag.get("reason"),
        }
