"""Reusable bioinformatics skill framework.

Each skill has: defined inputs, defined outputs, execution method,
dependency checking, error handling, execution logs, evidence provenance.
Skills can be executed independently or by the AnalysisAgent.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any

log = logging.getLogger(__name__)


@dataclass
class Evidence:
    """A piece of evidence with provenance."""
    source: str          # e.g. "ClinVar 2024-10-29", "gnomAD v4.1 exome"
    key: str             # e.g. variant ID or gene
    value: Any           # the evidence value
    confidence: str | None = None   # "high" | "medium" | "low"
    note: str | None = None


@dataclass
class SkillResult:
    skill_name: str
    success: bool
    output: dict                                      # structured output
    evidence: list[Evidence] = field(default_factory=list)
    log: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    started_at: datetime = field(default_factory=lambda: datetime.now(timezone.utc))
    completed_at: datetime | None = None

    def to_dict(self) -> dict:
        return {
            "skill": self.skill_name,
            "success": self.success,
            "output": self.output,
            "evidence": [{"source": e.source, "key": e.key, "value": e.value,
                          "confidence": e.confidence, "note": e.note}
                         for e in self.evidence],
            "log": self.log,
            "warnings": self.warnings,
            "errors": self.errors,
            "started_at": self.started_at.isoformat(),
            "completed_at": self.completed_at.isoformat() if self.completed_at else None,
        }


class BaseSkill:
    """Base class for all reusable bioinformatics skills."""
    name: str = ""
    description: str = ""
    version: str = "1.0"
    dependencies: list[str] = []  # names of required tools/resources

    def check_dependencies(self) -> list[str]:
        """Return list of missing dependency names."""
        return []

    def run(self, inputs: dict) -> SkillResult:
        raise NotImplementedError

    def _start(self) -> SkillResult:
        r = SkillResult(self.name, False, {})
        r.log.append(f"[{datetime.now(timezone.utc).isoformat()}] Starting {self.name}")
        return r

    def _finish(self, r: SkillResult, success: bool) -> SkillResult:
        r.success = success
        r.completed_at = datetime.now(timezone.utc)
        elapsed = (r.completed_at - r.started_at).total_seconds()
        r.log.append(f"[{r.completed_at.isoformat()}] Completed {self.name} in {elapsed:.1f}s (success={success})")
        return r


# Registry of all available skills
_registry: dict[str, BaseSkill] = {}


def register(skill: BaseSkill) -> None:
    _registry[skill.name] = skill


def get(name: str) -> BaseSkill | None:
    return _registry.get(name)


def all_skills() -> dict[str, BaseSkill]:
    return dict(_registry)
