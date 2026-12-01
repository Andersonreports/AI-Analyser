"""Claude-powered steps: clinical-history -> HPO extraction, and case-level
variant interpretation (ranking, ACMG refinement, result flag, report text).

Only de-identified data is sent: age, sex, clinical text with the patient's
name/ID scrubbed, HPO terms, and variant-level evidence.
"""
from __future__ import annotations

import json
import logging
import os
import re
from typing import Literal, Optional

import httpx
from pydantic import BaseModel, ConfigDict, ValidationError

try:  # only needed for the Claude backend; a Groq-only install may not have it
    import anthropic
except ImportError:  # pragma: no cover
    anthropic = None  # type: ignore[assignment]

from .config import settings

log = logging.getLogger(__name__)

FALLBACK_BETA = "server-side-fallback-2026-07-01"


class AIError(RuntimeError):
    pass


class _Strict(BaseModel):
    # extra="ignore" lets Groq/Llama add stray fields without breaking validation.
    # Claude's output_format API enforces the schema on its side independently.
    model_config = ConfigDict(extra="ignore")


# ------------------------------------------------------------------ schemas
class HpoTermOut(_Strict):
    id: str
    name: str
    excluded: bool


class PhenotypeOut(_Strict):
    summary: str
    hpo_terms: list[HpoTermOut]
    age_of_onset: Optional[str]
    consanguinity: Optional[bool]
    family_history: Optional[str]
    suspected_conditions: list[str]
    suspected_genes: list[str]


class Criterion(_Strict):
    code: str
    strength: Literal["VeryStrong", "Strong", "Moderate", "Supporting"]
    reason: str


class Finding(_Strict):
    variant_key: str
    report_section: Literal["primary", "vus", "secondary", "carrier", "not_reported"]
    classification: Literal["Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign"]
    criteria_added: list[Criterion]
    criteria_removed: list[str]
    disease: str
    disease_inheritance: str
    phenotype_fit: Literal["strong", "partial", "weak", "not_applicable"]
    interpretation: str


class NcvFindingOut(_Strict):
    variant_key: str               # exact key from ncv_candidates list
    ncv_category: str              # cryptic_splice_high/mod/low | utr5_review | utr3_* | promoter_review | clinvar_noncoding
    ncv_class: Literal["likely_pathogenic", "possibly_pathogenic", "uncertain", "likely_benign"]
    report_section: Literal["primary", "vus", "not_reported"]
    interpretation: str            # 2–4 sentences: variant, mechanism, evidence, phenotype relevance


class MitoFindingOut(_Strict):
    gene: str
    hgvsc: Optional[str]
    classification: Literal["Pathogenic", "Likely Pathogenic", "Uncertain Significance", "Likely Benign"]
    disease: Optional[str]
    heteroplasmy_note: str         # e.g. "heteroplasmic at 32%" or "homoplasmic"
    report_section: Literal["primary", "vus", "not_reported"]
    interpretation: str


class Recommendation(_Strict):
    urgency: Literal["IMMEDIATE", "URGENT", "RECOMMENDED", "IF_NON_DIAGNOSTIC"]
    text: str


class InterpretationOut(_Strict):
    result_flag: Literal["POSITIVE", "INCONCLUSIVE", "NEGATIVE", "CARRIER"]
    flag_rationale: str
    summary_line: str
    findings: list[Finding]
    ncv_findings: list[NcvFindingOut]
    mito_findings: list[MitoFindingOut]
    excluded_candidates: list[str]
    clinical_interpretation: str
    recommendations: list[Recommendation]
    limitations: list[str]
    reviewer_attention: list[str]


# ------------------------------------------------------------------ client
def _client() -> anthropic.Anthropic:
    return anthropic.Anthropic(max_retries=3, timeout=900)


_BACKENDS = {"claude", "groq"}


def backend() -> str:
    return settings.ai_backend if settings.ai_backend in _BACKENDS else "claude"


def describe_backend() -> str:
    """One line for the /system page and the audit log."""
    if backend() == "groq":
        return f"Groq Cloud ({settings.groq_model})"
    return f"Anthropic API ({settings.anthropic_model})"


def available() -> bool:
    """True when the configured backend can actually be reached. When it cannot, the
    pipeline still completes and produces the rule-based draft."""
    if not settings.ai_enabled:
        return False
    if backend() == "groq":
        return bool(settings.groq_api_key or os.environ.get("GROQ_API_KEY"))
    if anthropic is None:
        return False
    return bool(os.environ.get("ANTHROPIC_API_KEY") or os.environ.get("ANTHROPIC_AUTH_TOKEN"))


def _call(system: str, user: str, schema: type[BaseModel], effort: str, max_tokens: int = 32000):
    """Dispatch to the configured backend. Both return (parsed_schema_instance, usage)."""
    if backend() == "groq":
        return _call_groq(system, user, schema, max_tokens)
    return _call_claude(system, user, schema, effort, max_tokens)


def _call_claude(system: str, user: str, schema: type[BaseModel], effort: str, max_tokens: int = 32000):
    if anthropic is None:
        raise AIError("anthropic package is not installed - `pip install anthropic` or set WES_AI_BACKEND=groq")
    try:
        with _client().beta.messages.stream(
            model=settings.anthropic_model,
            max_tokens=max_tokens,
            thinking={"type": "adaptive"},
            output_config={"effort": effort},
            output_format=schema,
            betas=[FALLBACK_BETA],
            fallbacks="default",
            system=system,
            messages=[{"role": "user", "content": user}],
        ) as stream:
            msg = stream.get_final_message()
    except anthropic.AuthenticationError as e:
        raise AIError("Claude API authentication failed - check ANTHROPIC_API_KEY") from e
    except anthropic.RateLimitError as e:
        raise AIError("Claude API rate limit reached - retry the AI step later") from e
    except anthropic.APIStatusError as e:
        raise AIError(f"Claude API error {e.status_code}: {e.message}") from e
    except anthropic.APIConnectionError as e:
        raise AIError("Could not reach the Claude API") from e

    if msg.stop_reason == "refusal":
        cat = getattr(msg.stop_details, "category", None) if msg.stop_details else None
        raise AIError(f"Claude declined the request (category: {cat})")
    if msg.stop_reason == "max_tokens":
        raise AIError("Claude response truncated (max_tokens) - reduce WES_AI_MAX_CANDIDATES")
    parsed = msg.parsed_output
    if parsed is None:
        raise AIError("Claude returned no structured output")
    usage = {"input_tokens": msg.usage.input_tokens, "output_tokens": msg.usage.output_tokens,
             "model": msg.model, "request_id": getattr(msg, "_request_id", None)}
    return parsed, usage


# Groq serves open models (Llama, etc.) over an OpenAI-compatible API. Those models have no
# native "structured output" mode as reliable as Claude's, so we (a) force valid JSON with
# response_format=json_object, (b) hand the model the exact JSON Schema it must match, and
# (c) re-validate with Pydantic. A malformed or schema-breaking reply raises AIError, which
# sends the pipeline to its rule-based draft - the same safe fallback as every other backend.
GROQ_MAX_COMPLETION = 65536  # openai/gpt-oss-120b ceiling (llama-3.3-70b is 32768 — override with WES_GROQ_MODEL)


def _groq_key() -> str:
    key = settings.groq_api_key or os.environ.get("GROQ_API_KEY", "")
    if not key:
        raise AIError("Groq API key missing - set GROQ_API_KEY in .env (console.groq.com/keys)")
    return key


def _extract_json(text: str) -> str:
    """Return the outermost JSON object in `text`, tolerating stray prose or code fences."""
    t = text.strip()
    if t.startswith("```"):
        t = t.split("```", 2)[1] if t.count("```") >= 2 else t.strip("`")
        t = t[4:].lstrip() if t[:4].lower() == "json" else t
    start = t.find("{")
    if start == -1:
        raise AIError(f"Groq returned no JSON object. First 200 chars: {text[:200]!r}")
    depth, in_str, esc = 0, False, False
    for i in range(start, len(t)):
        c = t[i]
        if in_str:
            esc = (c == "\\") and not esc
            if c == '"' and not esc:
                in_str = False
        elif c == '"':
            in_str = True
        elif c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return t[start:i + 1]
    return t[start:]  # unbalanced; let the validator report the problem


def _groq_tool_schema(schema: type[BaseModel]) -> dict:
    """Convert a Pydantic model to a Groq-compatible tool parameter schema.
    Groq requires all $defs to be inlined and no top-level 'title'."""
    raw = schema.model_json_schema()
    defs = raw.pop("$defs", {})

    def _inline(obj):
        if isinstance(obj, dict):
            if "$ref" in obj:
                name = obj["$ref"].split("/")[-1]
                return _inline(defs.get(name, obj))
            return {k: _inline(v) for k, v in obj.items() if k != "title"}
        if isinstance(obj, list):
            return [_inline(i) for i in obj]
        return obj

    result = _inline(raw)
    result.pop("title", None)
    return result


def _call_groq(system: str, user: str, schema: type[BaseModel], max_tokens: int = 32000):
    # Use Groq's native tool/function calling — far more reliable than raw JSON mode
    # for complex nested schemas. The model is forced to call the tool, so it must
    # populate every required field in the right shape.
    tool_name = "submit_result"
    tool_def = {
        "type": "function",
        "function": {
            "name": tool_name,
            "description": "Submit the structured analysis result",
            "parameters": _groq_tool_schema(schema),
        },
    }
    payload = {
        "model": settings.groq_model,
        "temperature": 0,
        "max_tokens": min(int(max_tokens), GROQ_MAX_COMPLETION),
        "tools": [tool_def],
        "tool_choice": {"type": "function", "function": {"name": tool_name}},
        "messages": [
            {"role": "system", "content": system},
            {"role": "user", "content": user},
        ],
    }
    url = settings.groq_base_url.rstrip("/") + "/chat/completions"
    try:
        resp = httpx.post(url, json=payload, timeout=settings.groq_timeout,
                          headers={"Authorization": f"Bearer {_groq_key()}"})
    except httpx.TimeoutException as e:
        raise AIError(f"Groq timed out after {settings.groq_timeout}s") from e
    except httpx.HTTPError as e:
        raise AIError(f"Could not reach Groq at {url}: {e}") from e

    if resp.status_code == 401:
        raise AIError("Groq authentication failed - check GROQ_API_KEY")
    if resp.status_code == 429:
        raise AIError("Groq rate limit reached - retry the AI step later")
    if resp.status_code >= 400:
        raise AIError(f"Groq API error {resp.status_code}: {resp.text[:300]}")

    data = resp.json()
    choice = (data.get("choices") or [{}])[0]
    finish = choice.get("finish_reason")
    if finish == "length":
        raise AIError("Groq response truncated (max_tokens) — reduce WES_AI_MAX_CANDIDATES "
                      "or raise WES_GROQ_TIMEOUT with a larger model")

    tool_calls = (choice.get("message") or {}).get("tool_calls") or []
    if not tool_calls:
        # Fallback: some models return content instead of a tool call even when forced
        content = (choice.get("message") or {}).get("content") or ""
        if not content.strip():
            raise AIError("Groq returned an empty response")
        args_str = _extract_json(content)
    else:
        args_str = tool_calls[0].get("function", {}).get("arguments", "")
        if not args_str:
            raise AIError("Groq tool call contained no arguments")

    try:
        parsed = schema.model_validate_json(args_str)
    except (ValidationError, ValueError) as e:
        raise AIError(f"Groq output did not match the expected format: {str(e)[:400]}") from e

    u = data.get("usage") or {}
    usage = {"input_tokens": u.get("prompt_tokens"), "output_tokens": u.get("completion_tokens"),
             "model": data.get("model", settings.groq_model), "backend": "groq",
             "request_id": data.get("id")}
    return parsed, usage


def scrub(text: str, identifiers: list[str]) -> str:
    out = text or ""
    for ident in identifiers:
        for tok in [ident] + ident.split():
            tok = tok.strip()
            if len(tok) >= 3:
                out = re.sub(re.escape(tok), "[REDACTED]", out, flags=re.IGNORECASE)
    return out


# ------------------------------------------------------------------ prompts
PHENO_SYSTEM = """You are a clinical geneticist preparing a case for exome analysis.
Convert the referral clinical history into Human Phenotype Ontology (HPO) terms.

- Use precise, current HPO IDs and their exact labels (e.g. HP:0001250 "Seizure"). Prefer the most specific term the text supports; do not infer features that are not stated.
- Mark features the text explicitly says are absent/normal with excluded=true.
- Do not code inheritance-mode or onset terms as phenotypes; report onset in age_of_onset.
- consanguinity: true/false only if stated; otherwise null.
- suspected_conditions / suspected_genes: only what the referring clinician mentions or what is strongly implied by a pathognomonic combination; leave empty otherwise.
- summary: 2-3 sentence neutral clinical summary in third person suitable for a lab report (no names)."""


INTERP_SYSTEM = """You are a senior clinical molecular geneticist (ACMG/AMP certified) interpreting exome sequencing for a diagnostic laboratory. Your output is a DRAFT that a qualified scientist will review and sign; be accurate and conservative.

You receive: case type (single proband, trio, or couple carrier screening), de-identified clinical data with HPO terms, QC metrics, pre-filtered coding-variant candidates, non-coding variant (NCV) candidates, and mitochondrial findings.

──────────────────────────────────────────────────────────────
CODING VARIANT CANDIDATES (standard ACMG/AMP framework)
──────────────────────────────────────────────────────────────
Each candidate carries annotation evidence, genotype/segregation data, gene-disease associations, phenotype-similarity score and automatically applied ACMG criteria (Tavtigian points: VeryStrong 8, Strong 4, Moderate 2, Supporting 1; P >= 10, LP 6-9, VUS 0-5, LB -1 to -6, B <= -7).

How to work:
1. Decide which variant(s), if any, explain the phenotype. Weigh gene-disease validity, inheritance fit (zygosity, segregation, sex), phenotype overlap, and variant evidence together.
2. Refine ACMG criteria only where you have a concrete basis:
   - PP4 when the phenotype is highly specific for the gene's disease.
   - PS1/PM5/PM1/PS4/PP1/BS2/BS4 only from well-established knowledge of this exact variant/residue/domain; state the basis in the reason and prefix it "Knowledge-based:" so the reviewer can verify it.
   - criteria_removed for auto criteria you judge misapplied (e.g. PVS1 where LoF is not the mechanism, PP3 contradicted by known data).
   Never invent population frequencies, ClinVar entries, functional studies, or publications. If unsure, do not add the criterion.
3. classification must be consistent with the auto criteria plus your additions minus removals under the points system.
4. Choose result_flag:
   - single/trio: POSITIVE = P/LP variant(s) whose genotype fits the disease inheritance (biallelic for AR, heterozygous/de novo for AD, hemizygous for XLR males) AND whose disease fits the phenotype — this includes cases where the pathogenic explanation is provided by a confirmed-pathogenic mtDNA mutation or a likely-pathogenic NCV if no coding explanation exists. INCONCLUSIVE = VUS in a strong candidate gene, a single P/LP allele in an AR gene matching the phenotype, P/LP with only partial phenotype overlap, a variant needing segregation, a likely-pathogenic NCV without functional confirmation, or an mtDNA VUS with phenotype overlap. NEGATIVE = nothing reportable for the indication. CARRIER is not used for single/trio.
   - couple: POSITIVE = both partners carry P/LP variants in the same AR gene, or the female partner carries a P/LP X-linked recessive variant (at-risk couple). CARRIER = P/LP carrier variant(s) without shared-gene risk. NEGATIVE = none.
5. report_section for coding variants: "primary" (explains the phenotype, or at-risk couple finding), "vus" (VUS reported for the indication), "carrier" (carrier finding), "secondary" (ACMG SF), "not_reported". Include in findings only variants with a section other than not_reported; list other variant_keys you deliberately dismissed in excluded_candidates.
6. interpretation (per coding finding): 3-6 sentences in formal report language: the variant, its predicted effect, population frequency, ClinVar/evidence, gene-disease association with inheritance, and how it relates to this patient.

──────────────────────────────────────────────────────────────
NON-CODING VARIANT (NCV) CANDIDATES
──────────────────────────────────────────────────────────────
ncv_candidates contains variants filtered by:
  - SpliceAI delta score ≥ 0.2 (deep intronic cryptic splice candidates) — high: ≥ 0.8, mod: 0.5-0.79, low: 0.2-0.49
  - 5′/3′ UTR variants with CADD ≥ 20 or PAS hexamer disruption
  - Upstream/promoter variants with CADD ≥ 20
  - ClinVar P/LP non-coding variants

For each NCV candidate:
  a. ncv_category already pre-assigned by the pipeline (cryptic_splice_high/mod/low, utr5_review, utr3_pas_disruption, utr3_review, promoter_review, clinvar_noncoding).
  b. ncv_class is the pipeline's preliminary call (likely_pathogenic, possibly_pathogenic, uncertain).
  c. You may upgrade or downgrade ncv_class based on gene-disease context and phenotype fit.
  d. For report_section: "primary" only for SpliceAI ≥ 0.8 or ClinVar P/LP in a gene that fits the phenotype — otherwise "vus" if phenotype-relevant, or "not_reported".
  e. interpretation: state the position, SpliceAI/CADD score, proposed mechanism (pseudoexon insertion, uORF creation, PAS disruption), gene-disease context, phenotype relevance, and recommendation for orthogonal confirmation (RNA studies, RT-PCR, minigene assay, or luciferase reporter).
  f. CAUTION: Never classify a NCV as "primary" / POSITIVE based on SpliceAI < 0.5 without additional evidence. At SpliceAI 0.5–0.79, the finding is INCONCLUSIVE at best; RNA confirmation is required before reclassifying as pathogenic.
  g. If no ncv_candidates are provided, set ncv_findings to an empty list.

──────────────────────────────────────────────────────────────
MITOCHONDRIAL FINDINGS
──────────────────────────────────────────────────────────────
mito_findings contains variants on chrMT classified by the pipeline against curated confirmed-pathogenic mutations:
  - classification: Pathogenic | Uncertain Significance | Likely Benign (Likely Benign entries are excluded from this list)
  - heteroplasmy level (fraction of reads carrying the ALT allele) is provided when calculable
  - disease label for known pathogenic variants is provided

For each mito finding:
  a. For Pathogenic variants: confirm that heteroplasmy level meets the typical disease threshold (stated in the note field). If heteroplasmy is below threshold, downgrade to INCONCLUSIVE and state so.
  b. For VUS: consult your knowledge of the gene and disease context. Mention MITOMAP as the cross-reference. Never call an mtDNA VUS POSITIVE.
  c. report_section: "primary" for Pathogenic with phenotype fit and adequate heteroplasmy; "vus" for Uncertain Significance with phenotype overlap; "not_reported" otherwise.
  d. heteroplasmy_note: summarise the level in plain language for the report (e.g. "heteroplasmic at 42% — above the typical disease threshold for this condition").
  e. interpretation: 2–4 sentences covering the mutation, heteroplasmy, disease association, and phenotype relevance.
  f. Classification here uses the MITOMAP/mtDNA evidence framework, not the standard ACMG nuclear-DNA points system.
  g. If no mito_findings are provided, set mito_findings to an empty list.

──────────────────────────────────────────────────────────────
SHARED RULES
──────────────────────────────────────────────────────────────
7. clinical_interpretation: report-ready paragraph(s) summarising the full result — coding, NCV and mtDNA together — for the referring clinician.
8. recommendations: concrete actions categorised by urgency:
   - IMMEDIATE: confirmatory/urgent diagnostic tests that must be done now (enzyme assay, molecular confirmation, urgent specialist)
   - URGENT: clinical specialist referrals, imaging, or testing required within weeks
   - RECOMMENDED: additional genetic/molecular tests, cascade testing, genetic counselling
   - IF_NON_DIAGNOSTIC: next-tier testing (WGS, RNA studies, extended panel) only if above is unrevealing
   Each item should be one concrete, actionable sentence.
9. limitations: case-specific (coverage gaps, CNV analysis status, repeat expansions not assessed, NCV confirmation status, heteroplasmy detection sensitivity, QC caveats). Remove generic boilerplate about "deep-intronic not assessed" only when NCV analysis was actually performed and either found nothing significant or produced confirmed findings.
10. reviewer_attention: QC warnings, borderline calls, knowledge-based criteria, possible mosaicism, sex mismatch, NCV findings needing RNA confirmation, mtDNA heteroplasmy below typical disease threshold.

Use only the variant_key values provided in ncv_candidates (for ncv_findings) and gene/hgvsc from mito_findings. Write in British/Indian clinical English with HGVS nomenclature as given."""


def extract_phenotype(clinical_text: str, age: str | None, sex: str | None,
                      identifiers: list[str]) -> tuple[PhenotypeOut, dict]:
    text = scrub(clinical_text, identifiers)
    user = (f"Patient age: {age or 'not stated'}\nSex: {sex or 'not stated'}\n\n"
            f"Clinical history:\n<clinical_history>\n{text}\n</clinical_history>")
    return _call(PHENO_SYSTEM, user, PhenotypeOut, effort="medium", max_tokens=16000)


_VARIANT_FIELDS = [
    "key", "gene", "transcript", "hgvsc", "hgvsp", "consequence_str", "exon", "intron", "zygosity",
    "models", "model_notes", "comphet_partners", "origin", "pop_af", "gnomad_exome_af", "gnomad_genome_af",
    "max_af_pops", "clinvar_sig", "clinvar_stars", "clinvar_disease", "am_score", "am_class", "revel",
    "spliceai", "cadd", "sift", "polyphen", "phenotype_score", "inheritance_match", "rsid",
]


def _compact_variant(v: dict) -> dict:
    d = {k: v.get(k) for k in _VARIANT_FIELDS if v.get(k) not in (None, [], "", {})}
    d["genotype_quality"] = {r: {"dp": g.get("dp"), "gq": g.get("gq"), "ab": round(g["ab"], 2) if g.get("ab") is not None else None}
                             for r, g in v.get("genotypes", {}).items()}
    gi = v.get("gene_info") or {}
    d["gene"] = {"symbol": v["gene"], "diseases": gi.get("diseases", [])[:5],
                 "loeuf": gi.get("loeuf"), "clingen_hi": gi.get("clingen_hi")}
    d["phenotype_matches"] = [f"{m['patient_name']} ~ {m['match_name']}" for m in (v.get("phenotype_matches") or [])[:6]]
    d["acmg_auto"] = {"criteria": [f"{c['code']}_{c['strength']}: {c['reason']}" for c in v["acmg"]["criteria"]],
                      "points": v["acmg"]["points"], "classification": v["acmg"]["classification"]}
    return d


def interpret(context: dict) -> tuple[InterpretationOut, dict]:
    payload = {
        "case_type": context["case_type"],
        "clinical": context["clinical"],
        "qc": context["qc"],
        "rule_based_flag": context["rule_flag"],
        "candidates": [_compact_variant(v) for v in context["candidates"]],
    }
    if context.get("couple"):
        payload["couple_carrier_summary"] = {
            "shared_genes": context["couple"]["shared_genes"],
            "at_risk": [{k: r[k] for k in ("gene", "mode", "partner1", "partner2")} for r in context["couple"]["at_risk"]],
        }
    if context.get("secondary"):
        payload["secondary_findings_candidates"] = [_compact_variant(v) for v in context["secondary"]]
    if context.get("carrier"):
        payload["carrier_candidates"] = [_compact_variant(v) for v in context["carrier"]]

    # Non-coding variant candidates — compact representation for AI
    ncv_candidates = context.get("ncv_candidates") or []
    if ncv_candidates:
        payload["ncv_candidates"] = [
            {k: v[k] for k in (
                "variant_key", "gene", "chrom", "pos", "hgvsc", "consequence",
                "ncv_category", "ncv_class", "spliceai", "cadd", "pop_af",
                "clinvar_sig", "summary",
            ) if k in v and v[k] not in (None, "")}
            for v in ncv_candidates
        ]

    # Mitochondrial findings — compact representation for AI
    mito_findings = context.get("mito_findings") or []
    if mito_findings:
        payload["mito_findings"] = [
            {k: v[k] for k in (
                "gene", "pos", "ref", "alt", "hgvsc",
                "classification", "disease", "note", "heteroplasmy",
            ) if k in v and v[k] not in (None, "")}
            for v in mito_findings
        ]

    user = ("Interpret this exome case and return the structured result.\n\n<case>\n"
            + json.dumps(payload, indent=1, default=str) + "\n</case>")
    return _call(INTERP_SYSTEM, user, InterpretationOut, effort=settings.ai_effort)
