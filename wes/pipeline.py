"""End-to-end case pipeline, executed in a background worker thread."""
from __future__ import annotations

import logging
from datetime import timezone
import traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import acmg, ai
from .analysis import (carrier_findings, couple_analysis, prioritise, rule_based_flag,
                       secondary_findings)
from .annotate import CancelledError as _AnnotateCancelledError, PipelineError, SampleInput, prepare_case_vcf
from .config import settings
from .db import Case, Event, SessionLocal
from .phenotype import extract_from_text, indication_genes, validate_terms
from .qc import compute_qc
from .resources import kb as load_kb
from .vcf import iter_records, read_header
from .cnv import cnv_calls_from_dicts, cnv_report_text, parse_cnv_calls, run_cnvkit
from .mito import analyse as mito_analyse
from .ncv import analyse as ncv_analyse, ncv_report_text
from .spliceai_realtime import annotate_realtime as _spliceai_realtime, spliceai_available as _spliceai_pkg_available
from .report_text import CNV_NEGATIVE, RECOMMENDATIONS_NEGATIVE
from .variants import clinvar_pathogenic, record_to_variants, worth_keeping

log = logging.getLogger(__name__)
_executor = ThreadPoolExecutor(max_workers=2, thread_name_prefix="wes")

ROLES = {"single": ["proband"], "trio": ["proband", "father", "mother"], "couple": ["partner1", "partner2"]}
MAX_STORED_CANDIDATES = 200

# Cancel flags: case_id -> threading.Event, set to request cancellation
import threading as _threading
_cancel_flags: dict[int, _threading.Event] = {}


def submit(case_id: int, ai_only: bool = False) -> None:
    _cancel_flags[case_id] = _threading.Event()
    _executor.submit(run_case, case_id, ai_only)


def cancel(case_id: int) -> bool:
    """Signal a running pipeline to stop. Returns True if a flag was set."""
    flag = _cancel_flags.get(case_id)
    if flag:
        flag.set()
        return True
    return False


class _CancelledError(Exception):
    pass


def _check_cancel(case_id: int) -> None:
    """Raise _CancelledError if cancellation was requested for this case."""
    flag = _cancel_flags.get(case_id)
    if flag and flag.is_set():
        raise _CancelledError()


def _event(db, case: Case, kind: str, msg: str, user: str | None = None) -> None:
    db.add(Event(case_id=case.id, kind=kind, message=msg, user=user))
    db.commit()


# (key, label, what happens) - drives the live pipeline tracker in the UI
STEPS = [
    ("validate",   "Validate input",        "Checking file format and sample information"),
    ("annotate",   "Normalise & annotate",  "Standardising variant calls and adding population frequency, clinical and predicted-impact data"),
    ("parse",      "Parse variants",        "Reading annotated calls and genotypes"),
    ("qc",         "Quality control",       "Checking sample quality, genetic sex and relatedness"),
    ("ncv",        "NCV analysis",          "Analysing non-coding variants: deep intronic cryptic splice (SpliceAI), 5′/3′ UTR and promoter"),
    ("mito",       "Mitochondrial",         "Classifying mitochondrial variants against confirmed pathogenic mtDNA mutations"),
    ("cnv",        "CNV analysis",          "Calling copy number variants from BAM file(s) using CNVkit"),
    ("phenotype",  "Phenotype",             "Matching the clinical history to known symptom terms"),
    ("prioritise", "Prioritise & classify", "Ranking variants by inheritance pattern, phenotype fit and classification guidelines"),
    ("ai",         "AI interpretation",     "Drafting findings, result flag and report text"),
    ("review",     "Genome analyst review", "Confirm findings, flag and interpretation"),
    ("approved",   "Report issued",         "Approved, versioned PDF report"),
]
STEP_LABEL = dict((k, label) for k, label, _ in STEPS)


def _stage(db, case: Case, stage: str) -> None:
    case.stage = stage
    db.commit()
    _event(db, case, "stage", f"[{stage}] {STEP_LABEL[stage]}")


def run_case(case_id: int, ai_only: bool = False) -> None:
    db = SessionLocal()
    case = db.get(Case, case_id)
    if case is None:
        return
    try:
        case.status, case.error = "processing", None
        db.commit()
        if ai_only and case.results:
            _run_ai(db, case)
        else:
            _run_full(db, case)
        case.status, case.stage = "review", "review"
        db.commit()
        _event(db, case, "info", "Analysis complete - ready for scientist review")
    except (_CancelledError, _AnnotateCancelledError):
        log.info("case %s cancelled by user", case_id)
        case.status, case.error = "failed", "Cancelled by user"
        db.commit()
        _event(db, case, "warn", "Analysis cancelled by user")
    except Exception as e:  # noqa: BLE001 - surface any failure to the UI
        log.exception("case %s failed", case_id)
        case.status, case.error = "failed", f"{e}"
        db.commit()
        _event(db, case, "error", f"{type(e).__name__}: {e}\n{traceback.format_exc()[-1500:]}")
    finally:
        _cancel_flags.pop(case_id, None)
        db.close()


def _identifiers(case: Case) -> list[str]:
    ids = []
    for s in case.samples:
        ids += [x for x in (s.name, s.patient_id) if x]
    return ids


def _run_full(db, case: Case) -> None:
    roles = ROLES[case.case_type]
    work = settings.work_dir / case.accession
    work.mkdir(parents=True, exist_ok=True)
    log_file = work / "pipeline.log"
    kb = load_kb()
    warnings = list(kb.warnings)

    # 1. validate inputs ------------------------------------------------------
    _stage(db, case, "validate")
    inputs = []
    for role in roles:
        s = case.sample(role)
        if s is None:
            raise PipelineError(f"Missing sample for role '{role}'")
        hdr = read_header(Path(s.vcf_path))
        if s.vcf_sample not in hdr.samples:
            raise PipelineError(f"Sample '{s.vcf_sample}' not found in {Path(s.vcf_path).name} (has: {', '.join(hdr.samples)})")
        build = hdr.guess_build()
        if build == "GRCh37":
            raise PipelineError(f"{Path(s.vcf_path).name} appears to be GRCh37/hg19 - this pipeline requires GRCh38")
        if build is None:
            warnings.append(f"{role}: genome build not stated in VCF header - assumed GRCh38")
        inputs.append(SampleInput(role, Path(s.vcf_path), s.vcf_sample))

    # 2. normalise + annotate --------------------------------------------------
    _check_cancel(case.id)
    _stage(db, case, "annotate")
    annotated = prepare_case_vcf(inputs, work, log_file, cancel=_cancel_flags.get(case.id))

    # 3. parse -----------------------------------------------------------------
    _check_cancel(case.id)
    _stage(db, case, "parse")
    hdr = read_header(annotated)
    rename = {}
    if not set(roles) <= set(hdr.samples):
        rename = {case.sample(r).vcf_sample: r for r in roles}
    sexes = {r: case.sample(r).sex for r in roles}
    affected = {r: case.sample(r).affected for r in roles}
    variants: list[dict] = []
    n_records = 0

    def stream():
        # single pass: QC sees every ALT record, only relevant variants are kept in memory
        nonlocal n_records
        for rec in iter_records(annotated, hdr):
            if rename:
                rec.genotypes = {rename[k]: g for k, g in rec.genotypes.items() if k in rename}
            if not any(g.has_alt for g in rec.genotypes.values()):
                continue
            n_records += 1
            if rec.passed or not settings.require_pass:
                variants.extend(v for v in record_to_variants(rec, sexes) if worth_keeping(v))
            yield rec

    # 4. QC + variant extraction -----------------------------------------------
    _check_cancel(case.id)
    _stage(db, case, "qc")
    qc = compute_qc(stream(), roles, sexes, case.case_type)
    case.qc = qc
    db.commit()
    for w in qc["warnings"]:
        _event(db, case, "warning", w)

    primary_role = "partner1" if case.case_type == "couple" else "proband"
    cands: list[dict] = []   # populated after phenotype/prioritise, used by NCV for gene boosting

    # 5a-pre. SpliceAI realtime scoring — only when precomputed files absent ----
    # If the SpliceAI VEP plugin files are not installed but the spliceai Python
    # package is, score intronic/UTR variants on-the-fly using the neural network.
    from .annotate import tools_available as _tools                             # noqa: PLC0415
    if not _tools().get("spliceai") and _spliceai_pkg_available():
        n_scored = _spliceai_realtime(variants, settings.fasta)
        if n_scored:
            _event(db, case, "info", f"SpliceAI realtime: scored {n_scored} variants on-the-fly")

    # 7a. NCV analysis — non-coding variants from the full variant pool --------
    if case.case_type != "couple":
        _stage(db, case, "ncv")
        try:
            top_candidate_genes = {v["gene"] for v in cands[:20]} if case.case_type != "couple" else set()
            ncv_result = ncv_analyse(
                variants,
                hpo_genes=set(),   # gene-level HPO matching done inside skill; here use fast path
                top_candidate_genes=top_candidate_genes,
            )
            res = dict(case.results or {})
            res["ncv_findings"] = [f.to_dict() for f in ncv_result.findings]
            res["ncv_summary"] = {
                "total": ncv_result.total,
                "cryptic_splice_count": ncv_result.cryptic_splice_count,
                "utr_count": ncv_result.utr_count,
                "promoter_count": ncv_result.promoter_count,
                "clinvar_noncoding_count": ncv_result.clinvar_noncoding_count,
            }
            case.results = res
            db.commit()
            if ncv_result.total:
                _event(db, case, "info",
                       f"NCV analysis: {ncv_result.total} non-coding finding(s) — "
                       f"{ncv_result.cryptic_splice_count} cryptic splice, "
                       f"{ncv_result.utr_count} UTR, "
                       f"{ncv_result.promoter_count} promoter, "
                       f"{ncv_result.clinvar_noncoding_count} ClinVar non-coding")
            else:
                _event(db, case, "info", "NCV analysis: no potentially significant non-coding variants identified")
        except Exception as exc:
            _event(db, case, "warning", f"NCV analysis failed (non-fatal): {exc}")

    # 7b. Mitochondrial analysis -----------------------------------------------
    if case.case_type != "couple":
        _stage(db, case, "mito")
        try:
            mt_variants = [v for v in variants if v.get("chrom") == "MT"]
            mito_result = mito_analyse(mt_variants)
            res = dict(case.results or {})
            res["mito_findings"] = [
                {
                    "pos": f.pos, "ref": f.ref, "alt": f.alt,
                    "gene": f.gene, "hgvsc": f.hgvsc,
                    "heteroplasmy": round(f.heteroplasmy, 3) if f.heteroplasmy is not None else None,
                    "classification": f.classification,
                    "disease": f.disease, "note": f.note, "is_mito": True,
                }
                for f in mito_result.findings
            ]
            res["mito_flag"] = mito_result.flag
            case.results = res
            db.commit()
            if mito_result.data_available:
                _event(db, case, "info",
                       f"Mitochondrial analysis: {len(mito_result.findings)} finding(s), "
                       f"flag: {mito_result.flag}")
            else:
                _event(db, case, "info", "Mitochondrial analysis: no MT variants found")
        except Exception as exc:
            _event(db, case, "warning", f"Mitochondrial analysis failed (non-fatal): {exc}")

    # 8. CNV analysis — optional, only when BAM path(s) provided --------------
    has_bam = any(getattr(case.sample(r), "bam_path", None) for r in roles if case.sample(r))
    if has_bam:
        _stage(db, case, "cnv")
        cnv_calls_by_role: dict[str, list] = {}
        for role in roles:
            s = case.sample(role)
            bam = getattr(s, "bam_path", None) if s else None
            if not bam:
                continue
            _event(db, case, "info", f"Running CNV analysis for {role} from {Path(bam).name}")
            try:
                call_cns = run_cnvkit(Path(bam), work, log_file, role)
                calls = parse_cnv_calls(call_cns, s.sex) if call_cns else []
                cnv_calls_by_role[role] = [c.to_dict() for c in calls]
                sig = sum(1 for c in calls if c.significance == "likely_significant")
                if calls:
                    _event(db, case, "info",
                           f"CNV analysis ({role}): {len(calls)} calls, {sig} potentially significant")
                else:
                    _event(db, case, "info", f"CNV analysis ({role}): no CNVs above threshold")
            except Exception as exc:  # noqa: BLE001 - CNV failure must never abort SNV analysis
                _event(db, case, "warning", f"CNV analysis failed for {role} (non-fatal): {exc}")
        if cnv_calls_by_role:
            res = dict(case.results or {})
            res["cnv_calls"] = cnv_calls_by_role
            case.results = res
            db.commit()

    # 5. phenotype -------------------------------------------------------------
    _check_cancel(case.id)
    _stage(db, case, "phenotype")
    _phenotype(db, case, warnings)
    hpo_ids = [t["id"] for t in case.hpo_terms if not t.get("excluded")]

    # 6. prioritise & classify -------------------------------------------------
    _check_cancel(case.id)
    _stage(db, case, "prioritise")
    results: dict = dict(case.results or {})
    results["warnings"] = warnings
    results["stats"] = {"alt_records": n_records, "variant_gene_records_kept": len(variants)}

    if case.case_type == "couple":
        couple = couple_analysis(variants, kb, sexes)
        results["couple"] = couple
        results["candidates"] = []
        if case.consent_secondary:
            results["secondary"] = {r: secondary_findings(variants, kb, r, sexes.get(r), "couple") for r in roles}
        flag = rule_based_flag("couple", [], couple, False)
    else:
        parentage = bool(qc.get("parentage_confirmed")) if case.case_type == "trio" else False
        proband_vcf = case.sample("proband").vcf_path
        assumed = {s.role for s in case.samples if s.role in ("father", "mother")
                   and s.vcf_path != proband_vcf} if settings.trio_missing_as_ref else set()
        if assumed:
            warnings.append("Parents supplied as separate VCFs: proband variants absent from a parental VCF are "
                            "treated as reference in that parent (coverage not verified); de novo calls use PM6, not PS2")
        cands = prioritise(variants, case.case_type, kb, hpo_ids, sexes, affected, parentage, assumed)
        results["stats"]["candidates"] = len(cands)
        results["candidates"] = cands[:MAX_STORED_CANDIDATES]
        if case.consent_secondary:
            results["secondary"] = {primary_role: secondary_findings(variants, kb, primary_role,
                                                                     sexes.get(primary_role), case.case_type)}
        if case.consent_carrier:
            results["carrier"] = carrier_findings(variants, kb, primary_role, sexes.get(primary_role), case.case_type)
        flag = rule_based_flag(case.case_type, cands, None, bool(hpo_ids))
    results["gene_list"] = indication_genes(
        kb, hpo_ids, list((case.phenotype_ai or {}).get("suspected_genes") or []),
        settings.gene_list_size, settings.gene_list_min_score) if case.case_type != "couple" else []
    results["rule_flag"] = flag
    case.rule_flag = flag["flag"]
    case.results = results
    db.commit()
    _event(db, case, "info", f"Rule-based flag: {flag['flag']} - {flag['reason']}")

    _run_ai(db, case)
    _run_agent_skills(db, case)


def _phenotype(db, case: Case, warnings: list[str]) -> None:
    kb = load_kb()
    terms = list(case.manual_hpo or [])
    proband = case.proband
    history = (case.clinical_history or "").strip()

    if case.case_type != "couple" and history:
        # deterministic, LLM-independent floor: always run, regardless of whether AI is
        # configured. Free-text clinical history must never go completely unused just
        # because no API key is set - that gap previously let cases through with real
        # clinical text on file but zero phenotype signal reaching the ranking engine.
        local_terms = extract_from_text(kb, history)
        terms += local_terms
        if local_terms:
            _event(db, case, "info",
                  f"{len(local_terms)} phenotype term(s) matched directly from clinical history "
                  f"(no AI): {', '.join(t['name'] for t in local_terms[:6])}" +
                  ("..." if len(local_terms) > 6 else ""))

    if case.case_type != "couple" and history and ai.available():
        try:
            out, usage = ai.extract_phenotype(case.clinical_history, proband.age if proband else None,
                                              proband.sex if proband else None, _identifiers(case))
            case.phenotype_ai = out.model_dump()
            terms += [t.model_dump() for t in out.hpo_terms]
            if out.consanguinity is not None and not case.consanguinity:
                case.consanguinity = "yes" if out.consanguinity else "no"
        except ai.AIError as e:
            warnings.append(f"AI phenotype extraction failed: {e}")
            _event(db, case, "warning", f"AI phenotype extraction failed: {e}")
    elif case.case_type != "couple" and history and not ai.available():
        warnings.append("No AI configured - phenotype terms were matched directly from the clinical "
                        "history text instead (less thorough than AI extraction, but not skipped)")
    elif case.case_type != "couple" and not terms:
        warnings.append("No clinical history or HPO terms were provided - phenotype-driven ranking "
                        "disabled. A result cannot be confirmed as explaining the phenotype without this.")
    case.hpo_terms = validate_terms(kb, terms)
    dropped = len(terms) - len(case.hpo_terms)
    if dropped > 0 and kb.ontology:
        _event(db, case, "info", f"{dropped} HPO term(s) dropped as duplicate or not found in HPO")
    db.commit()


def _all_variants(results: dict) -> dict[str, dict]:
    pool: dict[str, dict] = {}
    for v in results.get("candidates", []):
        pool[v["key"]] = v
    for vs in (results.get("secondary") or {}).values():
        for v in vs:
            pool.setdefault(v["key"], v)
    for v in results.get("carrier") or []:
        pool.setdefault(v["key"], v)
    couple = results.get("couple") or {}
    for v in couple.get("partner1", []) + couple.get("partner2", []):
        pool.setdefault(v["key"], v)
    return pool


def _clinical_context(case: Case) -> dict:
    p = case.proband
    return {
        "age": p.age if p else None,
        "sex": p.sex if p else None,
        "indication": case.indication,
        "summary": (case.phenotype_ai or {}).get("summary") or ai.scrub(case.clinical_history, _identifiers(case))[:3000],
        "hpo_terms": [f"{t['id']} {t['name']}" + (" (excluded)" if t.get("excluded") else "") for t in case.hpo_terms],
        "family_history": ai.scrub(case.family_history or "", _identifiers(case)) or None,
        "consanguinity": case.consanguinity,
        "affected_parents": [s.role for s in case.samples if s.role in ("father", "mother") and s.affected],
        "partner_sexes": {s.role: s.sex for s in case.samples} if case.case_type == "couple" else None,
    }


def _run_ai(db, case: Case) -> None:
    results = case.results or {}
    pool = _all_variants(results)
    if not ai.available():
        _event(db, case, "stage", "[ai:skipped] AI interpretation skipped - AI assistant not configured")
        _event(db, case, "warning", "AI assistant is not configured (no API key set) - a rule-based draft was prepared instead. You can still review and edit everything below.")
        case.ai_result, case.ai_flag = None, None
        case.review = _with_report_fields(case, _with_audit(draft_from_rules(case, pool), pool))
        db.commit()
        return

    _stage(db, case, "ai")
    sec = []
    for vs in (results.get("secondary") or {}).values():
        sec += vs
    # Compact NCV findings for AI context — only high/possibly-pathogenic ones
    ncv_for_ai = [
        f for f in (results.get("ncv_findings") or [])
        if f.get("ncv_class") in ("likely_pathogenic", "possibly_pathogenic")
    ][:20]
    mito_for_ai = [
        f for f in (results.get("mito_findings") or [])
        if f.get("classification") in ("Pathogenic", "Uncertain Significance")
    ][:10]
    context = {
        "case_type": case.case_type,
        "clinical": _clinical_context(case),
        "qc": {"warnings": (case.qc or {}).get("warnings", []),
               "mendelian": (case.qc or {}).get("mendelian"),
               "samples": {r: {k: s.get(k) for k in ("inferred_sex", "declared_sex", "ti_tv", "roh_total_mb")}
                           for r, s in (case.qc or {}).get("samples", {}).items()}},
        "rule_flag": results.get("rule_flag"),
        "candidates": results.get("candidates", [])[: settings.ai_max_candidates],
        "couple": results.get("couple"),
        "secondary": sec,
        "carrier": results.get("carrier"),
        "ncv_candidates": ncv_for_ai,
        "mito_findings": mito_for_ai,
    }
    if case.case_type == "couple":
        c = results.get("couple") or {}
        context["candidates"] = c.get("partner1", []) + c.get("partner2", [])
    try:
        out, usage = ai.interpret(context)
    except ai.AIError as e:
        _event(db, case, "warning", f"AI assistant could not complete interpretation ({e}) - a rule-based draft was prepared instead. You can still review and edit everything below.")
        case.review = _with_report_fields(case, _with_audit(draft_from_rules(case, pool), pool))
        db.commit()
        return

    data = out.model_dump()
    attention = list(data["reviewer_attention"])
    findings = []
    for f in data["findings"]:
        v = pool.get(f["variant_key"])
        if v is None:
            attention.append(f"AI referenced unknown variant key {f['variant_key']} - ignored")
            continue
        removed = set(f["criteria_removed"])
        crit = [c for c in v["acmg"]["criteria"] if c["code"] not in removed]
        existing = {c["code"] for c in crit}
        for c in f["criteria_added"]:
            if c["code"] in existing:
                crit = [x for x in crit if x["code"] != c["code"]]
            crit.append(acmg._crit(c["code"], c["strength"], c["reason"], source="ai"))
        merged = acmg.reclassify({**v["acmg"], "criteria": crit})
        if merged["classification"] != f["classification"]:
            attention.append(
                f"{v['gene']} {v.get('hgvsc')}: AI stated '{f['classification']}' but criteria total "
                f"{merged['points']} points = '{merged['classification']}'; points-based class used")
        findings.append({**f, "acmg": merged, "include": f["report_section"] != "not_reported"})
    data["findings"] = findings
    data["reviewer_attention"] = attention
    hpo_ids = [t["id"] for t in (case.hpo_terms or []) if not t.get("excluded")]
    _enforce_per_finding_phenotype(data, findings, pool, hpo_ids)
    case.ai_result = data
    case.ai_usage = usage
    case.ai_flag = data["result_flag"]
    # Serialise Recommendation Pydantic objects to plain dicts for JSON storage
    recs = [r.model_dump() if hasattr(r, "model_dump") else r for r in data["recommendations"]]
    case.review = {
        "flag": data["result_flag"],
        "summary_line": data["summary_line"],
        "findings": findings,
        "ncv_findings": data.get("ncv_findings", []),
        "mito_findings": data.get("mito_findings", []),
        "clinical_interpretation": data["clinical_interpretation"],
        "recommendations": recs,
        "limitations": data["limitations"],
        "reviewer_attention": attention,
        "source": "ai",
    }
    case.review = _with_report_fields(case, _with_audit(case.review, pool))
    db.commit()
    _event(db, case, "info", f"AI flag: {data['result_flag']} - {data['flag_rationale']}")
    if case.rule_flag and case.rule_flag != data["result_flag"]:
        _event(db, case, "warning", f"AI flag ({data['result_flag']}) differs from rule-based flag ({case.rule_flag}) - review carefully")


def _enforce_per_finding_phenotype(data: dict, findings: list[dict], pool: dict[str, dict],
                                   hpo_ids: list[str]) -> None:
    """Hard per-finding phenotype guard.

    primary  requires phenotype_score >= 0.30  → downgrade to vus
    vus      requires phenotype_score > 0       → downgrade to not_reported

    Skipped when no HPO terms are present (no basis to judge phenotype fit)."""
    if not hpo_ids:
        return
    min_primary = 0.30
    for f in findings:
        v = pool.get(f.get("variant_key"), {})
        score = v.get("phenotype_score") or 0.0
        gene = v.get("gene", f.get("variant_key", "?"))
        hgvs = v.get("hgvsc") or v.get("variant_id", "")
        section = f.get("report_section")
        if section == "primary" and score < min_primary:
            f["report_section"] = "vus"
            f["include"] = True
            data["reviewer_attention"].insert(
                0,
                f"{gene} {hgvs}: moved from primary to VUS — phenotype score {score:.2f} is below "
                f"the {min_primary:.2f} required to claim this variant explains the phenotype. "
                "If the gene-disease link really fits this presentation, set it back to primary manually.")
        elif section == "vus" and score == 0.0:
            f["report_section"] = "not_reported"
            f["include"] = False
            data["reviewer_attention"].insert(
                0,
                f"{gene} {hgvs}: removed from VUS section — phenotype score is 0.00 (gene's known "
                "diseases share no HPO terms with this patient). It is kept in the candidates tab. "
                "If you believe this gene is relevant, add it back manually.")


def default_clinical_history(case: Case) -> str:
    p = case.proband
    if case.case_type == "couple":
        names = " and ".join(s.patient_id or s.name for s in case.samples)
        return f"{names} have been evaluated for carrier status of pathogenic variations."
    who = (p.patient_id or p.name) if p else "the patient"
    ind = (case.indication or "").strip().rstrip(".")
    if ind:
        # lower-case the first letter unless it starts an acronym (e.g. "GDD", "DNA")
        ind = ind if len(ind) > 1 and ind[1].isupper() else ind[0].lower() + ind[1:]
        text = f"Proband, {who}, is suspected to be affected with {ind} and has been evaluated for pathogenic variations."
    else:
        text = (case.phenotype_ai or {}).get("summary") or (case.clinical_history or "").strip()
    if case.case_type == "trio":
        text += " Parental samples were analysed to assess segregation of the variants identified."
    return text


def _with_report_fields(case: Case, review: dict) -> dict:
    """Report-level text the reviewer confirms: clinical history, CNV, NCV, mito statements."""
    review.setdefault("clinical_history_text", default_clinical_history(case))
    if case.case_type != "couple":
        if review.get("flag") == "NEGATIVE":  # the lab's standard negative-report recommendations
            review["recommendations"] = list(RECOMMENDATIONS_NEGATIVE)

        # ---- CNV -----------------------------------------------------------------
        all_cnv_dicts: list[dict] = []
        for role_calls in ((case.results or {}).get("cnv_calls") or {}).values():
            all_cnv_dicts.extend(role_calls)
        if all_cnv_dicts:
            calls = cnv_calls_from_dicts(all_cnv_dicts)
            review.setdefault("cnv_text", cnv_report_text(calls))
            review["reviewer_attention"] = [
                a for a in review.get("reviewer_attention", [])
                if "does not call copy-number" not in a
            ]
            sig = sum(1 for c in calls if c.significance == "likely_significant")
            if sig:
                review["reviewer_attention"] = list(review.get("reviewer_attention", [])) + [
                    f"CNV analysis identified {sig} potentially significant call(s) — review the CNV section carefully"]
        else:
            review.setdefault("cnv_text", CNV_NEGATIVE)
            review["reviewer_attention"] = list(review.get("reviewer_attention", [])) + [
                "CNV statement is the standard template wording. This tool does not call copy-number variants - "
                "confirm CNV analysis was performed, or edit the statement."]

        # ---- NCV -----------------------------------------------------------------
        ncv_findings = (case.results or {}).get("ncv_findings") or []
        if ncv_findings:
            # Build NCV text from stored findings
            from .ncv import NcvResult, NcvFinding, ncv_report_text as _ncv_text
            # Reconstruct a lightweight NcvResult for text generation
            fake_result = NcvResult(
                total=len(ncv_findings),
                cryptic_splice_count=sum(1 for f in ncv_findings if f.get("ncv_category", "").startswith("cryptic_splice")),
                utr_count=sum(1 for f in ncv_findings if f.get("ncv_category", "").startswith("utr")),
                promoter_count=sum(1 for f in ncv_findings if f.get("ncv_category") == "promoter_review"),
                clinvar_noncoding_count=sum(1 for f in ncv_findings if f.get("ncv_category") == "clinvar_noncoding"),
            )
            review.setdefault("ncv_text", _ncv_text(fake_result))
            lp_ncv = [f for f in ncv_findings if f.get("ncv_class") == "likely_pathogenic"]
            if lp_ncv:
                genes = ", ".join(sorted({f["gene"] for f in lp_ncv}))
                review["reviewer_attention"] = list(review.get("reviewer_attention", [])) + [
                    f"NCV analysis identified {len(lp_ncv)} likely-pathogenic non-coding variant(s) in {genes} — "
                    f"review the NCV section and confirm with orthogonal evidence."]
        else:
            review.setdefault("ncv_text",
                "Non-coding variant analysis was performed. No potentially significant "
                "non-coding variants were identified.")

        # ---- Mitochondrial -------------------------------------------------------
        mito_findings = (case.results or {}).get("mito_findings") or []
        mito_flag = (case.results or {}).get("mito_flag", "NOT_PERFORMED")
        if mito_findings:
            pathogenic_mito = [f for f in mito_findings if f.get("classification") == "Pathogenic"]
            if pathogenic_mito:
                review["reviewer_attention"] = list(review.get("reviewer_attention", [])) + [
                    f"Mitochondrial analysis: {len(pathogenic_mito)} confirmed-pathogenic mtDNA variant(s) "
                    f"identified — review the mitochondrial findings section."]
        if mito_flag == "NOT_PERFORMED":
            review.setdefault("mito_text", "No mitochondrial variants were detected in this sample.")

    return review


def _with_audit(review: dict, pool: dict[str, dict]) -> dict:
    """Surface ACMG self-audit violations and segregation cautions of reported variants
    to the reviewer, so they are visible without digging into the candidates table."""
    notes = list(review.get("reviewer_attention", []))
    for f in review.get("findings", []):
        v = pool.get(f["variant_key"], {})
        for a in (v.get("acmg") or {}).get("audit", []):
            notes.append(f"{v.get('gene')} {v.get('hgvsc') or v.get('variant_id')}: {a}")
        for n in v.get("model_notes", []):
            if "CAUTION:" in n:
                caution = n.split("CAUTION:", 1)[1].strip().rstrip(")")
                notes.append(f"{v.get('gene')} {v.get('hgvsc') or v.get('variant_id')}: {caution}")
    return {**review, "reviewer_attention": notes}


def draft_from_rules(case: Case, pool: dict[str, dict]) -> dict:
    rf = (case.results or {}).get("rule_flag") or {"flag": "NEGATIVE", "keys": [], "reason": ""}
    findings = []
    attention: list[str] = []
    section = "primary" if rf["flag"] == "POSITIVE" else ("carrier" if rf["flag"] == "CARRIER" else "vus")
    for k in rf.get("keys", []):
        v = pool.get(k)
        if not v:
            continue
        plp = acmg.is_plp(v) or clinvar_pathogenic(v)
        findings.append(_rule_finding(v, section if plp or section == "vus" else "vus"))
    for vs in ((case.results or {}).get("secondary") or {}).values():
        for v in vs:
            findings.append(_rule_finding(v, "secondary"))
    for v in (case.results or {}).get("carrier") or []:
        f = _rule_finding(v, "carrier")
        f["include"] = False  # carrier findings are supplementary; analyst opts in per finding
        findings.append(f)
    # one entry per variant: the first (most specific) section wins
    seen, unique = set(), []
    for f in findings:
        if f["variant_key"] not in seen:
            seen.add(f["variant_key"])
            unique.append(f)
    reported_keys = {f["variant_key"] for f in unique}
    for f in unique:
        v = pool[f["variant_key"]]
        if not acmg.is_plp(v) and clinvar_pathogenic(v):
            attention.append(
                f"{v['gene']} {v.get('hgvsc')}: ClinVar {v.get('clinvar_sig')} ({v.get('clinvar_stars')}*) but "
                f"automated criteria total {v['acmg']['points']} points ({v['acmg']['classification']}) - "
                "add the supporting evidence or set the classification before approval")
    # Flag ClinVar P/LP candidates excluded from primary due to weak phenotype match
    for c in (case.results or {}).get("candidates", []):
        if c["key"] in reported_keys:
            continue
        if clinvar_pathogenic(c) and not acmg.is_plp(c):
            ps = c.get("phenotype_score") or 0
            attention.append(
                f"{c['gene']} {c.get('hgvsc')}: ClinVar {c.get('clinvar_sig')} ({c.get('clinvar_stars')}*) — "
                f"not promoted to primary because phenotype match is weak (score {ps:.2f}). "
                "Review gene–disease relevance manually before reporting.")
    return {
        "flag": rf["flag"],
        "summary_line": rf["reason"],
        "findings": unique,
        "clinical_interpretation": "",
        "recommendations": [{"urgency": "RECOMMENDED", "text": "Genetic counselling is recommended to discuss these results."}],
        "limitations": [],
        "reviewer_attention": attention,
        "source": "rules",
    }


def _rule_finding(v: dict, section: str) -> dict:
    dis = (v.get("gene_info") or {}).get("diseases") or []
    return {
        "variant_key": v["key"], "report_section": section, "classification": v["acmg"]["classification"],
        "criteria_added": [], "criteria_removed": [],
        "disease": "; ".join(d["name"] for d in dis[:2]) or (v.get("clinvar_disease") or ""),
        "disease_inheritance": ", ".join((v.get("gene_info") or {}).get("inheritance", [])),
        "phenotype_fit": "not_applicable", "interpretation": "", "acmg": v["acmg"], "include": True,
    }


def _run_agent_skills(db, case: Case) -> None:
    """Run the agent orchestrator on the computed results.

    Executes evaluation-phase skills on ranked candidates and records the
    full agent execution log in case.agent_log. The main analysis results
    are unchanged — this is additive provenance tracking.
    """
    # Import skills to populate the registry before the agent runs
    from .agent import AnalysisAgent
    from .skills import (  # noqa: F401 — imports register skills as side effect
        acmg_evaluation,
        cadd_revel,
        clinvar_evidence,
        cnv_analysis,
        gene_disease,
        gnomad_analysis,
        hpo_matching,
        inheritance_analysis,
        mito_analysis,
        ncv_analysis,
        report_generation,
        spliceai_analysis,
        variant_prioritization,
        vcf_validation,
        vep_annotation,
    )

    results = case.results or {}
    candidates = results.get("candidates", [])
    # Pass the FULL variant pool to the agent so NCV and mito skills can access
    # non-coding and MT variants that are not in the coding candidates list.
    all_variants_pool: list[dict] = list({v["key"]: v for v in
                                          list(results.get("candidates") or []) +
                                          [v for vs in (results.get("secondary") or {}).values() for v in vs] +
                                          list(results.get("carrier") or [])}.values())
    hpo_ids = [t["id"] for t in case.hpo_terms if not t.get("excluded")]

    case_info = {
        "case_id": case.id,
        "case_type": case.case_type,
        "clinical_history": case.clinical_history or "",
        "manual_hpo": case.manual_hpo or [],
        "has_bam": any(getattr(case.sample(r), "bam_path", None)
                       for r in ROLES.get(case.case_type, []) if case.sample(r)),
    }
    runtime_inputs = {
        "variants": all_variants_pool,
        "candidates": candidates,
        "case_type": case.case_type,
        "hpo_ids": hpo_ids,
        "hpo_terms": case.hpo_terms,
        "rule_flag": results.get("rule_flag"),
        "secondary": results.get("secondary", {}),
        "carrier": results.get("carrier", []),
        "ncv_findings": results.get("ncv_findings", []),
        "mito_findings": results.get("mito_findings", []),
        "mito_flag": results.get("mito_flag", "NOT_PERFORMED"),
    }

    agent = AnalysisAgent()
    try:
        agent_result = agent.run(case_info, runtime_inputs)
        case.agent_log = agent_result
        db.commit()
        summary = agent_result["summary"]
        _event(
            db, case, "info",
            f"Agent completed: {summary['successful']}/{summary['total_steps']} steps, "
            f"{summary['dynamic_steps_added']} dynamic step(s) added",
        )
    except Exception as exc:  # noqa: BLE001
        log.exception("Agent execution failed for case %s", case.id)
        _event(db, case, "warning", f"Agent skill execution failed (non-fatal): {exc}")


def _iso(dt) -> str:
    """SQLite returns naive datetimes that are really UTC; mark them so browsers convert correctly."""
    return (dt if dt.tzinfo else dt.replace(tzinfo=timezone.utc)).isoformat()


def progress(case: Case) -> list[dict]:
    """State of every pipeline step for the latest run: done / current / pending /
    skipped / failed, with start time and duration, derived from the event log."""
    events = list(case.events)
    run_start = 0
    for i, e in enumerate(events):
        if e.kind == "info" and e.message in ("Analysis queued", "Re-running AI interpretation"):
            run_start = i
    ai_only = run_start < len(events) and events[run_start].message == "Re-running AI interpretation"
    started, skipped, finished_at = {}, set(), None
    for e in events[run_start:]:
        if e.kind == "stage" and e.message.startswith("["):
            key = e.message[1:e.message.index("]")]
            if key.endswith(":skipped"):
                skipped.add(key.split(":")[0])
            else:
                started[key] = e.at
        elif e.kind == "info" and e.message.startswith("Analysis complete"):
            finished_at = e.at
    order = [k for k, _, _ in STEPS]
    status, cur = case.status, case.stage
    out = []
    for idx, (key, label, desc) in enumerate(STEPS):
        state = "pending"
        if key == "approved":
            state = "done" if status == "approved" else "pending"
        elif key == "review":
            state = "done" if status == "approved" else ("current" if status == "review" else "pending")
        elif key in skipped:
            state = "skipped"
        elif ai_only and order.index(key) < order.index("ai"):
            state = "done"
        elif key in started:
            if status == "failed" and cur == key:
                state = "failed"
            elif status in ("processing", "queued") and cur == key:
                state = "current"
            else:
                state = "done"
        elif status in ("review", "approved") and key not in ("review", "approved"):
            state = "done" if not ai_only else state
        t0 = started.get(key)
        t1 = None
        if t0:
            later = [started[k] for k in order[idx + 1:] if k in started]
            t1 = min(later) if later else (finished_at if state == "done" else None)
        out.append({"key": key, "label": label, "desc": desc, "state": state,
                    "started": _iso(t0) if t0 else None,
                    "seconds": round((t1 - t0).total_seconds(), 1) if t0 and t1 else None})
    return out
