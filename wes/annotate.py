"""VCF preprocessing (bcftools) and offline annotation (Ensembl VEP).

Produces one normalised, multi-sample, VEP-annotated VCF per case whose sample
columns are renamed to their roles (proband/father/mother/partner1/partner2).
"""
from __future__ import annotations

import logging
import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .config import settings
from .vcf import iter_records, normalise_chrom, read_header

log = logging.getLogger(__name__)

PRIMARY_CONTIGS = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]


class PipelineError(RuntimeError):
    pass


@dataclass
class SampleInput:
    role: str           # proband | father | mother | partner1 | partner2
    vcf: Path
    sample_id: str      # column name inside the VCF


def _tool_env() -> dict[str, str]:
    # VEP's shebang is "env perl": the bioconda perl must win over the system one
    env = dict(os.environ)
    env["PATH"] = f"{settings.tools_bin}{os.pathsep}{env.get('PATH', '')}"
    return env


class CancelledError(Exception):
    pass


def _run(cmd: list[str], log_file: Path, stdin=None, cancel=None) -> None:
    import threading
    log.info("run: %s", " ".join(cmd))
    with open(log_file, "a") as lf:
        lf.write("$ " + " ".join(cmd) + "\n")
        lf.flush()
        proc = subprocess.Popen(cmd, stdout=lf, stderr=lf, stdin=stdin, env=_tool_env())
        while True:
            try:
                proc.wait(timeout=1.0)
                break
            except subprocess.TimeoutExpired:
                if cancel is not None and cancel.is_set():
                    proc.kill()
                    proc.wait()
                    raise CancelledError("Analysis stopped by user")
    if proc.returncode != 0:
        tail = log_file.read_text()[-2000:]
        raise PipelineError(f"Command failed ({proc.returncode}): {cmd[0]}\n{tail}")


def tools_available() -> dict[str, bool]:
    return {
        "bcftools": shutil.which(settings.tool("bcftools")) is not None,
        "tabix": shutil.which(settings.tool("tabix")) is not None,
        "vep": shutil.which(settings.tool("vep")) is not None,
        "vep_cache": settings.vep_cache.exists() and any(settings.vep_cache.glob("homo_sapiens*/*GRCh38")),
        "fasta": settings.fasta.exists(),
        "clinvar": settings.clinvar_vcf.exists(),
        "alphamissense": settings.alphamissense.exists(),
        "revel": settings.revel.exists(),
        "spliceai": settings.spliceai_snv.exists(),
        "cadd": settings.cadd_snv.exists(),
        "cnvkit": shutil.which("cnvkit.py") is not None or shutil.which(settings.tool("cnvkit.py")) is not None,
    }


def _chr_map(work: Path) -> Path:
    p = work / "chr_rename.txt"
    lines = [f"chr{c}\t{c}" for c in PRIMARY_CONTIGS if c != "MT"] + ["chrM\tMT", "chrMT\tMT"]
    p.write_text("\n".join(lines) + "\n")
    return p


def _targets_bed(work: Path) -> Path | None:
    """Capture-target BED in Ensembl contig names, padded to keep splice sites."""
    src = settings.targets_bed
    if not src or not Path(src).exists():
        return None
    out = work / "targets.padded.bed"
    pad = settings.targets_padding
    with open(src) as fin, open(out, "w") as fout:
        for line in fin:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c, start, end = line.split("\t")[:3]
            c = normalise_chrom(c)
            fout.write(f"{c}\t{max(0, int(start) - pad)}\t{int(end) + pad}\n")
    return out


def preprocess(inputs: list[SampleInput], work: Path, log_file: Path, cancel=None) -> Path:
    """Subset, rename, normalise and merge input VCFs. Returns a bgzipped VCF
    containing only sites where at least one sample carries an ALT allele."""
    bcftools = settings.tool("bcftools")
    if shutil.which(bcftools) is None:
        raise PipelineError("bcftools not found - run scripts/setup_tools.sh")
    work.mkdir(parents=True, exist_ok=True)
    chr_map = _chr_map(work)
    targets = ",".join(PRIMARY_CONTIGS)
    use_fasta = settings.fasta.exists()
    target_bed = _targets_bed(work)

    # group by source file so one multi-sample VCF is processed once
    by_file: dict[Path, list[SampleInput]] = {}
    for si in inputs:
        by_file.setdefault(si.vcf, []).append(si)

    normed: list[Path] = []
    for idx, (vcf, sis) in enumerate(by_file.items()):
        rename = work / f"samples_{idx}.txt"
        rename.write_text("".join(f"{si.sample_id}\t{si.role}\n" for si in sis))
        sub = work / f"in_{idx}.subset.vcf.gz"
        _run([bcftools, "view", "-s", ",".join(si.sample_id for si in sis), "--force-samples",
              "-Oz", "-o", str(sub), str(vcf)], log_file, cancel=cancel)
        ren = work / f"in_{idx}.renamed.vcf.gz"
        _run([bcftools, "annotate", "--rename-chrs", str(chr_map), "-Oz", "-o", str(ren), str(sub)], log_file, cancel=cancel)
        ren2 = work / f"in_{idx}.roles.vcf.gz"
        _run([bcftools, "reheader", "-s", str(rename), "-o", str(ren2), str(ren)], log_file, cancel=cancel)
        out = work / f"in_{idx}.norm.vcf.gz"
        norm = [bcftools, "norm", "-m", "-any", "-t", targets, "-Oz", "-o", str(out)]
        if use_fasta:
            norm += ["-f", str(settings.fasta), "--check-ref", "ws"]
        _run(norm + [str(ren2)], log_file, cancel=cancel)
        _run([bcftools, "sort", "-Oz", "-o", str(out) + ".sorted.vcf.gz", str(out)], log_file, cancel=cancel)
        Path(str(out) + ".sorted.vcf.gz").replace(out)
        if target_bed:
            _run([bcftools, "view", "-T", str(target_bed), "-Oz", "-o", str(out) + ".ontarget.vcf.gz", str(out)], log_file, cancel=cancel)
            Path(str(out) + ".ontarget.vcf.gz").replace(out)
        _run([bcftools, "index", "-f", "-t", str(out)], log_file, cancel=cancel)
        normed.append(out)

    if len(normed) > 1:
        merged = work / "merged.vcf.gz"
        _run([bcftools, "merge", "-m", "none", "-Oz", "-o", str(merged)] + [str(p) for p in normed], log_file, cancel=cancel)
    else:
        merged = normed[0]

    final = work / "case.alt.vcf.gz"
    # keep sites where any sample carries an ALT; drop gVCF symbolic alleles
    alt_only = work / "case.alt.tmp.vcf.gz"
    _run([bcftools, "view", "-i", 'GT="alt"', "-Oz", "-o", str(alt_only), str(merged)], log_file, cancel=cancel)
    _run([bcftools, "view", "-e", 'ALT="<NON_REF>" || ALT="<*>"', "-Oz", "-o", str(final), str(alt_only)], log_file, cancel=cancel)
    _run([bcftools, "index", "-f", "-t", str(final)], log_file, cancel=cancel)
    return final


def vep_command(inp: Path, out: Path) -> list[str]:
    s = settings
    cmd = [
        s.tool("vep"), "--offline", "--cache", "--dir_cache", str(s.vep_cache),
        "--assembly", "GRCh38", "--species", "homo_sapiens",
        "-i", str(inp), "-o", str(out), "--vcf", "--compress_output", "bgzip",
        "--force_overwrite", "--no_stats", "--fork", str(s.vep_forks), "--buffer_size", str(s.vep_buffer),
        "--symbol", "--numbers", "--canonical", "--mane", "--biotype", "--protein", "--variant_class",
        "--sift", "b", "--polyphen", "b",
        "--af_gnomade", "--af_gnomadg", "--max_af", "--check_existing",
        "--per_gene", "--pick_order", "mane_select,canonical,appris,tsl,biotype,ccds,rank,length",
    ]
    plugin_dirs = sorted((s.tools_bin.parent / "share").glob("ensembl-vep-*"))
    if plugin_dirs:  # bioconda ships the plugin modules here
        cmd += ["--dir_plugins", str(plugin_dirs[-1])]
    if s.fasta.exists():
        cmd += ["--fasta", str(s.fasta), "--hgvs"]
    if s.clinvar_vcf.exists():
        cmd += ["--custom",
                f"file={s.clinvar_vcf},short_name=ClinVar,format=vcf,type=exact,coords=0,"
                "fields=CLNSIG%CLNREVSTAT%CLNDN%CLNSIGCONF%ALLELEID"]
    if s.alphamissense.exists():
        cmd += ["--plugin", f"AlphaMissense,file={s.alphamissense}"]
    if s.revel.exists():
        cmd += ["--plugin", f"REVEL,file={s.revel}"]
    if s.spliceai_snv.exists() and s.spliceai_indel.exists():
        cmd += ["--plugin", f"SpliceAI,snv={s.spliceai_snv},indel={s.spliceai_indel}"]
    if s.cadd_snv.exists() and s.cadd_indel.exists():
        cmd += ["--plugin", f"CADD,snv={s.cadd_snv},indel={s.cadd_indel}"]
    return cmd


# ---------------------------------------------------------------------------
# Ensembl VEP REST fallback — used when local VEP / cache is not installed
# ---------------------------------------------------------------------------

_REST_HOST = "https://rest.ensembl.org"
_REST_PATH = "/vep/homo_sapiens/region"
_REST_BATCH = 200   # Ensembl hard-caps POST batches at 200
_REST_TIMEOUT = 90  # seconds

# Minimal CSQ field set understood by wes/variants.py
_CSQ_FIELDS = (
    "Allele|Consequence|IMPACT|SYMBOL|HGVSc|HGVSp|EXON|BIOTYPE"
    "|ClinVar_CLNSIG|ClinVar_CLNREVSTAT|CADD_PHRED"
    "|gnomADe_AF|gnomADg_AF|SIFT|PolyPhen"
)
_CSQ_FIELD_LIST = _CSQ_FIELDS.split("|")


def _vep_region(chrom: str, pos: int, ref: str, alt: str) -> str:
    """Format a variant for the VEP REST regions list."""
    bare = chrom.replace("chr", "").replace("Chr", "")
    end = pos + max(len(ref), 1) - 1
    return f"{bare} {pos} {end} {ref}/{alt}"


def _vep_rest_batch(regions: list[str]) -> list[dict]:
    import json
    import urllib.request

    payload = json.dumps({"regions": regions}).encode()
    req = urllib.request.Request(
        _REST_HOST + _REST_PATH,
        data=payload,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=_REST_TIMEOUT) as resp:
        return json.loads(resp.read())


def _extract_rest_annotation(result: dict, alt: str) -> dict:
    """Map one VEP REST result to the CSQ field dict wes/variants.py expects."""
    most_severe = result.get("most_severe_consequence", "")
    gene = impact = hgvsc = hgvsp = exon = biotype = sift = polyphen = ""
    cadd: float | None = None

    for tc in result.get("transcript_consequences", []):
        terms = tc.get("consequence_terms") or []
        is_primary = most_severe in terms
        if is_primary or not gene:
            gene = tc.get("gene_symbol") or gene
            impact = tc.get("impact") or impact
            hgvsc = tc.get("hgvsc") or hgvsc
            hgvsp = tc.get("hgvsp") or hgvsp
            exon = tc.get("exon") or exon
            biotype = tc.get("biotype") or biotype
            if tc.get("sift_prediction") and not sift:
                sift = tc["sift_prediction"]
            if tc.get("polyphen_prediction") and not polyphen:
                polyphen = tc["polyphen_prediction"]
            if tc.get("cadd_phred") and cadd is None:
                cadd = tc["cadd_phred"]
            if is_primary:
                break

    gnomad_af: float | None = None
    clinvar_sig = ""

    for cv in result.get("colocated_variants", []):
        # gnomAD AF: take the highest exome AF seen across alleles at this site
        for allele_data in (cv.get("frequencies") or {}).values():
            af = allele_data.get("gnomade") or allele_data.get("gnomad")
            if af is not None and (gnomad_af is None or af > gnomad_af):
                gnomad_af = af
        # ClinVar: use allele-specific field only
        if not clinvar_sig:
            raw = cv.get("clin_sig_allele") or ""
            if isinstance(raw, str):
                for entry in raw.split(";"):
                    parts = entry.split(":", 1)
                    if len(parts) == 2 and parts[0].strip() == alt:
                        clinvar_sig = parts[1].strip().replace(" ", "_")

    return {
        "Allele": alt,
        "Consequence": most_severe,
        "IMPACT": impact,
        "SYMBOL": gene,
        "HGVSc": hgvsc,
        "HGVSp": hgvsp,
        "EXON": exon,
        "BIOTYPE": biotype,
        "ClinVar_CLNSIG": clinvar_sig,
        "ClinVar_CLNREVSTAT": "",   # REST does not expose review stars reliably
        "CADD_PHRED": str(cadd) if cadd is not None else "",
        "gnomADe_AF": str(gnomad_af) if gnomad_af is not None else "",
        "gnomADg_AF": "",
        "SIFT": sift,
        "PolyPhen": polyphen,
    }


def annotate_via_rest(inp: Path, work: Path, log_file: Path) -> Path:
    """Annotate a preprocessed VCF using Ensembl VEP REST API (no local install needed)."""
    import time

    hdr = read_header(inp)
    records = list(iter_records(inp, hdr))

    with open(log_file, "a") as lf:
        lf.write(f"[vep-rest] annotating {len(records)} variants via {_REST_HOST}\n")
    log.info("vep-rest: annotating %d variant(s) via Ensembl REST API", len(records))

    # Build parallel lists: region string ↔ record
    region_strings = [_vep_region(r.chrom, r.pos, r.ref, r.alt) for r in records]

    ann_by_key: dict[tuple, dict] = {}
    for i in range(0, len(region_strings), _REST_BATCH):
        batch = region_strings[i: i + _REST_BATCH]
        try:
            results = _vep_rest_batch(batch)
            for res in results:
                bare = str(res.get("seq_region_name", ""))
                start = res.get("start")
                allele_str = res.get("allele_string", "")
                parts = allele_str.split("/", 1)
                vep_ref = parts[0] if parts else ""
                vep_alt = parts[1] if len(parts) > 1 else ""
                # Match back to our VcfRecord by chrom + pos + ref + alt
                for rec in records:
                    chrom_bare = rec.chrom.replace("chr", "").replace("Chr", "")
                    if chrom_bare == bare and rec.pos == start and rec.ref == vep_ref and rec.alt == vep_alt:
                        ann_by_key[(rec.chrom, rec.pos, rec.ref, rec.alt)] = _extract_rest_annotation(res, rec.alt)
                        break
        except Exception as exc:
            log.warning("vep-rest batch %d/%d failed: %s", i // _REST_BATCH + 1,
                        (len(region_strings) + _REST_BATCH - 1) // _REST_BATCH, exc)
            with open(log_file, "a") as lf:
                lf.write(f"[vep-rest] batch {i // _REST_BATCH + 1} error: {exc}\n")
        if i + _REST_BATCH < len(region_strings):
            time.sleep(0.1)

    # Write a plain VCF with synthetic CSQ fields
    out = work / "case.vep.vcf"
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##reference=GRCh38\n")
        fh.write(
            f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from '
            f'Ensembl REST VEP. Format: {_CSQ_FIELDS}">\n'
        )
        for sname in hdr.samples:
            fh.write(f"##SAMPLE=<ID={sname}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(hdr.samples) + "\n")

        for rec in records:
            ann = ann_by_key.get((rec.chrom, rec.pos, rec.ref, rec.alt), {})
            csq = "|".join(ann.get(f, "") for f in _CSQ_FIELD_LIST)
            info = f"CSQ={csq}"

            gt_cols = []
            for sname in hdr.samples:
                gt = rec.genotypes.get(sname)
                if gt:
                    dp = str(gt.dp) if gt.dp is not None else "."
                    gq = str(gt.gq) if gt.gq is not None else "."
                    gt_cols.append(f"{gt.gt}:{dp}:{gq}")
                else:
                    gt_cols.append("./.:.:.")

            fh.write(
                f"{rec.chrom}\t{rec.pos}\t{rec.id or '.'}\t{rec.ref}\t{rec.alt}"
                f"\t.\tPASS\t{info}\tGT:DP:GQ\t" + "\t".join(gt_cols) + "\n"
            )

    n_ann = len(ann_by_key)
    log.info("vep-rest: annotated %d/%d variant(s)", n_ann, len(records))
    with open(log_file, "a") as lf:
        lf.write(f"[vep-rest] annotated {n_ann}/{len(records)} variant(s) → {out}\n")
    return out


def annotate(inp: Path, work: Path, log_file: Path, cancel=None) -> Path:
    avail = tools_available()
    if avail["vep"] and avail["vep_cache"]:
        out = work / "case.vep.vcf.gz"
        _run(vep_command(inp, out), log_file, cancel=cancel)
        return out
    # Local VEP or its cache is missing — fall back to Ensembl VEP REST API
    log.warning("Local VEP unavailable — falling back to Ensembl VEP REST API for annotation")
    with open(log_file, "a") as lf:
        lf.write("[annotate] Local VEP not found or cache missing — using Ensembl REST API\n")
    return annotate_via_rest(inp, work, log_file)


def prepare_case_vcf(inputs: list[SampleInput], work: Path, log_file: Path, cancel=None) -> Path:
    """Full preprocessing + annotation. If a single input VCF is already
    VEP-annotated (has CSQ), it is used as-is after sample renaming in Python."""
    if len({si.vcf for si in inputs}) == 1 and read_header(inputs[0].vcf).is_vep_annotated:
        log.info("input already VEP-annotated; skipping preprocessing/annotation")
        return inputs[0].vcf
    pre = preprocess(inputs, work, log_file, cancel=cancel)
    return annotate(pre, work, log_file, cancel=cancel)
