"""CNVkit-based CNV calling for single-sample WES.

Runs CNVkit with a flat reference (no matched normal).
Produces a list of CNV calls that are integrated into the report.
"""
from __future__ import annotations

import csv
import logging
import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .config import settings

log = logging.getLogger(__name__)


@dataclass
class CnvCall:
    chrom: str
    start: int
    end: int
    gene: str           # gene(s) overlapping this segment
    log2: float         # log2 copy ratio
    cn: int             # integer copy number call
    depth: float
    weight: float
    size_kb: float = 0.0
    var_type: str = ""  # "DEL" | "DUP"
    significance: str = ""  # "likely_significant" | "uncertain" | "likely_benign"

    @property
    def key(self) -> str:
        return f"cnv:{self.chrom}:{self.start}-{self.end}:{self.gene or 'intergenic'}"

    def to_dict(self) -> dict:
        return {
            "key": self.key,
            "chrom": self.chrom, "start": self.start, "end": self.end,
            "gene": self.gene, "log2": round(self.log2, 3), "cn": self.cn,
            "depth": round(self.depth, 1), "size_kb": round(self.size_kb, 1),
            "var_type": self.var_type, "significance": self.significance,
            "is_cnv": True,
        }


def _cnvkit_path() -> str:
    """Find cnvkit.py: project tools_bin first, then .venv/bin, then PATH."""
    for candidate in (
        settings.tool("cnvkit.py"),
        str(Path(__file__).resolve().parent.parent / ".venv" / "bin" / "cnvkit.py"),
        "cnvkit.py",
    ):
        if shutil.which(candidate):
            return candidate
    return "cnvkit.py"


def cnvkit_available() -> bool:
    return shutil.which(_cnvkit_path()) is not None


def _cnvkit(args: list[str], log_file: Path) -> None:
    tool = _cnvkit_path()
    if not shutil.which(tool):
        tool = "cnvkit.py"
    cmd = [tool] + args
    log.info("cnvkit: %s", " ".join(cmd))
    env = dict(os.environ)
    # Prepend the wes tools bin and the exome conda env (which has R + DNAcopy for CBS)
    _exome_r_bin = "/home/anderson/miniforge3/envs/exome/bin"
    env["PATH"] = f"{settings.tools_bin}{os.pathsep}{_exome_r_bin}{os.pathsep}{env.get('PATH', '')}"
    with open(log_file, "a") as lf:
        lf.write("$ " + " ".join(cmd) + "\n")
        lf.flush()
        proc = subprocess.run(cmd, stdout=lf, stderr=lf, env=env)
    if proc.returncode != 0:
        tail = log_file.read_text()[-1500:]
        raise RuntimeError(f"cnvkit failed ({cmd[1]})\n{tail}")


def run_cnvkit(bam_path: Path, work: Path, log_file: Path, role: str = "proband") -> Path | None:
    """Run CNVkit on a BAM file and return path to the .call.cns file, or None on failure."""
    if not cnvkit_available():
        log.warning("cnvkit.py not found — CNV analysis skipped (run scripts/setup_cnv.sh)")
        return None

    # Locate BAM index
    bai = Path(str(bam_path) + ".bai")
    if not bai.exists():
        bai2 = bam_path.with_suffix(".bai")
        if bai2.exists():
            bai = bai2
        else:
            log.warning("BAM index (.bai) not found for %s — CNV analysis skipped", bam_path)
            return None

    targets_bed = settings.targets_bed
    if not targets_bed or not Path(targets_bed).exists():
        log.warning("Targets BED missing — CNV analysis skipped")
        return None

    cnv_dir = work / f"cnv_{role}"
    cnv_dir.mkdir(parents=True, exist_ok=True)

    antitarget_bed = cnv_dir / "antitargets.bed"
    target_cnn = cnv_dir / f"{role}.targetcoverage.cnn"
    antitarget_cnn = cnv_dir / f"{role}.antitargetcoverage.cnn"
    flat_ref = cnv_dir / "flat_reference.cnn"
    cnr = cnv_dir / f"{role}.cnr"
    cns = cnv_dir / f"{role}.cns"
    call_cns = cnv_dir / f"{role}.call.cns"

    # CNVkit 0.9.x has a column-detection bug with BED3 files (pysam bedcov returns
    # 4 columns but the parser expects 5 when both trailing fields look numeric).
    # Workaround: add a name column to make it BED4 so the heuristic fires correctly.
    bed4 = cnv_dir / "targets.bed4"
    with open(targets_bed) as fin, open(bed4, "w") as fout:
        for line in fin:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and not line.startswith("#"):
                name = parts[3] if len(parts) > 3 else f"{parts[0]}_{parts[1]}_{parts[2]}"
                fout.write("\t".join([parts[0], parts[1], parts[2], name]) + "\n")
            else:
                fout.write(line)

    # Detect whether R + DNAcopy are available; if not, fall back to pure-Python HMM.
    import shutil as _shutil
    _rscript = (_shutil.which("Rscript") or
                _shutil.which("/home/anderson/miniforge3/envs/exome/bin/Rscript"))
    _seg_method = "cbs" if _rscript else "hmm"
    if not _rscript:
        log.info("Rscript not found — using HMM segmentation (install R + DNAcopy for CBS)")

    try:
        _cnvkit(["antitarget", str(bed4), "-o", str(antitarget_bed)], log_file)
        _cnvkit(["coverage", str(bam_path), str(bed4), "-o", str(target_cnn)], log_file)
        _cnvkit(["coverage", str(bam_path), str(antitarget_bed), "-o", str(antitarget_cnn)], log_file)
        ref_cmd = ["reference", "-o", str(flat_ref), str(target_cnn), str(antitarget_cnn)]
        if settings.fasta.exists():
            ref_cmd += ["-f", str(settings.fasta)]
        _cnvkit(ref_cmd, log_file)
        _cnvkit(["fix", str(target_cnn), str(antitarget_cnn), str(flat_ref), "-o", str(cnr)], log_file)
        seg_cmd = ["segment", str(cnr), "--method", _seg_method, "-o", str(cns)]
        _cnvkit(seg_cmd, log_file)
        # --filter ci requires CBS confidence intervals; omit it for HMM output
        call_cmd = ["call", str(cns), "-o", str(call_cns)]
        if _seg_method == "cbs":
            call_cmd += ["--filter", "ci"]
        _cnvkit(call_cmd, log_file)
        return call_cns if call_cns.exists() else None
    except RuntimeError as e:
        log.error("CNVkit failed for %s: %s", role, e)
        return None


def parse_cnv_calls(call_cns: Path, sex: str | None = None) -> list[CnvCall]:
    """Parse CNVkit .call.cns output into CnvCall objects."""
    calls: list[CnvCall] = []
    if not call_cns or not call_cns.exists():
        return calls
    with open(call_cns, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            try:
                chrom = row.get("chromosome", "")
                start = int(row.get("start", 0))
                end = int(row.get("end", 0))
                log2 = float(row.get("log2", 0))
                cn_raw = row.get("cn", "")
                cn = int(cn_raw) if cn_raw not in ("", ".", None) else _log2_to_cn(log2, chrom, sex)
                depth = float(row.get("depth", 0) or 0)
                weight = float(row.get("weight", 0) or 0)
                gene = (row.get("gene") or "").strip() or "intergenic"
                size_kb = (end - start) / 1000.0
                expected_cn = 1 if (sex == "male" and chrom in ("X", "Y")) else 2
                if cn < expected_cn:
                    var_type = "DEL"
                elif cn > expected_cn:
                    var_type = "DUP"
                else:
                    continue  # diploid
                calls.append(CnvCall(
                    chrom=chrom, start=start, end=end, gene=gene,
                    log2=log2, cn=cn, depth=depth, weight=weight,
                    size_kb=size_kb, var_type=var_type,
                    significance=_assess_significance(size_kb, gene),
                ))
            except (ValueError, TypeError):
                continue
    calls.sort(key=lambda c: -c.size_kb)
    return calls


def _log2_to_cn(log2: float, chrom: str, sex: str | None) -> int:
    baseline = 1 if sex == "male" and chrom in ("X", "Y") else 2
    return max(0, round(baseline * (2 ** log2)))


def _assess_significance(size_kb: float, gene: str) -> str:
    """Basic significance heuristic. Full ClinGen CNV classification requires manual review."""
    from .resources import ACMG_SF_V3_2
    genes = {g.strip() for g in gene.replace(",", " ").split() if g.strip()}
    if any(g in ACMG_SF_V3_2 for g in genes):
        return "likely_significant"
    if size_kb >= 1000:
        return "likely_significant"
    if size_kb >= 100:
        return "uncertain"
    return "likely_benign"


def cnv_report_text(calls: list[CnvCall]) -> str:
    """Generate the cnv_text summary for the report."""
    if not calls:
        return "Copy number variant analysis was performed using CNVkit. No copy number variants were identified above the detection threshold."
    significant = [c for c in calls if c.significance == "likely_significant"]
    uncertain = [c for c in calls if c.significance == "uncertain"]
    lines = ["Copy number variant analysis was performed using CNVkit."]
    if significant:
        for c in significant[:5]:
            vtype = "Deletion" if c.var_type == "DEL" else "Duplication"
            lines.append(
                f"{vtype} at {c.chrom}:{c.start:,}-{c.end:,} ({c.size_kb:.0f} kb), "
                f"CN={c.cn}, affecting {c.gene}. This CNV is considered potentially significant "
                f"and requires clinical correlation."
            )
    if uncertain:
        lines.append(
            f"{len(uncertain)} CNV(s) of uncertain significance were identified; "
            f"clinical interpretation is required."
        )
    if not significant and not uncertain:
        lines.append("No significant or uncertain CNVs were identified.")
    return " ".join(lines)


def cnv_calls_from_dicts(dicts: list[dict]) -> list[CnvCall]:
    """Reconstruct CnvCall objects from serialised dicts (e.g. from case.results)."""
    out = []
    for d in dicts:
        try:
            out.append(CnvCall(
                chrom=d["chrom"], start=d["start"], end=d["end"], gene=d["gene"],
                log2=d["log2"], cn=d["cn"], depth=d.get("depth", 0.0),
                weight=0.0, size_kb=d["size_kb"], var_type=d["var_type"],
                significance=d["significance"],
            ))
        except (KeyError, TypeError):
            continue
    return out
