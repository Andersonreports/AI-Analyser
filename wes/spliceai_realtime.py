"""On-the-fly SpliceAI scoring using the spliceai Python package.

Used as a fallback when precomputed score files are not installed.
Requires: pip install spliceai tensorflow-cpu pyfaidx
         (run scripts/setup_spliceai.sh)

The Annotator is loaded once per process (lazy singleton) so model
loading overhead (~15-30s on CPU) is paid only on the first scored case.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    pass

log = logging.getLogger(__name__)

_NCV_CONSEQUENCES = {
    "intron_variant", "splice_region_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "splice_donor_5th_base_variant",
    "5_prime_UTR_variant", "3_prime_UTR_variant", "upstream_gene_variant",
}

_annotator = None   # module-level singleton


def _load_annotator(fasta: Path):
    """Load the SpliceAI Annotator singleton (models load once, ~15-30s)."""
    global _annotator
    if _annotator is not None:
        return _annotator
    try:
        import os
        os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")   # suppress TF noise
        from spliceai.utils import Annotator                  # noqa: PLC0415
        log.info("spliceai-realtime: loading models (first use, ~15–30 s) …")
        _annotator = Annotator(str(fasta), "grch38")
        log.info("spliceai-realtime: models loaded")
        return _annotator
    except Exception as exc:
        log.warning("spliceai-realtime: could not load Annotator: %s", exc)
        return None


@dataclass
class _MockRecord:
    """Minimal VCF-record-like object for spliceai.utils.get_delta_scores."""
    chrom: str
    pos: int
    ref: str
    alts: list[str]


def spliceai_available() -> bool:
    """True if the spliceai Python package (and keras) can be imported.

    Note: spliceai/__init__.py registers a SIGINT handler; call this once
    from the main thread at startup so background threads get the cached module.
    """
    import sys
    if "spliceai" not in sys.modules:
        # First import must happen in the main thread (signal.signal restriction).
        # Return False here rather than crashing; the lifespan hook pre-warms us.
        import threading
        if threading.current_thread() is not threading.main_thread():
            return False
    try:
        import spliceai  # noqa: F401
        import keras     # noqa: F401
        return True
    except (ImportError, ValueError):
        return False


def annotate_realtime(variants: list[dict], fasta: Path,
                      distance: int = 500) -> int:
    """Add SpliceAI scores in-place to variants that lack them.

    Only processes variants in NCV-relevant consequence classes and without
    an existing SpliceAI score (from the VEP plugin).

    Returns the number of variants that were scored.
    """
    if not fasta.exists():
        log.warning("spliceai-realtime: fasta not found at %s — skipping", fasta)
        return 0

    ann = _load_annotator(fasta)
    if ann is None:
        return 0

    try:
        from spliceai.utils import get_delta_scores  # noqa: PLC0415
    except ImportError:
        return 0

    candidates = [
        v for v in variants
        if v.get("spliceai") is None
        and bool(set(v.get("consequence") or []) & _NCV_CONSEQUENCES)
        and (v.get("pop_af") or 0) < 0.01
    ]

    if not candidates:
        return 0

    log.info("spliceai-realtime: scoring %d candidate variants …", len(candidates))
    scored = 0

    for v in candidates:
        try:
            rec = _MockRecord(
                chrom=v["chrom"],
                pos=v["pos"],
                ref=v["ref"],
                alts=[v["alt"]],
            )
            scores = get_delta_scores(rec, ann, distance, 0)
            if scores:
                # Each element is a string like "GENE|DS_AG|DS_AL|DS_DG|DS_DL|..."
                max_delta = 0.0
                for s in scores:
                    parts = s.split("|")
                    # positions 1-4 are DS_AG, DS_AL, DS_DG, DS_DL
                    deltas = [float(x) for x in parts[1:5] if x]
                    if deltas:
                        max_delta = max(max_delta, max(deltas))
                if max_delta > 0:
                    v["spliceai"] = round(max_delta, 3)
                    scored += 1
        except Exception as exc:
            log.debug("spliceai-realtime: skipped %s:%s — %s", v.get("chrom"), v.get("pos"), exc)

    log.info("spliceai-realtime: scored %d/%d variants", scored, len(candidates))
    return scored
