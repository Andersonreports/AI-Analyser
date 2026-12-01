#!/usr/bin/env bash
# Downloads all offline annotation resources for GRCh38 into ./resources.
# Safe to re-run: completed files are skipped.
#
# Modes:
#   ./scripts/download_resources.sh            # everything (200+ GB; SpliceAI + CADD included)
#   ./scripts/download_resources.sh small      # small resources only (HPO, ClinVar, AlphaMissense, gnomAD constraint)
#   ./scripts/download_resources.sh medium     # small + VEP cache + FASTA + REVEL (~35 GB)
#   ./scripts/download_resources.sh spliceai   # only SpliceAI score files (~32 GB)
#   ./scripts/download_resources.sh cadd       # only CADD score files (~115 GB, very slow)
#
# SpliceAI note: scores are hosted on Illumina BaseSpace (free account required).
#   If BaseSpace download fails, the script prints the manual download instructions.
#
# CADD note: whole-genome SNV file is ~80 GB. Only needed for UTR/intronic CADD scoring.
#   For WES analysis the per-variant API fallback (cadd.gs.washington.edu) is acceptable.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RES="$ROOT/resources"
BIN="${WES_TOOLS_BIN:-$ROOT/tools/mamba/envs/wes/bin}"
export PATH="$BIN:$PATH"
MODE="${1:-all}"
mkdir -p "$RES"/{vep_cache,fasta,clinvar,hpo,gene,plugins}

# Convenience: run a specific mode group
case "$MODE" in
  spliceai) MODE=spliceai_only ;;
  cadd)     MODE=cadd_only ;;
esac

fetch() {  # fetch URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "[skip] $dest"; return; fi
  echo "[get ] $url"
  if command -v aria2c >/dev/null; then
    # Ensembl throttles per connection; parallel ranges are ~25x faster
    aria2c -x 16 -s 16 -k 20M --continue=true --max-tries=10 --retry-wait=10 \
      --summary-interval=60 --console-log-level=warn \
      -d "$(dirname "$dest")" -o "$(basename "$dest").part" "$url"
  else
    curl -fL --retry 5 --retry-delay 10 -C - -o "$dest.part" "$url"
  fi
  mv "$dest.part" "$dest"
}

# --- Phenotype / gene-disease (HPO, free) --------------------------------
HPO=https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download
fetch "$HPO/hp.obo"                 "$RES/hpo/hp.obo"
fetch "$HPO/genes_to_phenotype.txt" "$RES/hpo/genes_to_phenotype.txt"
fetch "$HPO/genes_to_disease.txt"   "$RES/hpo/genes_to_disease.txt"
fetch "$HPO/phenotype.hpoa"         "$RES/hpo/phenotype.hpoa"

# --- Gene constraint and dosage sensitivity -------------------------------
fetch https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv \
      "$RES/gene/gnomad.v4.1.constraint_metrics.tsv"
fetch https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv \
      "$RES/gene/ClinGen_gene_curation_list_GRCh38.tsv"

# --- ClinVar (weekly release, no 'chr' prefix) ----------------------------
fetch https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz     "$RES/clinvar/clinvar.vcf.gz"
fetch https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi "$RES/clinvar/clinvar.vcf.gz.tbi"

# --- AlphaMissense (VEP plugin data, CC BY-NC-SA 4.0) ---------------------
fetch https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz "$RES/plugins/AlphaMissense_hg38.tsv.gz"
if [ ! -s "$RES/plugins/AlphaMissense_hg38.tsv.gz.tbi" ]; then
  "$BIN/tabix" -s 1 -b 2 -e 2 -f -S 1 "$RES/plugins/AlphaMissense_hg38.tsv.gz"
fi

if [ "$MODE" = "small" ]; then echo "[done] small resources"; exit 0; fi

# --- REVEL (~6 GB, free but requires account registration) ----------------
# Adds an independent missense score alongside AlphaMissense for PP3/BP4.
# NOTE: The download server (krishna.gs.washington.edu) now requires login.
# Steps to obtain the file:
#   1. Register at https://sites.google.com/site/revelgenomics (free)
#   2. Download "new_tabbed_revel_grch38.tsv.gz" from the Downloads page
#   3. Place it at: resources/plugins/new_tabbed_revel_grch38.tsv.gz
#   4. Run: tabix -f -s 1 -b 2 -e 2 -S 1 resources/plugins/new_tabbed_revel_grch38.tsv.gz
#
# ALTERNATIVE: If you have credentials, use:
#   curl -u USER:PASS -C - -L -o resources/plugins/new_tabbed_revel_grch38.tsv.gz \
#     "https://krishna.gs.washington.edu/download/REVEL/new_tabbed_revel_grch38.tsv.gz"
#
# AlphaMissense (already installed) covers missense well on its own;
# REVEL adds a second independent predictor for borderline cases.
REVEL="$RES/plugins/new_tabbed_revel_grch38.tsv.gz"
REVEL_ZIP="$RES/plugins/revel-v1.3_all_chromosomes.zip"
if [ ! -s "$REVEL" ]; then
  echo "[info] Downloading REVEL scores from Zenodo (~6.5 GB) …"
  fetch "https://zenodo.org/records/7072866/files/revel-v1.3_all_chromosomes.zip" "$REVEL_ZIP"
  if [ -s "$REVEL_ZIP" ]; then
    echo "[info] Converting REVEL to VEP tabbed format …"
    # Extract the raw CSV, sort by chr+grch38_pos, bgzip
    # Columns: chr, hg19_pos, grch38_pos, ref, alt, ..., REVEL, Ensembl_transcriptid
    # VEP REVEL plugin uses: -s 1 -b 3 -e 3 (chr col1, grch38_pos col3)
    unzip -p "$REVEL_ZIP" "revel_with_transcript_ids" | \
      awk 'NR==1{sub(/^chr/,"#chr"); print} NR>1 && $3!="." {print}' | \
      sort -k1,1 -k3,3n | \
      "$BIN/bgzip" -@ 4 > "$REVEL"
    rm -f "$REVEL_ZIP"
    echo "[ok  ] REVEL converted"
  fi
else
  echo "[skip] $REVEL"
fi
if [ -s "$REVEL" ] && [ ! -s "$REVEL.tbi" ]; then
  echo "[info] Indexing REVEL …"
  "$BIN/tabix" -f -s 1 -b 3 -e 3 -S 1 "$REVEL"
fi

if [ "$MODE" = "medium" ] || [ "$MODE" = "cadd_only" ]; then
  # skip SpliceAI + CADD when only medium or cadd-only was asked
  :
fi

# --- VEP cache matching installed VEP release ----------------------------
VEP_VER="$("$BIN/vep" --help 2>/dev/null | sed -n 's/.*ensembl-vep *: *\([0-9]\+\).*/\1/p' | head -1)"
if [ -z "$VEP_VER" ]; then echo "Cannot detect VEP version; run scripts/setup_tools.sh first" >&2; exit 1; fi
echo "[info] VEP release $VEP_VER"
if [ ! -d "$RES/vep_cache/homo_sapiens/${VEP_VER}_GRCh38" ]; then
  TAR="$RES/vep_cache/homo_sapiens_vep_${VEP_VER}_GRCh38.tar.gz"
  fetch "https://ftp.ensembl.org/pub/release-${VEP_VER}/variation/indexed_vep_cache/homo_sapiens_vep_${VEP_VER}_GRCh38.tar.gz" "$TAR"
  tar -xzf "$TAR" -C "$RES/vep_cache" && rm -f "$TAR"
fi

# --- Reference FASTA (Ensembl naming: 1..22,X,Y,MT), bgzipped + indexed ----
FA="$RES/fasta/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
if [ ! -s "$FA.fai" ]; then
  fetch "https://ftp.ensembl.org/pub/release-${VEP_VER}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz" "$FA.orig"
  gunzip -c "$FA.orig" | "$BIN/bgzip" -@ 8 -c > "$FA"
  "$BIN/samtools" faidx "$FA"
  rm -f "$FA.orig"
fi

if [ "$MODE" = "medium" ]; then echo "[done] medium resources (no SpliceAI/CADD)"; exit 0; fi

# --- SpliceAI precomputed scores (~32 GB) --------------------------------
# Most critical for NCV / cryptic-splice analysis.
# Hosted on Illumina BaseSpace (free account). Download with the bs CLI:
#   pip install bs-python-utils
#   bs auth
#   bs download dataset -i 4613b92c-fe91-4f0e-acfb-7a04d19f21e3 -o "$RES/plugins"
#   bs download dataset -i f47f7a97-accd-4b78-bb89-6fa76e3c46e5 -o "$RES/plugins"
# Or use the Broad Institute Zenodo mirror (record 5796522):
SAI_SNV="$RES/plugins/spliceai_scores.raw.snv.hg38.vcf.gz"
SAI_INDEL="$RES/plugins/spliceai_scores.raw.indel.hg38.vcf.gz"
if [ "$MODE" = "spliceai_only" ] || [ "$MODE" = "all" ]; then
  if [ -s "$SAI_SNV" ] && [ -s "$SAI_INDEL" ]; then
    echo "[skip] SpliceAI files already present"
  else
    echo ""
    echo "======================================================================="
    echo "  SpliceAI precomputed scores (~32 GB) must be downloaded manually."
    echo "  They are available free for academic/non-profit use from Illumina BaseSpace."
    echo ""
    echo "  OPTION A — Browser download (easiest):"
    echo "    1. Create a free Illumina account at developer.illumina.com"
    echo "    2. Open: https://basespace.illumina.com/s/otSPW8hnhaZR"
    echo "    3. Download spliceai_scores.raw.snv.hg38.vcf.gz  (~30 GB)"
    echo "             and spliceai_scores.raw.indel.hg38.vcf.gz (~2 GB)"
    echo "    4. Move both files to: $RES/plugins/"
    echo "    5. Index:  tabix -p vcf $SAI_SNV"
    echo "               tabix -p vcf $SAI_INDEL"
    echo ""
    echo "  OPTION B — Command-line download:"
    echo "    pip install bs-python-utils && bs auth"
    echo "    bs download dataset -i 4613b92c-fe91-4f0e-acfb-7a04d19f21e3 -o $RES/plugins"
    echo "    bs download dataset -i f47f7a97-accd-4b78-bb89-6fa76e3c46e5 -o $RES/plugins"
    echo "    tabix -p vcf $SAI_SNV && tabix -p vcf $SAI_INDEL"
    echo ""
    echo "  OPTION C — No download (on-the-fly scoring, adds ~2-5 min per case):"
    echo "    ./scripts/setup_spliceai.sh"
    echo "======================================================================="
  fi
  if [ -s "$SAI_SNV" ] && [ ! -s "$SAI_SNV.tbi" ]; then
    "$BIN/tabix" -p vcf -f "$SAI_SNV"
  fi
  if [ -s "$SAI_INDEL" ] && [ ! -s "$SAI_INDEL.tbi" ]; then
    "$BIN/tabix" -p vcf -f "$SAI_INDEL"
  fi
fi
if [ "$MODE" = "spliceai_only" ]; then echo "[done] SpliceAI resources"; exit 0; fi

# --- CADD precomputed scores (~115 GB total — optional for WES) ----------
# Needed for CADD-based UTR variant scoring.
# WES exome regions are ~1-2% of genome; whole-genome files are large but
# the VEP plugin streams from tabix so only the queried positions are read.
# Download from https://cadd.gs.washington.edu/download (requires accepting licence)
CADD_SNV="$RES/plugins/whole_genome_SNVs.tsv.gz"
CADD_INDEL="$RES/plugins/gnomad.genomes.r4.0.indel.tsv.gz"
if [ "$MODE" = "cadd_only" ] || [ "$MODE" = "all" ]; then
  if [ ! -s "$CADD_SNV" ]; then
    echo "[info] Downloading CADD SNV scores v1.7 (~80 GB) — this will take many hours …"
    fetch "https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz" "$CADD_SNV" || {
      echo "======================================================================="
      echo "  CADD SNV: download manually from https://cadd.gs.washington.edu/download"
      echo "  File: whole_genome_SNVs.tsv.gz (GRCh38 v1.7, ~80 GB)"
      echo "  Save to: $CADD_SNV"
      echo "  Then run: tabix -f -s 1 -b 2 -e 2 -S 1 $CADD_SNV"
      echo "======================================================================="
    }
  else
    echo "[skip] $CADD_SNV"
  fi
  if [ -s "$CADD_SNV" ] && [ ! -s "$CADD_SNV.tbi" ]; then
    "$BIN/tabix" -f -s 1 -b 2 -e 2 -S 1 "$CADD_SNV"
  fi
  if [ ! -s "$CADD_INDEL" ]; then
    echo "[info] Downloading CADD indel scores (~35 GB) …"
    fetch "https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz" "$CADD_INDEL" || {
      echo "  CADD indel: download gnomad.genomes.r4.0.indel.tsv.gz from cadd.gs.washington.edu"
    }
  else
    echo "[skip] $CADD_INDEL"
  fi
  if [ -s "$CADD_INDEL" ] && [ ! -s "$CADD_INDEL.tbi" ]; then
    "$BIN/tabix" -f -s 1 -b 2 -e 2 -S 1 "$CADD_INDEL"
  fi
fi

echo "[done] all resources in $RES"
