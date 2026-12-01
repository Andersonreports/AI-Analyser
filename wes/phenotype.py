"""Patient-phenotype to gene similarity (Resnik best-match, normalised 0-1)."""
from __future__ import annotations

import re

from .resources import KnowledgeBase


def validate_terms(kb: KnowledgeBase, terms: list[dict]) -> list[dict]:
    """Resolve IDs/alt IDs/labels against hp.obo; drop anything unresolvable."""
    onto = kb.ontology
    out, seen = [], set()
    for t in terms:
        tid = None
        if onto:
            if t.get("id"):
                tid = onto.resolve(t["id"])
            if tid is None and t.get("name"):
                tid = onto.by_name(t["name"])
        else:
            tid = t.get("id")
        if tid and tid not in seen:
            seen.add(tid)
            out.append({"id": tid, "name": onto.name(tid) if onto else t.get("name", tid),
                        "excluded": bool(t.get("excluded"))})
    return out


def gene_score(kb: KnowledgeBase, patient_terms: list[str], gene: str) -> tuple[float, list[dict]]:
    onto = kb.ontology
    g = kb.genes.get(gene)
    if not onto or not g or not g.hpo or not patient_terms:
        return 0.0, []
    ic = kb.term_ic
    total = 0.0
    self_total = 0.0
    matches = []
    for t in patient_terms:
        anc = onto.ancestors(t)
        self_ic = ic.get(t, max((ic.get(a, 0.0) for a in anc), default=0.0))
        self_total += self_ic
        best_ic, best_term = 0.0, None
        for a in anc & g.hpo:
            v = ic.get(a, 0.0)
            if v > best_ic:
                best_ic, best_term = v, a
        total += best_ic
        if best_term and best_ic > 0:
            matches.append({"patient": t, "patient_name": onto.name(t), "match": best_term,
                            "match_name": onto.name(best_term), "ic": round(best_ic, 2),
                            "exact": best_term == t})
    if self_total <= 0:
        return 0.0, matches
    matches.sort(key=lambda m: -m["ic"])
    return round(min(1.0, total / self_total), 3), matches


def indication_genes(kb: KnowledgeBase, patient_terms: list[str], extra: list[str], limit: int,
                     min_score: float) -> list[str]:
    """Genes relevant to the indication: best phenotype matches plus any named
    explicitly (e.g. genes the clinician suspects). Alphabetical for the report."""
    scored = []
    if kb.ontology and patient_terms:
        for sym, g in kb.genes.items():
            if not g.hpo or not g.diseases:
                continue
            sc, _ = gene_score(kb, patient_terms, sym)
            if sc >= min_score:
                scored.append((sc, sym))
        scored.sort(reverse=True)
    genes = {sym for _, sym in scored[:limit]}
    genes |= {g.strip().upper() for g in extra if g and g.strip()}
    return sorted(genes)


def read_coverage(path) -> dict[str, float]:
    """Gene -> % of coding region covered, from a 2+ column TSV/CSV (header optional;
    first column gene symbol, last numeric column the percentage)."""
    import csv
    out: dict[str, float] = {}
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            text = fh.read()
    except OSError:
        return out
    delim = "\t" if "\t" in text.splitlines()[0] else ","
    for row in csv.reader(text.splitlines(), delimiter=delim):
        if len(row) < 2:
            continue
        nums = []
        for cell in row[1:]:
            try:
                nums.append(float(cell.strip().rstrip("%")))
            except ValueError:
                pass
        if nums:
            out[row[0].strip().upper()] = nums[-1]
    return out


_MODIFIER_STOPWORDS = {
    "severe", "moderate", "mild", "occasional", "frequent", "rare", "peripheral", "central",
    "bilateral", "unilateral", "progressive", "congenital", "acquired", "chronic", "acute",
    "early", "late", "generalized", "focal", "diffuse", "multiple", "single", "normal",
    "abnormal", "increased", "decreased", "elevated", "low", "high", "type", "onset",
    "common", "variable", "typical", "recurrent", "persistent", "isolated", "classic",
    # Laterality/direction words: too generic, appear in every clinical note
    "right", "left", "upper", "lower", "proximal", "distal", "anterior", "posterior",
    "medial", "lateral", "superior", "inferior", "ipsilateral", "contralateral",
}

# HPO meta-phenotype IDs that are clinical modifiers, not actual patient symptoms.
# Extracting these from clinical text produces meaningless matches (e.g. "Family history"
# in "Family history revealed..." is a section header, not a phenotype).
_HPO_META_BLOCKLIST: frozenset[str] = frozenset({
    "HP:0032316",  # Family history
    "HP:0032443",  # Past medical history
    "HP:0012823",  # Clinical modifier
    "HP:0000005",  # Mode of inheritance
    "HP:0000006",  # Autosomal dominant inheritance
    "HP:0000007",  # Autosomal recessive inheritance
    "HP:0003674",  # Onset
    "HP:0003581",  # Adult onset
    "HP:0003593",  # Infantile onset
    "HP:0003621",  # Juvenile onset
    "HP:0003623",  # Neonatal onset
    "HP:0011420",  # Age of death
    "HP:0003829",  # Typified by incomplete penetrance
    "HP:0031797",  # Clinical course
    "HP:0040006",  # Mortality/Aging
    "HP:0034335",  # Inheritance qualifier
    "HP:0034345",  # Mendelian inheritance
})

# Normalise HPO compound words to common clinical shorthand (or vice-versa) so that
# "paroxysmal upward gazing" in clinical notes matches HPO synonym "paroxysmal tonic upgaze".
_TERM_NORMALISE = [
    (re.compile(r"\bupgaz"), "upward gaz"),      # upgaze/upgazing → upward gaze/gazing
    (re.compile(r"\bdowngaz"), "downward gaz"),   # downgaze → downward gaze
]

# Qualifier words that often appear in HPO term names but are frequently omitted in
# clinical prose ("paroxysmal tonic upgaze" written as "paroxysmal upward gaze", etc.).
# For multi-word HPO names, the extraction also tries the name with each of these words
# removed so that the shorter clinical phrasing still maps to the full HPO term.
_QUALIFIER_SKIP_WORDS = {
    "tonic", "clonic", "atonic", "spastic", "intermittent", "episodic",
    "idiopathic", "essential", "benign", "postnatal", "prenatal",
}


def _normalise_term(text: str) -> str:
    """Apply clinical shorthand expansions so HPO compound words match prose."""
    for pat, rep in _TERM_NORMALISE:
        text = pat.sub(rep, text)
    return text


def _qualifier_stripped_variants(name: str) -> list[str]:
    """For a multi-word HPO name, return versions with one qualifier word removed.

    E.g. "paroxysmal tonic upward gaze" → ["paroxysmal upward gaze"]
    Only skips words that are in _QUALIFIER_SKIP_WORDS and would leave a phrase
    of at least 2 remaining words."""
    words = name.split()
    if len(words) < 3:
        return []
    out = []
    for i, w in enumerate(words):
        if w in _QUALIFIER_SKIP_WORDS:
            shortened = " ".join(words[:i] + words[i + 1:])
            if len(shortened) >= 4:
                out.append(shortened)
    return out

# British-to-American spelling normalisation applied to both HPO names and clinical text
# so that "oedema" in notes matches the "edema" in HPO names (or vice-versa).
_BRITISH_TO_AMERICAN = [
    (re.compile(r"\boe"), "e"),           # oedema→edema, oesophag→esophag
    (re.compile(r"ae(?=[a-z])"), "e"),    # haematoma→hematoma, anaemia→anemia, paediatric→pediatric
    (re.compile(r"rrhoe"), "rrhea"),      # diarrhoea→diarrhea
    (re.compile(r"our\b"), "or"),         # tumour→tumor, colour→color
    (re.compile(r"ise\b"), "ize"),        # generalise→generalize
    (re.compile(r"isation\b"), "ization"),
    (re.compile(r"lyse\b"), "lyze"),      # paralyse→paralyze
    (re.compile(r"centres?\b"), "center"),
    (re.compile(r"fibre"), "fiber"),
]


def _americanise(text: str) -> str:
    """Normalise British spellings to American so HPO lookup is spelling-agnostic."""
    for pat, rep in _BRITISH_TO_AMERICAN:
        text = pat.sub(rep, text)
    return text


# a negation word/prefix immediately before a match - "non-consanguineous", "no evidence
# of X", "denies X", "without X" - means the opposite of the matched term, not its presence.
# Checked against the ~50 characters right before each match.
_NEGATION_RE = re.compile(
    r"(?:\bnon|\bno|\bnot|\bwithout|\babsent|\bnegative for|\bdenies|\bdenied|\bruled out|"
    r"\bexclud(?:e|es|ed|ing)|\bunremarkable for|\bno\s+known|\bno\s+prior|\bno\s+past)"
    r"(?:\s+(?:evidence|signs?|history|features?|findings?|complaints?)\s+of)?[\s\-,;]*$"
)

# Family-history context: a term found after "family history", "sister/brother/parent has"
# etc. refers to a relative's phenotype, not the patient's. Mark it as excluded.
# Checked against the ~120 characters right before the match.
_FAMILY_HIST_RE = re.compile(
    r"\b(?:family history|family members?|relatives?|"
    r"(?:(?:his|her|their)\s+)?(?:mother|father|sister|brother|sibling|parent|grandparent|"
    r"uncle|aunt|cousin|son|daughter|child(?:ren)?)\b[^.]{0,40}(?:has|had|have|having|with|of|reported))"
    r"[^.]{0,80}$",
    re.IGNORECASE,
)

# Articles that appear in HPO names but are often omitted in clinical prose
_ARTICLE_RE = re.compile(r"\b(?:the|an?)\s+")


def _strip_articles(text: str) -> str:
    """Remove 'the', 'a', 'an' articles and collapse extra spaces."""
    return " ".join(_ARTICLE_RE.sub(" ", text).split())


def extract_from_text(kb: KnowledgeBase, text: str) -> list[dict]:
    """Deterministic, LLM-independent HPO extraction: matches clinical-history text
    against known HPO term names/synonyms. Handles plural forms, British/American
    spelling variants, common clinical suffixes, article differences, and
    compound-word expansions (upgaze → upward gaze).

    Terms that are HPO meta-phenotypes (family history, onset modifiers, inheritance
    modes) are silently skipped. Terms found in a family-history context ("sister has
    a history of X") are included but marked excluded=True, identical to negated terms."""
    onto = kb.ontology
    if not onto or not text or not text.strip():
        return []

    # Normalise text: lowercase + American spelling + compound-word expansion
    text_l = _normalise_term(_americanise(text.lower()))
    text_stripped = _strip_articles(text_l)

    # Build names list sorted longest-first to prefer longer/more-specific matches
    names = sorted(onto._name_index.items(), key=lambda kv: -len(kv[0]))
    seen_ids: set[str] = set()
    seen_spans: list[tuple[int, int]] = []  # avoid double-counting overlapping matches
    out = []

    _SUFFIX = r"(?:s|es|'s|ic|al|ity|ous|ing|ed)?(?![a-z])"

    for name, tid in names:
        if len(name) < 4 or name in _MODIFIER_STOPWORDS or tid in seen_ids:
            continue
        # Skip meta-phenotype HPO terms that are section headers, not clinical features
        if tid in _HPO_META_BLOCKLIST:
            continue
        # Apply same compound-word expansion to HPO names
        name_norm = _normalise_term(_americanise(name))
        # Build search variants: (search_name, search_text) pairs tried in order
        variants: list[tuple[str, str]] = [(name_norm, text_l)]
        # Article-stripped variant catches "thinning of corpus callosum" for "thinning of the corpus callosum"
        name_stripped = _strip_articles(name_norm)
        if name_stripped != name_norm:
            variants.append((name_stripped, text_stripped))
        # Singular variant catches "hypocalcemic seizure" for "hypocalcemic seizures"
        if name_stripped.endswith("s") and len(name_stripped) > 5 and not name_stripped.endswith("ss"):
            variants.append((name_stripped[:-1], text_stripped))
        # E-drop variant: English drops the final "e" before adding "-ing"/"-ed"/"-er"
        # so "gaze" → "gazing" (not "gazeing"). Try the stem without final "e" so that
        # the _SUFFIX pattern can match "gazing"/"gazed" in clinical text.
        if name_stripped.endswith("e") and len(name_stripped) > 4:
            variants.append((name_stripped[:-1], text_stripped))
        # Qualifier-stripped variants: "paroxysmal tonic upward gaze" → "paroxysmal upward gaze"
        # so clinical prose that omits the qualifier still maps to the full HPO term
        for qs in _qualifier_stripped_variants(name_stripped):
            variants.append((qs, text_stripped))
            # Also try e-drop of the qualifier-stripped form
            if qs.endswith("e") and len(qs) > 4:
                variants.append((qs[:-1], text_stripped))

        m = None
        match_text = text_l
        for search_name, search_text in variants:
            pat = r"(?<![a-z])" + re.escape(search_name) + _SUFFIX
            m = re.search(pat, search_text)
            if m:
                match_text = search_text
                break
        if not m:
            continue

        span = (m.start(), m.end())
        if any(s <= span[0] and span[1] <= e for s, e in seen_spans):
            continue
        seen_ids.add(tid)
        seen_spans.append(span)
        # Mark as excluded if negated OR if found in a family-history context
        pre = match_text[max(0, m.start() - 120):m.start()]
        negated = bool(_NEGATION_RE.search(match_text[max(0, m.start() - 50):m.start()]))
        family_ctx = bool(_FAMILY_HIST_RE.search(pre))
        out.append({"id": tid, "name": onto.name(tid), "excluded": negated or family_ctx})
    return out
