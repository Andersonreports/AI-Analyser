/* Case page: status polling, review editor, candidate browser.
   Not every element exists on every page state (processing/failed pages are minimal,
   the finalize/evidence elements only exist once status is review/approved/rejected),
   so every DOM write goes through setHTML/setText, which no-op when the target is absent. */
(() => {
  const C = window.CASE;
  const $ = (id) => document.getElementById(id);
  const setHTML = (id, html) => { const el = $(id); if (el) el.innerHTML = html; };
  const setText = (id, text) => { const el = $(id); if (el) el.textContent = text; };
  const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]));
  const SHORT = {"Pathogenic": "P", "Likely pathogenic": "LP", "Uncertain significance": "VUS", "Likely benign": "LB", "Benign": "B"};
  const ROLE = {proband: "Proband", father: "Father", mother: "Mother", partner1: "P1", partner2: "P2"};
  const ZYG = {het: "Het", hom: "Hom", hemizygous: "Hemi", ref: "Ref", no_call: "NC", homoplasmic: "Homo", heteroplasmic: "Hetero"};
  let data = null, review = null, pool = {};

  // --- why-a-variant-is-reported helpers (shared by the reviewer cards and the summary) ---
  const pct = (x) => Math.round((Number(x) || 0) * 100);
  // Phenotype match: how well the gene's known disease matches the patient's HPO terms (0-100%).
  function phenoHtml(v) {
    if (!v || v.phenotype_score == null) return "";
    const s = pct(v.phenotype_score);
    const band = s >= 60 ? "strong" : (s >= 30 ? "partial" : "weak");
    const matches = Array.isArray(v.phenotype_matches) ? v.phenotype_matches : [];
    const n = matches.length;
    // already sorted by IC descending (most informative first)
    const shown = matches.slice(0, 6);
    const rest = n - shown.length;
    const termList = shown.length ? `<ul class="pheno-match-terms">${
      shown.map(m => {
        const name = esc(m.patient_name || m.match_name || m.patient || "");
        const badge = m.exact
          ? ' <span class="pheno-exact" title="Exact HPO term match">✓</span>'
          : (m.match_name && m.match_name !== m.patient_name
              ? ` <span class="pheno-anc">(via ${esc(m.match_name)})</span>` : "");
        return `<li>${name}${badge}</li>`;
      }).join("")
    }${rest > 0 ? `<li class="muted xs">…and ${rest} more</li>` : ""}</ul>` : "";
    return `<div class="pheno-match" title="Phenotype match: how well this gene's known disease fits the patient's HPO terms (0-100%). Below ~30% the variant is treated as not explaining the phenotype.">
      <div class="pheno-match-row">
        <span class="pheno-label">Phenotype match</span>
        <span class="pheno-bar"><span class="pheno-fill pheno-${band}" style="width:${s}%"></span></span>
        <b>${s}%</b><span class="muted small"> &middot; ${band}${n ? ` &middot; ${n} HPO term${n > 1 ? "s" : ""} matched` : ""}</span>
      </div>
      ${termList}
    </div>`;
  }

  function inheritHtml(v) {
    const models = (v.models || []);
    if (!models.length) return "";
    const matchIcon = v.inheritance_match === true
      ? ' <span class="pheno-exact" title="Inheritance model matches the gene\'s known mode">✓ fits gene mode</span>'
      : v.inheritance_match === false
        ? ' <span class="inherit-mismatch" title="Inheritance model does not match the gene\'s typical mode">! gene mode mismatch</span>'
        : "";
    const notes = (v.model_notes || []).map(n => `<div class="why-model-note">${esc(n)}</div>`).join("");
    return `<div class="why-model"><b>Inheritance:</b> ${esc(models.join(", "))}${matchIcon}${notes}</div>`;
  }
  // The ACMG criteria that were applied, each with its plain reason - the "why" behind the call.
  function critReasonsHtml(f) {
    const crit = (f.acmg && f.acmg.criteria) || [];
    const items = crit.filter((c) => c.reason).map((c) =>
      `<li><b>${esc(c.code)}</b>${c.source === "ai" ? ' <span class="muted xs">(AI)</span>' : ""} — ${esc(c.reason)}</li>`).join("");
    return items ? `<ul class="why-crit-list">${items}</ul>` : "";
  }

  // ---------------------------------------------------------------- page tabs (overview/patient/evidence/activity)
  document.querySelectorAll("#tabs button").forEach((b) => b.addEventListener("click", () => {
    document.querySelectorAll("#tabs button").forEach((x) => x.classList.toggle("on", x === b));
    document.querySelectorAll("[data-pane]").forEach((p) => p.classList.toggle("hidden", p.dataset.pane !== b.dataset.tab));
  }));
  if (C.type !== "couple") document.querySelectorAll(".couple-only").forEach((e) => e.classList.add("hidden"));

  // ---------------------------------------------------------------- reject flow
  if ($("rejectBtn")) {
    $("rejectBtn").addEventListener("click", () => $("rejectForm").classList.remove("hidden"));
    $("cancelReject").addEventListener("click", () => $("rejectForm").classList.add("hidden"));
  }

  // ---------------------------------------------------------------- pipeline tracker
  const ICON = {done: "&#10003;", failed: "&#10005;", skipped: "&ndash;", current: "", pending: ""};
  const fmtDur = (s) => s == null ? "" : s < 60 ? `${s.toFixed(s < 10 ? 1 : 0)} s` : `${Math.floor(s / 60)} min ${Math.round(s % 60)} s`;
  function renderSteps(steps) {
    setHTML("stepper", steps.map((st, i) => `
      <div class="ps ${st.state === "done" || st.state === "skipped" ? "done" : st.state === "current" ? "cur" : st.state === "failed" ? "fail" : ""}" title="${esc(st.desc)}">
        <div class="b">${st.state === "pending" ? i + 1 : ICON[st.state]}</div>${esc(st.label)}</div>`).join(""));
    const box = $("pipeline");
    if (!box) return;
    const rows = steps.filter((st) => !["review", "approved"].includes(st.key));
    box.innerHTML = rows.map((st) => {
      const live = st.state === "current" && st.started ? (Date.now() - new Date(st.started).getTime()) / 1000 : null;
      const right = st.state === "done" ? `<span class="small muted">${fmtDur(st.seconds)}</span>`
        : st.state === "current" ? `<span class="small" style="color:var(--brand)"><span class="spinner"></span> running ${live != null ? fmtDur(live) : ""}</span>`
        : st.state === "failed" ? '<span class="pill st st-failed">failed</span>'
        : st.state === "skipped" ? '<span class="small muted">skipped</span>' : '<span class="small faint">waiting</span>';
      const dot = {done: "background:var(--brand);color:#fff;border-color:var(--brand)", current: "border-color:var(--brand);color:var(--brand)",
        failed: "background:var(--pos);border-color:var(--pos);color:#fff", skipped: "background:#eef2f6;color:var(--muted)", pending: ""}[st.state];
      return `<div style="display:flex;gap:12px;align-items:center;padding:10px 0;border-bottom:1px solid var(--line-2)">
        <div style="width:26px;height:26px;border-radius:50%;border:2px solid var(--line);display:grid;place-items:center;font-size:12px;font-weight:700;flex:none;${dot}">${st.state === "current" ? '<span class="spinner" style="width:11px;height:11px"></span>' : st.state === "pending" ? "" : ICON[st.state]}</div>
        <div style="flex:1;min-width:0"><div style="font-weight:600;${st.state === "pending" ? "color:var(--faint)" : ""}">${esc(st.label)}</div><div class="xs muted">${esc(st.desc)}</div></div>
        <div>${right}</div></div>`;
    }).join("");
    const first = steps.find((st) => st.started);
    if (first && ["processing", "queued"].includes(C.status)) setText("pipeElapsed", `Elapsed ${fmtDur((Date.now() - new Date(first.started).getTime()) / 1000)}`);
    const current = steps.find((st) => st.state === "current");
    if (current) setText("currentStepLabel", current.label + "…");
    else if (C.status === "queued") setText("currentStepLabel", "Queued…");
  }
  renderSteps(C.steps);

  // older log entries may carry raw technical wording from before this UI existed;
  // clean those up for display without needing to touch the stored data
  function friendlyLog(msg) {
    return msg
      .replace(/\(no ANTHROPIC_API_KEY\)/g, "(no API key set)")
      .replace(/ANTHROPIC_API_KEY/g, "API key")
      .replace(/^AI interpretation unavailable.*$/, "AI assistant is not configured (no API key set) - a rule-based draft was prepared instead.")
      .replace(/^AI interpretation failed: (.+) - draft built from rules$/, "AI assistant could not complete interpretation ($1) - a rule-based draft was prepared instead.");
  }

  // ---------------------------------------------------------------- status polling
  async function poll() {
    const r = await fetch(`/api/cases/${C.id}/status`);
    if (!r.ok) return;
    const s = await r.json();
    renderSteps(s.steps);
    // "stage" events just mark progress through a step - that's already shown by the
    // pipeline tracker above, so the activity log only needs the human-readable events
    const visible = s.events.filter((e) => e.kind !== "stage").slice().reverse();
    setHTML("events", visible.length ? visible.map((e) => {
      const msg = friendlyLog(e.message.split("\n")[0]);
      return `<div class="log-row ${esc(e.kind)}"><div class="tag"></div><div class="body"><div class="m">${esc(msg).slice(0, 400)}</div>
        <div class="w">${new Date(e.at).toLocaleString([], {day: "2-digit", month: "short", hour: "2-digit", minute: "2-digit"})}${e.user ? " &middot; " + esc(e.user) : ""}</div></div></div>`;
    }).join("") : '<div class="log-empty">Nothing to show yet.</div>');
    if (s.status !== C.status) { location.reload(); return; }
    if (["processing", "queued"].includes(s.status)) setTimeout(poll, 2500);
  }
  poll();

  // ---------------------------------------------------------------- HPO editor
  const hpo = new Map((C.hpo || []).map((t) => [t.id, t]));
  function drawHpo() {
    const el = $("hpoChips");
    if (!el) return;
    el.innerHTML = [...hpo.values()].map((t) => `<span class="chip ${t.excluded ? "ex" : ""}">${esc(t.name)} <span class="muted">${esc(t.id)}</span>${C.hpoEditable ? `<button type="button" data-id="${esc(t.id)}">&times;</button>` : ""}</span>`).join("") || '<span class="muted small">None</span>';
  }
  async function saveHpo() {
    await fetch(`/api/cases/${C.id}/hpo`, {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify({terms: [...hpo.values()]})});
    poll();
  }
  if ($("hpoChips")) {
    drawHpo();
    $("hpoChips").addEventListener("click", (e) => { if (e.target.dataset.id) { hpo.delete(e.target.dataset.id); drawHpo(); saveHpo(); } });
    let t;
    $("hpoSearch").addEventListener("input", () => {
      clearTimeout(t);
      const q = $("hpoSearch").value.trim();
      if (q.length < 3) { $("hpoList").classList.add("hidden"); return; }
      t = setTimeout(async () => {
        const hits = await (await fetch(`/api/hpo?q=${encodeURIComponent(q)}`)).json();
        setHTML("hpoList", hits.map((h) => `<div data-id="${esc(h.id)}" data-name="${esc(h.name)}">${esc(h.name)} <span class="muted small">${esc(h.id)}</span></div>`).join(""));
        $("hpoList").classList.remove("hidden");
      }, 200);
    });
    $("hpoList").addEventListener("click", (e) => {
      const d = e.target.closest("[data-id]");
      if (!d) return;
      hpo.set(d.dataset.id, {id: d.dataset.id, name: d.dataset.name, excluded: false});
      $("hpoSearch").value = ""; $("hpoList").classList.add("hidden"); drawHpo(); saveHpo();
    });
  }

  // ---------------------------------------------------------------- helpers
  const fmtAf = (af) => af == null ? "absent" : af === 0 ? "0" : af < 0.0001 ? af.toExponential(1) : (af * 100).toFixed(3) + "%";
  const crit = (c) => `<span class="crit ${c.code[0]} ${c.source === "ai" ? "ai" : ""}" title="${esc(c.reason)} [${esc(c.source)}]">${esc(c.code)}${c.strength && !defaultStrength(c) ? "_" + esc(c.strength) : ""}</span>`;
  function defaultStrength(c) {
    const d = {PVS: "VeryStrong", PS: "Strong", PM: "Moderate", PP: "Supporting", BA: "StandAlone", BS: "Strong", BP: "Supporting"};
    return d[c.code.startsWith("PVS") ? "PVS" : c.code.slice(0, 2)] === c.strength;
  }
  const zyg = (v) => Object.entries(v.zygosity || {}).map(([r, z]) => `${ROLE[r] || r}: ${ZYG[z] || z}`).join("<br>");
  const varLabel = (v) => `<span class="gene" style="font-style:italic;font-weight:700">${esc(v.gene)}</span> <span class="mono">${esc(v.hgvsc || v.variant_id)}</span> <span class="mono">${esc(v.hgvsp || "")}</span>`;

  // ---------------------------------------------------------------- review editor
  function renderReview() {
    if (!$("reviewFields") && !$("attnBlock")) return;
    if (!review) {
      if ($("reviewFields")) setHTML("reviewFields", '<p class="muted">No results yet.</p>');
      return;
    }
    const ro = !C.editable ? "disabled" : "";
    const flags = C.flags.filter((f) => C.type === "couple" || f !== "CARRIER");
    const attentionItems = review.reviewer_attention || [];
    const srcLine = review.source === "ai"
      ? "AI-drafted &mdash; review and edit before approving."
      : "Rule-based draft (no AI assistant used for this case).";
    const disagrees = data.rule_flag && data.ai_result && data.rule_flag.flag !== data.ai_result.result_flag;
    const totalIssues = attentionItems.length + (disagrees ? 1 : 0);

    // --- Attention / ready panel (informational only, never blocks approval) ---
    if ($("attnBlock") && C.editable) {
      const allItems = [...attentionItems];
      if (disagrees) allItems.unshift(`Rule-based check suggests ${data.rule_flag.flag}; AI suggests ${data.ai_result.result_flag} — review evidence carefully.`);
      if (allItems.length === 0) {
        setHTML("attnBlock", `<div class="ready-banner">${iconCheck()}AI analysis complete &mdash; variants auto-selected. Review the report below and approve when ready.</div>`);
      } else {
        const open = allItems.length <= 2 ? "open" : "";
        let html = `<details class="attn-info" ${open}><summary>${iconAlert()}<b>${allItems.length} AI note${allItems.length > 1 ? "s" : ""} for review</b> <span class="small muted">(click to expand)</span></summary>`;
        allItems.forEach((a) => { html += `<div class="attn-item">${esc(a)}</div>`; });
        html += `</details>`;
        setHTML("attnBlock", html);
      }
    }

    // --- Report fields ---
    setHTML("reviewFields", `
      <p class="small muted" style="margin:0 0 14px">${srcLine}</p>
      <div class="grid g3" style="margin-bottom:14px">
        <div><label>Result flag</label><select id="rvFlag" ${ro}>${flags.map((f) => `<option ${f === review.flag ? "selected" : ""}>${f}</option>`).join("")}</select></div>
        <div style="grid-column:span 2"><label>Summary line</label><input type="text" id="rvSummary" value="${esc(review.summary_line)}" ${ro}></div>
      </div>
      <div class="grid g2" style="margin-bottom:14px">
        <div><label>Clinical history</label><textarea id="rvHistory" rows="4" ${ro}>${esc(review.clinical_history_text)}</textarea></div>
        ${C.type !== "couple" ? `<div><label>CNV findings</label><textarea id="rvCnv" rows="4" style="min-height:56px" ${ro}>${esc(review.cnv_text)}</textarea></div>` : ""}
      </div>
      <div style="margin-bottom:14px">
        <label>Clinical interpretation</label>
        <textarea id="rvInterp" rows="6" ${ro}>${esc(review.clinical_interpretation)}</textarea>
        <div class="hint">Printed for positive, inconclusive and carrier results. Negative reports use the standard result statement.</div>
      </div>
      <div class="grid g2" style="margin-bottom:14px">
        <div><label>Recommendations <span class="muted" style="font-weight:400">(one per line; prefix with IMMEDIATE:/URGENT:/RECOMMENDED:/IF_NON_DIAGNOSTIC:)</span></label>
        <textarea id="rvRecs" rows="6" ${ro}>${esc(_recsToText(review.recommendations || []))}</textarea></div>
        <div><label>Case-specific limitations <span class="muted" style="font-weight:400">(one per line)</span></label><textarea id="rvLims" rows="6" ${ro}>${esc((review.limitations || []).join("\n"))}</textarea></div>
      </div>
      ${C.type !== "couple" ? `<div><label>Genes analysed (Appendix 1)</label><textarea id="rvGenes" rows="2" ${ro}>${esc((review.gene_list || (data.gene_list || [])).join(", "))}</textarea><div class="hint">Comma-separated.${data.has_coverage ? " Coverage % from uploaded file." : " No coverage file uploaded &mdash; coverage not printed."}</div></div>` : ""}
      ${C.editable ? `<div class="save-row" style="margin-top:14px"><button id="rvSave">Save changes</button><span class="small muted" id="rvMsg"></span></div>` : ""}`);
    renderFindings();
    if (C.editable && $("rvSave")) $("rvSave").addEventListener("click", saveReview);
  }

  // ---------------------------------------------------------------- Franklin live lookup (Google Apps Script CORS proxy)
  function classifCls(text) {
    // Split CamelCase ("LikelyPathogenic" → "likely pathogenic") then lowercase
    const t = (text || "").replace(/([a-z])([A-Z])/g, "$1 $2").toLowerCase();
    if (/likely\s*pathogenic/.test(t)) return "cls-LP";
    if (/\bpathogenic\b/.test(t) || t === "p") return "cls-P";
    if (/uncertain|vus/.test(t)) return "cls-VUS";
    if (/likely\s*benign/.test(t)) return "cls-LB";
    if (/\bbenign\b/.test(t) || t === "b") return "cls-B";
    if (/conflict/.test(t)) return "cls-CF";
    return "";
  }

  const FRANKLIN_PROXY = 'https://script.google.com/macros/s/AKfycbxZho7Jig9dKaCIVZIqwSv6FvUJxU9vx6yLwpqvoRjlt3ZQHKkQljthA8QOG9vYq6E3/exec';

  async function fetchFranklin(gene, hgvsc, elId, fallbackUrl) {
    const el = $(elId);
    if (!el) return;
    try {
      const ctrl = new AbortController();
      const timer = setTimeout(() => ctrl.abort(), 8000);
      const r = await fetch(
        `${FRANKLIN_PROXY}?gene=${encodeURIComponent(gene)}&variant=${encodeURIComponent(hgvsc)}`,
        {signal: ctrl.signal}
      );
      clearTimeout(timer);
      if (!r.ok) throw new Error("proxy " + r.status);
      const d = await r.json();
      const el2 = $(elId);
      if (!el2) return;
      if (d.ok && d.abbr) {
        const url = `https://franklin.genoox.com/clinical-db/variant/snp/chr${d.chrom}-${d.pos}-${d.ref}-${d.alt}-hg38`;
        const fLabel = d.classification || d.abbr;
        el2.innerHTML = `<span class="classif-value ${classifCls(fLabel)}">${esc(fLabel)}</span>&ensp;<a href="${url}" target="_blank" rel="noopener" class="franklin-link" title="Opens in Franklin — log in first if prompted">↗ View</a>`;
      } else {
        el2.innerHTML = fallbackUrl
          ? `<span class="muted small">Not found</span>&ensp;<a href="${fallbackUrl}" target="_blank" rel="noopener" class="franklin-link">↗ Search</a>`
          : '<span class="muted small">Not found</span>';
      }
    } catch (_) {
      const el3 = $(elId);
      if (el3) el3.innerHTML = fallbackUrl
        ? `<span class="muted small">Unavailable</span>&ensp;<a href="${fallbackUrl}" target="_blank" rel="noopener" class="franklin-link">↗ Search</a>`
        : '<span class="muted small">Unavailable</span>';
    }
  }

  // ---------------------------------------------------------------- plain-English variant summary (overview tab)
  function renderSummary() {
    if (!$("summaryVariants")) return;

    const SECTION_LABEL = {primary: "Primary finding", vus: "Uncertain significance", carrier: "Carrier finding", secondary: "Secondary finding"};
    const CONSEQ_PLAIN = {
      stop_gained: "Creates a premature stop codon — truncates the protein",
      frameshift_variant: "Frameshift insertion/deletion — disrupts the protein reading frame",
      splice_acceptor_variant: "Disrupts the splice acceptor site — affects how mRNA is processed",
      splice_donor_variant: "Disrupts the splice donor site — affects how mRNA is processed",
      missense_variant: "Substitution — changes one amino acid to another",
      start_lost: "Destroys the start codon — prevents protein production",
      stop_lost: "Removes the natural stop codon",
      synonymous_variant: "Silent substitution — amino acid unchanged",
      inframe_insertion: "In-frame insertion — adds amino acid(s) without frameshift",
      inframe_deletion: "In-frame deletion — removes amino acid(s) without frameshift",
      splice_region_variant: "Near a splice site — may affect mRNA processing",
    };
    const CRIT_LABEL = {
      PVS1: "Loss-of-function variant in a gene where LOF causes disease",
      PS1: "Same amino acid change as a known pathogenic variant",
      PS2: "De novo — not inherited from either parent",
      PS3: "Confirmed pathogenic by functional studies",
      PM1: "In a mutational hotspot or critical protein domain",
      PM2: "Absent or very rare in the general population",
      PM3: "Found paired with a pathogenic variant (recessive disease)",
      PM4: "Protein length change (in-frame insertion/deletion)",
      PM6: "Likely de novo — parentage not confirmed",
      PP1: "Co-segregates with disease in affected family members",
      PP2: "Missense in a gene with low tolerance for such changes",
      PP3: "Predicted damaging by multiple computational tools",
      PP4: "Patient phenotype strongly matches the gene's known disease",
      PP5: "Classified as pathogenic by a reputable variant database",
    };
    const INHERIT_PLAIN = {AD: "Autosomal Dominant", AR: "Autosomal Recessive", XLR: "X-linked Recessive", XLD: "X-linked Dominant", MT: "Mitochondrial"};
    const ZYG_PLAIN = {het: "One copy affected (heterozygous)", hom: "Both copies affected (homozygous)", hemizygous: "X-linked (hemizygous)", ref: "Wild-type", no_call: "No call"};

    if (!review || !review.findings || !review.findings.length) {
      setHTML("summaryVariants", '<p class="muted small" style="margin:4px 0 0">No variants have been selected for the report yet.</p>');
      return;
    }
    const included = review.findings.filter((f) => f.include !== false && f.report_section !== "not_reported");
    if (!included.length) {
      setHTML("summaryVariants", '<p class="muted small" style="margin:4px 0 0">No variants are marked for inclusion in the report.</p>');
      return;
    }

    let html = `<div class="summary-section-title">Reported variants (${included.length})</div>`;
    html += included.map((f) => {
      const v = pool[f.variant_key] || {};
      const cls = f.classification_override || (f.acmg && f.acmg.classification) || "";
      const section = f.report_section || "primary";
      const clsShort = SHORT[cls] || "VUS";

      const zygs = Object.entries(v.zygosity || {}).map(([role, z]) => `${ROLE[role] || role}: ${ZYG_PLAIN[z] || z}`).join(" &nbsp;&middot;&nbsp; ");
      const rawCons = (v.consequence_str || "").split("&")[0].trim().toLowerCase().replace(/ /g, "_");
      const conseq = CONSEQ_PLAIN[rawCons] || v.consequence_str || "";

      const diseases = (v.gene_info && v.gene_info.diseases) || [];
      const disease = f.disease || (diseases[0] && diseases[0].name) || v.clinvar_disease || "";
      const rawInherit = f.disease_inheritance || (diseases[0] && diseases[0].inheritance && diseases[0].inheritance.map((i) => INHERIT_PLAIN[i] || i).join(", ")) || "";
      const omimId = diseases[0] && diseases[0].omim_id;

      const clinvar = v.clinvar_sig ? esc(v.clinvar_sig) + (v.clinvar_stars ? ` <span class="muted small">(${v.clinvar_stars}★)</span>` : "") : null;

      const chrClean = String(v.chrom || "").replace(/^chr/i, "");
      const franklinFallbackUrl = (chrClean && v.pos && v.ref && v.alt)
        ? `https://franklin.genoox.com/clinical-db/variant/snp/chr${chrClean}-${v.pos}-${v.ref}-${v.alt}-hg38`
        : null;
      const safeKey = (f.variant_key || "").replace(/[^a-zA-Z0-9]/g, "-");

      const criteria = (f.acmg && f.acmg.criteria) || [];
      const pathCrit = criteria
        .filter((c) => c.code[0] === "P")
        .slice(0, 4)
        .map((c) => CRIT_LABEL[c.code.replace(/_[A-Za-z]+$/, "")] || CRIT_LABEL[c.code] || null)
        .filter(Boolean);

      return `<div class="card variant-summary-card">
        <div class="variant-summary-top">
          <div>
            <div class="variant-gene">${esc(v.gene || "Unknown gene")}</div>
            ${v.hgvsc || v.hgvsp ? `<div class="variant-notation">${esc(v.hgvsc || "")}${v.hgvsp ? " &nbsp;&middot;&nbsp; " + esc(v.hgvsp) : ""}${v.exon ? " &nbsp;&middot;&nbsp; Exon " + esc(v.exon) : ""}</div>` : ""}
            ${conseq ? `<div class="small muted" style="margin-top:4px">${esc(conseq)}</div>` : ""}
            ${zygs ? `<div class="small muted" style="margin-top:2px">${zygs}</div>` : ""}
          </div>
          <div class="variant-summary-badges">
            <span class="section-badge sec-${esc(section)}">${esc(SECTION_LABEL[section] || section)}</span>
          </div>
        </div>
        <div class="classification-row">
          <div class="classif-block"><div class="classif-label">ACMG</div><div class="classif-value cls-${clsShort}">${esc(cls || "—")}</div></div>
          ${clinvar ? `<div class="classif-block"><div class="classif-label">ClinVar</div><div class="classif-value ${classifCls(v.clinvar_sig)}">${clinvar}</div></div>` : ""}
          ${disease ? `<div class="classif-block"><div class="classif-label">Disease${omimId ? ` &middot; <span class="muted" style="font-weight:400">OMIM: ${esc(omimId)}</span>` : ""}</div><div class="classif-value" style="font-weight:500">${esc(disease)}${rawInherit ? ` <span class="muted small">(${esc(rawInherit)})</span>` : ""}</div></div>` : ""}
          ${v.hgvsc ? `<div class="classif-block"><div class="classif-label">Franklin</div><div id="fr-${safeKey}">${franklinFallbackUrl ? `<a href="${franklinFallbackUrl}" target="_blank" rel="noopener" class="franklin-link">↗ open</a>` : '<span class="muted small">loading…</span>'}</div></div>` : ""}
        </div>
        ${f.interpretation || pathCrit.length || v.phenotype_score != null ? `<div class="why-reported">
          <div class="why-reported-label">Why this variant is reported</div>
          ${phenoHtml(v)}
          ${inheritHtml(v)}
          ${f.interpretation ? `<div class="why-reported-text">${esc(f.interpretation)}</div>` : ""}
          ${critReasonsHtml(f) || (pathCrit.length ? `<ul class="why-crit-list">${pathCrit.map((t) => `<li>${esc(t)}</li>`).join("")}</ul>` : "")}
        </div>` : ""}
      </div>`;
    }).join("");
    setHTML("summaryVariants", html);

    // Fetch Franklin classifications asynchronously (staggered to respect proxy concurrency)
    included.forEach((f, i) => {
      const v = pool[f.variant_key] || {};
      if (v.gene && v.hgvsc) {
        const sk = (f.variant_key || "").replace(/[^a-zA-Z0-9]/g, "-");
        const chrC = String(v.chrom || "").replace(/^chr/i, "");
        const fbUrl = (chrC && v.pos && v.ref && v.alt)
          ? `https://franklin.genoox.com/clinical-db/variant/snp/chr${chrC}-${v.pos}-${v.ref}-${v.alt}-hg38`
          : null;
        setTimeout(() => fetchFranklin(v.gene, v.hgvsc, `fr-${sk}`, fbUrl), i * 500);
      }
    });

    const cnvEl = $("summaryCnv");
    if (cnvEl && review.cnv_text && review.cnv_text.trim() &&
        !review.cnv_text.includes("No copy number variants were identified")) {
      setHTML("summaryCnv", `<div class="summary-section-title" style="margin-top:4px">Copy number variants (CNV)</div>
        <div class="card card-pad"><p class="small" style="margin:0;line-height:1.75">${esc(review.cnv_text)}</p></div>`);
    }
  }

  function iconCheck() { return '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="9"/><path d="m8 12 3 3 5-6"/></svg>'; }
  function iconAlert() { return '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="M12 3 2 20h20z"/><path d="M12 10v4M12 17h.01"/></svg>'; }

  const TIER_LABEL = {primary: "TIER 1 — Clinically Actionable", vus: "TIER 2 — Uncertain Significance",
                      carrier: "Carrier Finding", secondary: "Secondary Finding (ACMG SF)"};
  const TIER_CLS   = {primary: "tier-t1", vus: "tier-t2", carrier: "tier-t3", secondary: "tier-t3"};

  function renderFindings() {
    const el = $("rvFindings");
    if (!el) return;
    const detailsWasOpen = el.querySelector("details")?.open ?? false;
    const reported = review.findings.filter((f) => f.include !== false && f.report_section !== "not_reported");
    const excluded = review.findings.filter((f) => f.include === false || f.report_section === "not_reported");
    if (!review.findings.length) { el.innerHTML = '<p class="muted small">No variants selected for the report. Add from "Variant evidence" tab if needed.</p>'; return; }
    const ro = !C.editable ? "disabled" : "";
    const renderCard = (f, i, isExcluded) => {
      const v = pool[f.variant_key] || {};
      const cls = f.classification_override || f.acmg.classification;
      const tierLbl = TIER_LABEL[f.report_section] || f.report_section;
      const tierCls = TIER_CLS[f.report_section] || "tier-t3";
      const isOff = f.include === false || f.report_section === "not_reported";
      const chrC = String(v.chrom || "").replace(/^chr/i, "");
      const fCardKey = "frc-" + (f.variant_key || "").replace(/[^a-zA-Z0-9]/g, "-");
      const franklinCardUrl = (chrC && v.pos && v.ref && v.alt)
        ? `https://franklin.genoox.com/clinical-db/variant/snp/chr${chrC}-${v.pos}-${v.ref}-${v.alt}-hg38`
        : null;
      const cvId = v.clinvar_id;
      const clinvarUrl = cvId
        ? `https://www.ncbi.nlm.nih.gov/clinvar/variation/${cvId}/`
        : (v.gene ? `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(v.gene)}[gene]` : null);
      const diseases = (v.gene_info && v.gene_info.diseases) || [];
      const omimId = diseases[0] && diseases[0].omim_id;
      return `<div class="finding ${tierCls} ${isOff ? "off" : ""}" data-i="${i}">
        <div class="head">
          <span class="tier-badge ${tierCls}">${esc(tierLbl)}</span>
          ${varLabel(v)}
          <span class="small">${zyg(v)}</span>
          <span class="cls-${SHORT[cls]}">${esc(cls)}</span> <span class="small muted">(${f.acmg.points} pts)</span>
          ${C.editable && isExcluded ? `<button class="btn sm" data-act="include" style="margin-left:auto;font-size:11px">+ Include in report</button>` : ""}
          ${C.editable && !isExcluded ? `<button class="ghost sm" data-act="del" style="margin-left:auto">remove</button>` : ""}
        </div>
        <div style="margin:4px 0">${f.acmg.criteria.map(crit).join("")}</div>
        <div class="finding-db-bar">
          <div class="fdb-item">
            <div class="fdb-label">ACMG</div>
            <div class="fdb-value cls-${SHORT[cls] || "VUS"}">${esc(cls || "—")}</div>
          </div>
          <div class="fdb-item">
            <div class="fdb-label">ClinVar</div>
            <div class="fdb-value">
              ${v.clinvar_sig
                ? `<span class="${classifCls(v.clinvar_sig)}">${esc(v.clinvar_sig)}</span>${v.clinvar_stars ? `<span class="muted small">${v.clinvar_stars}★</span>` : ""}${clinvarUrl ? `<a href="${clinvarUrl}" target="_blank" rel="noopener" class="franklin-link" title="Open in ClinVar">↗</a>` : ""}`
                : `<span class="muted small">—</span>`}
            </div>
          </div>
          <div class="fdb-item">
            <div class="fdb-label">OMIM</div>
            <div class="fdb-value">
              ${diseases.length
                ? diseases.slice(0, 4).map(d => {
                    const oid = d.omim_id;
                    const mk = d.mapping_key;
                    const mkLabel = mk === 3 ? "confirmed" : mk === 2 ? "provisional" : mk === 1 ? "cytogenetic" : mk === 4 ? "chromosomal" : null;
                    const link = oid
                      ? `<a href="https://www.omim.org/entry/${esc(oid)}" target="_blank" rel="noopener" class="franklin-link">${esc(oid)}</a>`
                      : `<span class="muted small">—</span>`;
                    const badge = mkLabel ? `<span class="mk-badge mk-${mk}" title="OMIM mapping key ${mk}: ${mkLabel}">${mkLabel}</span>` : "";
                    return `<div class="omim-row">${link}${badge} <span class="muted small">${esc(d.name)}</span></div>`;
                  }).join("")
                : (v.gene ? `<a href="https://www.omim.org/search?search=${encodeURIComponent(v.gene)}" target="_blank" rel="noopener" class="franklin-link">search ↗</a>` : `<span class="muted small">—</span>`)}
            </div>
          </div>
          <div class="fdb-item">
            <div class="fdb-label">Franklin</div>
            <div class="fdb-value" id="${fCardKey}">${franklinCardUrl ? `<a href="${franklinCardUrl}" target="_blank" rel="noopener" class="franklin-link">↗ open</a>` : '<span class="muted small">—</span>'}</div>
          </div>
        </div>
        <div class="grid g4">
          <div><label>Report tier</label><select data-k="report_section" ${ro}>${C.sections.map((s) => `<option ${s === f.report_section ? "selected" : ""}>${s}</option>`).join("")}</select></div>
          <div><label>Classification override</label><select data-k="classification_override" ${ro}><option value="">(criteria-based: ${esc(f.acmg.classification)})</option>${C.classes.map((c) => `<option ${c === f.classification_override ? "selected" : ""}>${c}</option>`).join("")}</select></div>
          <div><label>Disease</label><input type="text" data-k="disease" value="${esc(f.disease)}" ${ro}></div>
          <div><label>Disease inheritance</label><input type="text" data-k="disease_inheritance" value="${esc(f.disease_inheritance)}" ${ro}></div>
        </div>
        <div style="margin-top:6px"><label>Variant interpretation (printed in report)</label><textarea data-k="interpretation" rows="4" ${ro}>${esc(f.interpretation)}</textarea></div>
        <div class="why-reported" style="margin-top:8px">
          <div class="why-reported-label">Why reported</div>
          ${phenoHtml(v)}
          ${inheritHtml(v)}
          ${f.phenotype_fit && f.phenotype_fit !== "not_applicable" ? `<div class="small muted" style="margin-top:2px">AI phenotype fit: <b>${esc(f.phenotype_fit)}</b></div>` : ""}
          ${critReasonsHtml(f)}
        </div>
      </div>`;
    };
    let html = "";
    if (reported.length) html += reported.map((f) => renderCard(f, review.findings.indexOf(f), false)).join("");
    if (excluded.length) html += `<details style="margin-top:8px"><summary class="small muted" style="cursor:pointer;padding:6px 0">&#9654; ${excluded.length} variant(s) not included in report &mdash; click to expand, then use <b>+ Include in report</b></summary>${excluded.map((f) => renderCard(f, review.findings.indexOf(f), true)).join("")}</details>`;
    el.innerHTML = html;
    if (detailsWasOpen) { const d = el.querySelector("details"); if (d) d.open = true; }
    // Async Franklin fetch for all finding cards
    review.findings.forEach((f, i) => {
      const v = pool[f.variant_key] || {};
      if (v.gene && v.hgvsc) {
        const fk = "frc-" + (f.variant_key || "").replace(/[^a-zA-Z0-9]/g, "-");
        const chrC2 = String(v.chrom || "").replace(/^chr/i, "");
        const fbUrl2 = (chrC2 && v.pos && v.ref && v.alt)
          ? `https://franklin.genoox.com/clinical-db/variant/snp/chr${chrC2}-${v.pos}-${v.ref}-${v.alt}-hg38`
          : null;
        setTimeout(() => fetchFranklin(v.gene, v.hgvsc, fk, fbUrl2), i * 500);
      }
    });
    el.querySelectorAll(".finding").forEach((card) => {
      const f = review.findings[+card.dataset.i];
      card.querySelectorAll("[data-k]").forEach((inp) => inp.addEventListener("change", () => {
        f[inp.dataset.k] = inp.type === "checkbox" ? inp.checked : inp.value;
        if (inp.dataset.k === "include") card.classList.toggle("off", !inp.checked);
        if (inp.dataset.k === "report_section") card.className = `finding sec-${inp.value} ${f.include === false ? "off" : ""}`;
      }));
      const del = card.querySelector("[data-act=del]");
      if (del) del.addEventListener("click", () => {
        // Move to excluded (not_reported) rather than deleting entirely
        review.findings[+card.dataset.i].report_section = "not_reported";
        review.findings[+card.dataset.i].include = false;
        renderFindings();
      });
      const inc = card.querySelector("[data-act=include]");
      if (inc) inc.addEventListener("click", () => {
        const f2 = review.findings[+card.dataset.i];
        f2.include = true;
        if (f2.report_section === "not_reported") f2.report_section = "vus";
        renderFindings();
      });
    });
  }

  const URGENCY_PREFIXES = ["IMMEDIATE", "URGENT", "RECOMMENDED", "IF_NON_DIAGNOSTIC"];
  function _recsToText(recs) {
    return recs.map((r) => {
      if (typeof r === "string") return r;
      return `${r.urgency}: ${r.text}`;
    }).join("\n");
  }
  function _textToRecs(text) {
    return text.split("\n").filter((l) => l.trim()).map((l) => {
      for (const u of URGENCY_PREFIXES) {
        if (l.startsWith(u + ":")) return {urgency: u, text: l.slice(u.length + 1).trim()};
      }
      return {urgency: "RECOMMENDED", text: l.trim()};
    });
  }

  async function saveReview() {
    const body = {
      flag: $("rvFlag").value,
      summary_line: $("rvSummary").value,
      clinical_history_text: $("rvHistory").value,
      cnv_text: $("rvCnv") ? $("rvCnv").value : "",
      gene_list: $("rvGenes") ? $("rvGenes").value.split(/[,\s]+/).filter(Boolean) : [],
      findings: review.findings,
      clinical_interpretation: $("rvInterp").value,
      recommendations: _textToRecs($("rvRecs").value),
      limitations: $("rvLims").value.split("\n"),
    };
    setText("rvMsg", "Saving...");
    const r = await fetch(`/api/cases/${C.id}/review`, {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify(body)});
    setText("rvMsg", r.ok ? `Saved ${new Date().toLocaleTimeString()}` : `Error: ${(await r.json()).detail}`);
    if (r.ok) {
      const approveBtn = $("approveBtn");
      if (approveBtn) { approveBtn.disabled = false; approveBtn.removeAttribute("title"); }
    }
  }

  function addFinding(key, section) {
    const v = pool[key];
    if (!v || !review) return;
    if (review.findings.some((f) => f.variant_key === key)) { alert("Already in the report list"); return; }
    const dis = (v.gene_info && v.gene_info.diseases) || [];
    review.findings.push({
      variant_key: key, report_section: section, include: true, acmg: v.acmg,
      classification: v.acmg.classification, classification_override: "",
      criteria_added: [], criteria_removed: [], phenotype_fit: "not_applicable",
      disease: dis.slice(0, 2).map((d) => d.name).join("; ") || v.clinvar_disease || "",
      disease_inheritance: ((v.gene_info && v.gene_info.inheritance) || []).join(", "),
      interpretation: "",
    });
    renderFindings();
    const overviewTab = document.querySelector('#tabs button[data-tab="overview"]');
    if (overviewTab) overviewTab.click();
    const target = $("finalizeCard");
    if (target) target.scrollIntoView({behavior: "smooth", block: "start"});
  }

  // ---------------------------------------------------------------- candidate table
  function variantTable(list, opts = {}) {
    if (!list || !list.length) return '<p class="muted small">None.</p>';
    return `<table class="list"><tr>
      ${opts.rank ? "<th>#</th>" : ""}<th class="var-col">Variant</th><th>Zygosity</th><th>Model / segregation</th><th>gnomAD</th><th>ClinVar</th>
      <th>In silico</th><th>Pheno</th><th>ACMG</th>${C.editable ? "<th></th>" : ""}</tr>
      ${list.map((v) => `<tr>
        ${opts.rank ? `<td>${v.rank ?? ""}</td>` : ""}
        <td class="var-col">${varLabel(v)}<div class="small muted">${esc(v.consequence_str)} ${v.exon ? "exon " + esc(v.exon) : ""} &middot; chr${esc(v.chrom)}:${v.pos} ${esc(v.ref)}&gt;${esc(v.alt)}</div>
          <div class="small muted">${((v.gene_info && v.gene_info.diseases) || []).slice(0, 2).map(d => {
              const mk = d.mapping_key;
              const confirmed = mk === 3 ? ' <span class="mk-badge mk-3" title="OMIM confirmed (key 3)">✓</span>' : mk === 2 ? ' <span class="mk-badge mk-2" title="OMIM provisional (key 2)">~</span>' : "";
              const oid = d.omim_id ? `<a href="https://www.omim.org/entry/${esc(d.omim_id)}" target="_blank" rel="noopener" class="muted" style="font-size:0.75em">${esc(d.omim_id)}</a> ` : "";
              return oid + esc(d.name) + (d.inheritance.length ? ` (${d.inheritance.join("/")})` : "") + confirmed;
            }).join("; ")}</div></td>
        <td class="small">${zyg(v)}</td>
        <td class="small">${esc((v.models || []).join(", "))}${v.inheritance_match === false ? ' <span class="cls-P" title="Gene inheritance does not fit">!</span>' : ""}
          ${(v.model_notes || []).map((n) => `<div class="muted">${esc(n)}</div>`).join("")}</td>
        <td class="small">${fmtAf(v.pop_af)}</td>
        <td class="small">${v.clinvar_sig ? esc(v.clinvar_sig) + ` (${v.clinvar_stars}*)` : "-"}</td>
        <td class="small">${v.revel != null ? "REVEL " + v.revel.toFixed(2) + "<br>" : ""}${v.am_score != null ? "AM " + v.am_score.toFixed(2) + "<br>" : ""}${v.spliceai != null ? "SpliceAI " + v.spliceai.toFixed(2) : ""}</td>
        <td class="small">${v.phenotype_score != null ? v.phenotype_score.toFixed(2) : "-"}</td>
        <td><span class="cls-${v.acmg.short}">${v.acmg.short}</span> <span class="small muted">${v.acmg.points}</span><div>${v.acmg.criteria.map(crit).join("")}</div></td>
        ${C.editable ? `<td><select data-add="${esc(v.key)}" class="small"><option value="">+ report</option>${C.sections.filter((s) => s !== "not_reported").map((s) => `<option>${s}</option>`).join("")}</select></td>` : ""}
      </tr>`).join("")}</table>`;
  }
  function wireAdd(el) {
    if (!el) return;
    el.querySelectorAll("[data-add]").forEach((s) => s.addEventListener("change", () => { if (s.value) addFinding(s.dataset.add, s.value); s.value = ""; }));
  }

  function renderQc() {
    if (!$("qc")) return;
    const q = data.qc;
    if (!q) { setHTML("qc", '<p class="muted">No QC yet.</p>'); return; }
    const rows = Object.entries(q.samples).map(([r, s]) => `<tr><td>${esc(r)}</td><td>${s.variants_pass}</td><td>${s.snv}/${s.indel}</td><td>${s.ti_tv ?? "-"}</td><td>${s.het_hom_ratio ?? "-"}</td>
      <td>${esc(s.inferred_sex ?? "-")} <span class="muted">(declared ${esc(s.declared_sex ?? "-")}, X het ${s.x_het_ratio ?? "-"})</span></td><td>${s.roh_total_mb}</td><td>${s.low_quality_genotypes}</td></tr>`).join("");
    const roh = Object.entries(q.samples).flatMap(([r, s]) => (s.roh_segments || []).slice(0, 10).map((g) => `<tr><td>${esc(r)}</td><td>chr${esc(g.chrom)}:${g.start.toLocaleString()}-${g.end.toLocaleString()}</td><td>${((g.end - g.start) / 1e6).toFixed(1)} Mb</td><td>${g.sites}</td></tr>`)).join("");
    setHTML("qc", `${(q.warnings || []).map((w) => `<div class="warn">${esc(w)}</div>`).join("")}
      <table class="list"><tr><th>Sample</th><th>PASS variants</th><th>SNV/Indel</th><th>Ti/Tv</th><th>Het/Hom</th><th>Genetic sex</th><th>ROH Mb</th><th>Low-quality GT</th></tr>${rows}</table>
      ${q.mendelian ? `<p class="small">Mendelian errors: ${q.mendelian.errors}/${q.mendelian.checked} (${q.mendelian.error_rate != null ? (q.mendelian.error_rate * 100).toFixed(2) + "%" : "-"}) &middot; parentage ${q.parentage_confirmed ? "consistent" : "NOT confirmed"}</p>` : ""}
      ${q.couple_sharing ? `<p class="small">Shared variant fraction between partners: ${q.couple_sharing.shared_fraction ?? "-"} (higher values suggest biological relatedness)</p>` : ""}
      ${roh ? `<h3>Largest runs of homozygosity</h3><table class="list"><tr><th>Sample</th><th>Region</th><th>Length</th><th>Sites</th></tr>${roh}</table>` : ""}`);
  }

  function renderSecondary() {
    if (!$("secondary")) return;
    let html = "";
    for (const [role, vs] of Object.entries(data.secondary || {})) html += `<h3>ACMG SF v3.2 - ${esc(role)}</h3>${variantTable(vs)}`;
    if (data.carrier) html += `<h3>Carrier findings</h3>${variantTable(data.carrier)}`;
    setHTML("secondary", html || '<p class="muted">Secondary findings / carrier analysis not requested.</p>');
    wireAdd($("secondary"));
  }

  function renderCouple() {
    if (!$("couple")) return;
    const c = data.couple;
    if (!c) { setHTML("couple", ""); return; }
    const risk = c.at_risk.length ? `<table class="list"><tr><th>Gene</th><th>Mode</th><th>Partner 1</th><th>Partner 2</th><th>Risk</th></tr>${c.at_risk.map((r) => `<tr><td><i>${esc(r.gene)}</i></td><td>${esc(r.mode)}</td><td class="mono small">${r.partner1.map((k) => esc((pool[k] || {}).hgvsc || k)).join("<br>") || "-"}</td><td class="mono small">${r.partner2.map((k) => esc((pool[k] || {}).hgvsc || k)).join("<br>") || "-"}</td><td class="small">${esc(r.risk)}</td></tr>`).join("")}</table>` : '<p class="muted">No shared-gene or X-linked reproductive risk identified.</p>';
    setHTML("couple", `<h3>Reproductive risk</h3>${risk}<h3>Partner 1 carrier variants</h3>${variantTable(c.partner1)}<h3>Partner 2 carrier variants</h3>${variantTable(c.partner2)}`);
    wireAdd($("couple"));
  }

  function renderAi() {
    if (!$("aiOut")) return;
    const a = data.ai_result, p = data.phenotype_ai, ag = data.agent_log;
    let html = "";
    if (p) html += `<h3>Phenotype extraction</h3><p class="small">${esc(p.summary)}</p><p class="small">Suspected: ${esc((p.suspected_conditions || []).join("; ") || "-")} &middot; genes: ${esc((p.suspected_genes || []).join(", ") || "-")}</p>`;
    if (a) html += `<h3>Interpretation</h3><p><span class="flag flag-${esc(a.result_flag)}">${esc(a.result_flag)}</span> ${esc(a.flag_rationale)}</p>
      <p class="small"><b>Dismissed candidates:</b> ${esc((a.excluded_candidates || []).map((k) => (pool[k] ? pool[k].gene + " " + (pool[k].hgvsc || "") : k)).join("; ") || "-")}</p>`;
    if (ag) {
      const steps = (ag.plan && ag.plan.steps) || [];
      const summary = ag.summary || {};
      html += `<h3>BioClaw agent <span class="muted small" style="font-weight:400">${summary.successful || 0}/${summary.total_steps || steps.length} steps completed</span></h3>`;
      if (steps.length) {
        html += `<table class="agent-steps-table"><thead><tr><th>Skill</th><th>Phase</th><th>Status</th><th>Notes</th></tr></thead><tbody>`;
        html += steps.map((s) => {
          const ok = s.skipped ? "skipped" : (s.result_summary && s.result_summary.success ? "ok" : "fail");
          const statusLabel = s.skipped ? `<span class="muted small">skipped — ${esc(s.skip_reason || "")}</span>`
            : (s.result_summary && s.result_summary.success ? '<span style="color:var(--neg)">✓ ok</span>' : '<span style="color:var(--pos)">✗ failed</span>');
          const warns = (s.result_summary && s.result_summary.warnings || []);
          const notes = s.added_dynamically ? '<em class="muted small">added dynamically</em> ' : "";
          return `<tr class="agent-step-${ok}">
            <td style="font-weight:600">${esc(s.skill)}</td>
            <td class="muted small">${esc(s.phase || "—")}</td>
            <td>${statusLabel}</td>
            <td class="small">${notes}${warns.map((w) => esc(w)).join("; ") || ""}</td>
          </tr>`;
        }).join("");
        html += `</tbody></table>`;
        if (ag.plan && ag.plan.reasoning) html += `<p class="small muted" style="margin-top:8px"><b>Plan reasoning:</b> ${esc(ag.plan.reasoning)}</p>`;
      }
    }
    setHTML("aiOut", html || '<p class="muted">AI was not run for this case.</p>');
  }

  async function load() {
    const r = await fetch(`/api/cases/${C.id}/data`);
    if (!r.ok) return;
    data = await r.json();
    pool = {};
    const addAll = (vs) => (vs || []).forEach((v) => { pool[v.key] = pool[v.key] || v; });
    addAll(data.candidates);
    Object.values(data.secondary || {}).forEach(addAll);
    addAll(data.carrier);
    if (data.couple) { addAll(data.couple.partner1); addAll(data.couple.partner2); }
    review = data.review ? JSON.parse(JSON.stringify(data.review)) : null;
    setHTML("warnings", (data.warnings || []).map((w) => `<div class="warn">${esc(w)}</div>`).join(""));
    renderReview(); renderSummary();
    setText("nCand", data.candidates.length || "");
    setHTML("candidates", variantTable(data.candidates, {rank: true}));
    wireAdd($("candidates"));
    renderQc(); renderSecondary(); renderCouple(); renderAi();
  }
  load();
})();
