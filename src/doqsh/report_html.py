"""Offline, zero-dependency HTML report engine for DoQSh."""
from html import escape, unescape
import re

BASE_CSS = """
:root{--fg:#16262e;--muted:#4d606a;--accent:#075658;--border:#d2e0e0;--bg-soft:#f5f9f9}
*{box-sizing:border-box}
body{max-width:1080px;margin:2rem auto;padding:0 1.25rem 3rem;font:15px/1.6 system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:var(--fg);background:#fff}
h1,h2,h3{color:var(--accent);line-height:1.25}
h1{margin:0 0 .35rem;font-size:1.75rem}
h2{margin:2rem 0 .65rem;padding-bottom:.3rem;border-bottom:1px solid var(--border);font-size:1.25rem;scroll-margin-top:1rem}
h3{margin:1.25rem 0 .4rem;font-size:1.02rem}
p{margin:.5rem 0}
a{color:#064f63}
code{overflow-wrap:anywhere;font-size:.9em;background:var(--bg-soft);padding:.1em .32em;border-radius:3px}
svg{max-width:100%;height:auto}
.subtitle{margin:0 0 .75rem;color:var(--muted);font-size:.95rem}
.scope-banner{background:var(--bg-soft);border-left:4px solid var(--accent);padding:.7rem 1rem;border-radius:4px;margin:.75rem 0 1rem}
.scope-banner p{margin:0}
.summary-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:.75rem;margin:1rem 0}
.stat-card{border:1px solid var(--border);border-radius:6px;padding:.65rem .85rem;background:#fff}
.stat-label{font-size:.78rem;text-transform:uppercase;letter-spacing:.03em;color:var(--muted)}
.stat-value{font-size:1.1rem;font-weight:600;margin-top:.15rem;color:var(--fg)}
.flag-box{border-radius:6px;padding:.85rem 1rem;margin:1rem 0;border:1px solid var(--border)}
.flag-box.has-flags{background:#fff8f6;border-color:#e8b4ae}
.flag-box.no-flags{background:#f7fbfa;border-color:#c6deda}
.flag-title{font-weight:600;margin:0 0 .45rem;color:var(--fg)}
.flag-list{margin:.25rem 0 0;padding-left:1.2rem}
.flag-list li{margin:.35rem 0}
.flag-link{margin-left:.4rem;font-size:.9em;white-space:nowrap}
.toc{background:var(--bg-soft);border:1px solid var(--border);border-radius:6px;padding:.75rem 1rem;margin:1rem 0 1.5rem}
.toc-title{font-weight:600;font-size:.85rem;text-transform:uppercase;letter-spacing:.04em;color:var(--muted);margin-bottom:.4rem}
.toc-list{margin:0;padding-left:1.25rem;columns:2;column-gap:1.5rem}
.toc-list li{break-inside:avoid;margin:.18rem 0}
.table-wrap{overflow-x:auto;margin:.75rem 0 1rem}
table{border-collapse:collapse;width:100%;font-size:.94rem}
th,td{padding:.52rem .65rem;text-align:left;border-bottom:1px solid var(--border);vertical-align:top}
th{background:var(--bg-soft);font-weight:600}
.badge{display:inline-block;padding:.12rem .5rem;border-radius:999px;font-size:.82rem;font-weight:600;border:1px solid transparent;white-space:nowrap}
.badge-risk{color:#8a1c1c;background:#fdecec;border-color:#f3c2c2}
.badge-warn{color:#7a4b00;background:#fff4db;border-color:#f0d394}
.badge-ok{color:#0f5a3c;background:#e6f6ee;border-color:#b8e3cd}
.badge-info{color:#0a4f66;background:#e7f4f8;border-color:#bedde7}
.badge-skip{color:#45565f;background:#eff3f5;border-color:#d2dce0}
details{margin:.5rem 0;border:1px solid var(--border);border-radius:5px;padding:.4rem .75rem;background:#fbfdfd}
summary{cursor:pointer;font-weight:600;color:var(--accent)}
.report-footer{margin-top:2.25rem;padding-top:.75rem;border-top:1px solid var(--border);color:var(--muted);font-size:.9rem}
@media (max-width:680px){.toc-list{columns:1}}
@media print{body{max-width:none;margin:0;padding:0;font-size:11pt}.toc{display:none}.stat-card,.flag-box,.table-wrap,details{break-inside:avoid}a{color:var(--fg);text-decoration:none}}
""".strip()

_BADGE_GROUPS = (
    ("badge-risk", ("Risk detected", "Version mismatch", "leakage", "blocked")),
    ("badge-warn", ("Overlap observed", "Match observed", "Partially evaluated", "Partially computed",
                    "Missing structure information", "Origin review needed", "Review needed",
                    "Shared source observed", "No version recorded", "Rows excluded",
                    "partial", "insufficient_calibration")),
    ("badge-ok", ("Computed", "No overlap observed", "No match observed", "Same version",
                  "No rows excluded", "computed")),
    ("badge-info", ("Researcher declaration",)),
)
_BADGE_CLASSES = {label: cls for cls, labels in _BADGE_GROUPS for label in labels}
_H2_PREFIX = re.compile(r"^\s*<h2>(.*?)</h2>\s*", re.S)
_TABLE_BLOCK = re.compile(r"(<table\b.*?</table>)", re.S)
_SLUG_INVALID = re.compile(r"[^a-z0-9]+")


def status_badge(status):
    """Render a neutral status pill preserving the exact escaped status label."""
    text = str(status)
    return f'<span class="badge {_BADGE_CLASSES.get(text, "badge-skip")}">{escape(text)}</span>'


def extract_section(section_id, fragment, default_title=""):
    """Split a legacy '<h2>Title</h2>body' HTML fragment into (id, title, body)."""
    match = _H2_PREFIX.match(fragment)
    if match:
        title = unescape(match.group(1)).strip()
        if title:
            return section_id, title, fragment[match.end():]
    fallback = str(default_title).strip()
    if not fallback:
        raise ValueError(f"Section {section_id!r} has no leading <h2> heading and no default_title.")
    return section_id, fallback, fragment


def render_findings_table(findings):
    rows = "".join(
        f"<tr><th>{escape(str(f['title']))}</th><td>{status_badge(f['status'])}</td>"
        f"<td>{escape(str(f['detail']))}</td></tr>" for f in findings
    )
    return f"<table><tr><th>Check</th><th>Result</th><th>Basis and limits</th></tr>{rows}</table>"


def render_metrics_table(metrics):
    fmt = lambda x: "—" if x is None else f"{x:.4g}"
    rows = "".join(
        f"<tr><th>{escape(str(k))}</th><td>{v['n_scored']} / {v['n_total']}</td>"
        + "".join(f"<td>{fmt(v[m])}</td>" for m in ("rmse", "mae", "r2")) + "</tr>"
        for k, v in metrics.items()
    )
    return (
        f"<table><tr><th>Set</th><th>Scored / total</th><th>RMSE</th><th>MAE</th><th>R²</th></tr>{rows}</table>"
        "<p>A record is excluded from the metrics if its measurement or prediction is missing. "
        "A dash marks an undefined value.</p>"
    )


def render_file_identities(inputs):
    items = "".join(f"<li>{escape(str(v['name']))} <code>{escape(str(v['sha256']))}</code></li>" for v in inputs.values())
    return f"<ul>{items}</ul>"


def render_version_footer(report, default_schema):
    parts = [f"Version {escape(str(report['version']))}"] if report.get("version") else []
    parts.append(f"Report schema {escape(str(report.get('report_schema', default_schema)))}")
    return f"{' · '.join(parts)} · RDKit {escape(str(report.get('rdkit', '')))}"


def _first_sentence(text):
    text = str(text or "").strip()
    return re.split(r"(?<=[.!?])\s+", text, maxsplit=1)[0] if text else ""


def _overlap_state(report):
    """Return (exact_overlap_count, not_verified) without conflating unverified with zero."""
    findings = report.get("findings") or ()
    overlap_findings = [f for f in findings if str(f.get("title", "")).startswith("Molecule overlap")]
    no_train = any(f.get("title") == "Training records" and f.get("status") == "No data provided" for f in findings)
    not_verified = no_train or any(f.get("status") in ("Partially evaluated", "No data provided") for f in overlap_findings)
    records = report.get("records") or []
    if any("matching_train_rows" in r or "matching_test_rows" in r for r in records):
        count = sum(bool(r.get("matching_train_rows") or r.get("matching_test_rows")) for r in records)
    else:
        count = 0
        for f in overlap_findings:
            if f.get("status") == "Risk detected":
                m = re.match(r"(\d+)/", str(f.get("detail", "")))
                count += int(m.group(1)) if m else 1
    return count, not_verified


def build_executive_summary(report, *, section_ids=None):
    """Build neutral, evidence-based summary cards and red-flag callouts."""
    available = set(section_ids) if section_ids is not None else None
    flags = []

    def add_flag(level, text, preferred):
        target = preferred if (available is None or preferred in available) else (
            "audit-findings" if "audit-findings" in available else None
        )
        flags.append((level, text, target))

    findings = report.get("findings") or ()
    rdkit = report.get("rdkit_check") or {}
    unreadable_train = report.get("unreadable_train_rows") or []
    overlaps, overlap_not_verified = _overlap_state(report)

    # 1. Numeric/structural checks not represented as risk/warn statuses in findings
    mismatched = report.get("mismatched_rows")
    comp = report.get("comparison") or {}
    if mismatched:
        tol = f" (atol = {report['atol']:g})" if isinstance(report.get("atol"), (int, float)) else ""
        add_flag("risk", f"{len(mismatched)} prediction(s) outside replay tolerance{tol}.", "model-replay")
    elif comp.get("mismatches"):
        tol = f" (atol = {comp['atol']:g})" if isinstance(comp.get("atol"), (int, float)) else ""
        add_flag("risk", f"{comp['mismatches']} reproduced prediction(s) outside tolerance{tol}.", "audit-findings")

    if (report.get("fit_trace") or {}).get("status") == "leakage":
        add_flag("risk", "Fit log records held-out molecules used during fitting.", "leakage-similarity-uncertainty")

    # 2. Flags derived directly from report["findings"] (deduplicating overlap/rdkit/unreadable fallbacks)
    covered = set()
    for f in findings:
        title, status = str(f.get("title", "")), str(f.get("status", ""))
        cls = _BADGE_CLASSES.get(status, "badge-skip")
        if cls not in ("badge-risk", "badge-warn"):
            continue
        level = "risk" if cls == "badge-risk" else "warn"
        head = _first_sentence(f.get("detail", ""))
        if title == "RDKit version (model / audit)":
            covered.add("rdkit")
            if status == "Version mismatch" and rdkit.get("model") and rdkit.get("installed"):
                msg = f"RDKit version mismatch (model {rdkit['model']}, audit {rdkit['installed']})."
            elif status == "No version recorded":
                msg = "Model file records no RDKit version."
            else:
                msg = f"{title} ({status}): {head}" if head else f"{title}: {status}."
            add_flag(level, msg, "audit-findings")
        elif title.startswith("Molecule overlap"):
            if status == "Risk detected":
                covered.add("overlap_risk")
                add_flag("risk", f"{title}: {head}" if head else f"{title}: {status}.", "model-replay")
            else:
                covered.add("overlap_partial")
                add_flag("warn", f"{title}: partially evaluated (exact overlap not verified).", "audit-findings")
        elif title == "Unreadable training structures":
            covered.add("unreadable_train")
            msg = f"{len(unreadable_train)} unreadable training structure(s)." if unreadable_train else (
                f"{title}: {head}" if head else f"{title}: {status}."
            )
            add_flag(level, msg, "audit-findings")
        else:
            if title == "Structure readability":
                covered.add("readability")
            add_flag(level, f"{title} ({status}): {head}" if head else f"{title}: {status}.", "audit-findings")

    # 3. Remaining numeric/threshold checks and fallbacks for synthetic/partial reports
    if overlaps and "overlap_risk" not in covered:
        add_flag("risk", f"{overlaps} exact structure overlap(s) between evaluation and reference sets.", "model-replay")
    if overlap_not_verified and "overlap_partial" not in covered:
        add_flag("warn", "Exact structure overlap was not verified (missing training records or unreadable structures).", "audit-findings")
    if "rdkit" not in covered:
        if rdkit.get("status") == "different":
            add_flag("risk", f"RDKit version mismatch (model {rdkit.get('model')}, audit {rdkit.get('installed')}).", "audit-findings")
        elif rdkit.get("status") == "missing":
            add_flag("warn", "Model file records no RDKit version.", "audit-findings")

    rob = (report.get("scientific_checks") or {}).get("robustness") or {}
    if rob.get("status") == "computed" and rob.get("p_value") is not None and rob["p_value"] > 0.05:
        add_flag("warn", f"Y-scrambling empirical p = {rob['p_value']:.4g} (> 0.05).", "audit-findings")

    std = report.get("standardized_matches") or {}
    if std.get("n_groups_cross_set"):
        add_flag("warn", f"{std['n_groups_cross_set']} cross-set structure match group(s) after standardization.", "standardized-matches")

    if unreadable_train and "unreadable_train" not in covered:
        add_flag("warn", f"{len(unreadable_train)} unreadable training structure(s).", "audit-findings")
    unreadable_eval = sum(v.get("unreadable_structure", 0) for v in (report.get("coverage") or {}).values())
    if unreadable_eval and "readability" not in covered:
        add_flag("warn", f"{unreadable_eval} unreadable evaluation structure(s).", "model-replay")

    target_check = report.get("target_check")
    if isinstance(target_check, dict):
        n_src = sum(c.get(k, 0) for c in (target_check.get("counts") or {}).values()
                    for k in ("value_mismatch", "structure_mismatch", "relation_mismatch"))
        if n_src:
            add_flag("warn", f"{n_src} source measurement mismatch(es) against reference table.", "source-measurement-audit")

    # 4. Summary cards
    cards, counts = [], report.get("counts") or {}
    if counts:
        row_text = " · ".join(f"{counts[k]} {k}" for k in ("train", "test", "external") if counts.get(k))
        if row_text:
            cards.append(("Dataset rows", row_text))
    if "compared" in report:
        cards.append(("Outside tolerance", f"{len(mismatched or ())} / {report['compared']}"))
    elif comp.get("n"):
        cards.append(("Outside tolerance", f"{comp['mismatches']} / {comp['n']}"))
    if counts or overlaps or overlap_not_verified:
        if overlaps:
            ov_val = f"{overlaps} (partial)" if overlap_not_verified else str(overlaps)
        elif overlap_not_verified:
            ov_val = "Not verified"
        else:
            ov_val = "0"
        cards.append(("Exact overlaps (train/test)", ov_val))
    test_rmse = (
        ((report.get("scores") or {}).get("test") or {}).get("replayed", {}).get("rmse")
        if "scores" in report else ((report.get("metrics") or {}).get("test") or {}).get("rmse")
    )
    if test_rmse is not None:
        cards.append(("Test RMSE", f"{test_rmse:.4g}"))
    if findings:
        cards.append(("Audit checks", f"{len(findings)} ({sum(f.get('status') == 'Risk detected' for f in findings)} risk)"))

    parts = []
    if cards:
        parts.append('<div class="summary-grid">' + "".join(
            f'<div class="stat-card"><div class="stat-label">{escape(k)}</div>'
            f'<div class="stat-value">{escape(v)}</div></div>' for k, v in cards
        ) + "</div>")
    if flags:
        items = "".join(
            f'<li><span class="badge {"badge-risk" if lvl == "risk" else "badge-warn"}">'
            f'{"Risk" if lvl == "risk" else "Notice"}</span> {escape(txt)}'
            + (f' <a class="flag-link" href="#{escape(tgt)}">View section</a>' if tgt else "") + "</li>"
            for lvl, txt, tgt in flags
        )
        parts.append(
            f'<div class="flag-box has-flags" role="region" aria-label="Evidence flags">'
            f'<div class="flag-title">Evidence flags ({len(flags)})</div><ul class="flag-list">{items}</ul></div>'
        )
    else:
        parts.append(
            '<div class="flag-box no-flags" role="region" aria-label="Evidence flags">'
            '<div class="flag-title">Evidence flags</div>'
            '<p>No automated evidence flags were triggered by the checks performed in this report. '
            'This is a summary of recorded checks, not an OECD compliance approval.</p></div>'
        )
    return "".join(parts)


def render_document(title, heading, intro_html, sections, *, subtitle="", footer_html=""):
    """Render a standalone offline HTML report with unique h2 IDs and a TOC."""
    seen, normalized = set(), []
    for raw_id, sec_title, body_html in sections:
        base = _SLUG_INVALID.sub("-", str(raw_id).strip().lower()).strip("-") or "section"
        sid, n = base, 2
        while sid in seen:
            sid, n = f"{base}-{n}", n + 1
        seen.add(sid)
        normalized.append((sid, str(sec_title), _TABLE_BLOCK.sub(r'<div class="table-wrap">\1</div>', body_html)))

    toc_html = ""
    if normalized:
        toc_items = "".join(f'<li><a href="#{sid}">{escape(t)}</a></li>' for sid, t, _ in normalized)
        toc_html = f'<nav class="toc" aria-label="Contents"><div class="toc-title">Contents</div><ol class="toc-list">{toc_items}</ol></nav>'
    sec_html = "".join(
        f'<section class="report-section" aria-labelledby="{sid}"><h2 id="{sid}">{escape(t)}</h2>{b}</section>'
        for sid, t, b in normalized
    )
    sub_html = f'<p class="subtitle">{escape(subtitle)}</p>' if subtitle else ""
    foot_html = f'<footer class="report-footer"><p>{footer_html}</p></footer>' if footer_html else ""
    return (
        f'<!doctype html><html lang="en"><head><meta charset="utf-8">'
        f'<meta name="viewport" content="width=device-width,initial-scale=1">'
        f'<title>{escape(str(title))}</title><style>{BASE_CSS}</style></head>'
        f'<body><header class="report-header"><h1>{escape(str(heading))}</h1>{sub_html}</header>'
        f'{intro_html}{toc_html}<main>{sec_html}</main>{foot_html}</body></html>'
    )
