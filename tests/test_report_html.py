"""Contract tests for the offline HTML report engine and all 4 report entry points."""
import csv
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from sklearn.linear_model import LinearRegression

import doqsh
from doqsh import audit_deepchem, audit_model, audit_predictions, conformal_intervals, report_html


class _HtmlOutline(HTMLParser):
    """Collect h2 elements, TOC links (href + text), internal anchor links, and script tags."""

    def __init__(self):
        super().__init__()
        self.h2s = []
        self.toc_links = []
        self.all_fragment_hrefs = []
        self.has_toc = False
        self.script_tags = 0
        self._in_h2 = False
        self._h2_id = None
        self._h2_buf = []
        self._toc_depth = 0
        self._in_toc_a = False
        self._toc_href = None
        self._toc_buf = []

    def handle_starttag(self, tag, attrs):
        attr_map = dict(attrs)
        if tag == "script":
            self.script_tags += 1
        elif tag == "nav" and "toc" in (attr_map.get("class") or "").split():
            self.has_toc = True
            self._toc_depth += 1
        elif self._toc_depth > 0 and tag == "nav":
            self._toc_depth += 1
        elif tag == "h2":
            self._in_h2 = True
            self._h2_id = attr_map.get("id")
            self._h2_buf = []
        elif tag == "a":
            href = attr_map.get("href") or ""
            if href.startswith("#"):
                self.all_fragment_hrefs.append(href[1:])
                if self._toc_depth > 0:
                    self._in_toc_a = True
                    self._toc_href = href[1:]
                    self._toc_buf = []

    def handle_endtag(self, tag):
        if tag == "h2" and self._in_h2:
            self.h2s.append((self._h2_id, "".join(self._h2_buf).strip()))
            self._in_h2 = False
            self._h2_id = None
            self._h2_buf = []
        elif tag == "a" and self._in_toc_a:
            self.toc_links.append((self._toc_href, "".join(self._toc_buf).strip()))
            self._in_toc_a = False
            self._toc_href = None
            self._toc_buf = []
        elif tag == "nav" and self._toc_depth > 0:
            self._toc_depth -= 1

    def handle_data(self, data):
        if self._in_h2:
            self._h2_buf.append(data)
        if self._in_toc_a:
            self._toc_buf.append(data)


def _parse_outline(html_text):
    parser = _HtmlOutline()
    parser.feed(html_text)
    return parser


class ReportHtmlContractTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def _assert_structural_invariants(self, html_text, *, forbid_legacy_brand=True):
        outline = _parse_outline(html_text)
        if forbid_legacy_brand:
            self.assertNotIn("QSAR-Inspector", html_text)
        self.assertEqual(outline.script_tags, 0, "HTML report must not embed <script> tags")
        self.assertIn("@media print", html_text)
        self.assertTrue(outline.has_toc, "HTML report must include <nav class='toc'>")
        self.assertTrue(outline.h2s, "HTML report must include at least one <h2> section")

        ids = [sid for sid, _ in outline.h2s]
        self.assertTrue(all(ids), f"Every <h2> must carry a non-empty id=: {outline.h2s}")
        self.assertEqual(len(ids), len(set(ids)), f"Duplicate <h2> ids found: {ids}")

        id_set = set(ids)
        self.assertTrue(outline.toc_links, "TOC must link to sections")
        for target, text in outline.toc_links:
            self.assertIn(target, id_set, f"TOC href='#{target}' does not match any <h2 id=...>")
            self.assertTrue(text, f"TOC link for '#{target}' must have non-empty text")
        for target in outline.all_fragment_hrefs:
            self.assertIn(target, id_set, f"Internal link href='#{target}' does not match any <h2 id=...>")

        header_and_summary = html_text.split('<nav class="toc"', 1)[0]
        self.assertIsNone(
            re.search(r"\b(PASS|APPROVED|OECD COMPLIANT)\b", header_and_summary, re.IGNORECASE),
            "Executive summary / red-flag box must never contain compliance approval language",
        )
        self.assertIsNone(
            re.search(r"\b(APPROVED|OECD COMPLIANT)\b", html_text, re.IGNORECASE),
            "HTML report must never contain approval or OECD-compliant claims",
        )
        return outline

    def _make_clean_model_and_data(self):
        # Distinct ring scaffolds between train and test so scaffold separation is fully evaluated and clean.
        train_smiles = [
            "c1ccccc1", "Cc1ccccc1", "c1ccncc1", "c1ccoc1",
            "c1ccsc1", "C1CCCCC1", "C1CCCC1", "C1CCC1",
        ]
        test_smiles = [
            "c1ccc2ccccc2c1", "c1ccc2ncccc2c1", "c1ccc2[nH]ccc2c1", "c1ccc2occc2c1",
        ]
        feats = {"descriptors": ["MolWt", "TPSA"]}
        X_tr, _ = doqsh.featurize(train_smiles, feats)
        y_tr = 0.05 * X_tr[:, 0] - 0.02 * X_tr[:, 1] + 1.0
        est = LinearRegression().fit(X_tr, y_tr)
        model_path = doqsh.export_model(est, feats, self.root / "clean_model.json", check_smiles=train_smiles)

        X_te, _ = doqsh.featurize(test_smiles, feats)
        y_te_pred = est.predict(X_te)
        data_path = self.root / "clean_data.csv"
        with data_path.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["record_id", "smiles", "split", "y", "y_pred"])
            for idx, (s, y) in enumerate(zip(train_smiles, y_tr, strict=True), start=1):
                w.writerow([f"tr{idx}", s, "train", f"{y:.6f}", ""])
            for idx, (s, yp) in enumerate(zip(test_smiles, y_te_pred, strict=True), start=1):
                w.writerow([f"te{idx}", s, "test", f"{yp + 0.01:.6f}", f"{yp:.12f}"])
        return data_path, model_path

    def test_demo_report_sections_toc_and_branding(self):
        page = doqsh.demo(output=self.root / "demo")
        html_text = page.read_text(encoding="utf-8")
        outline = self._assert_structural_invariants(html_text)
        titles = [t for _, t in outline.h2s]
        self.assertGreaterEqual(len(titles), 17)
        for required in (
            "Audit findings",
            "Model replay and evaluation scores",
            "Performance of submitted predictions",
            "OECD principles and audit scope",
            "SHAP · mean absolute contribution",
            "Classical QSAR validation",
            "Replicate and conflicting measurements",
            "Matches after standardization only",
            "Training fit (goodness of fit)",
            "Baselines and residuals",
            "Applicability domain (kNN distance)",
            "Leverage, Mahalanobis distance and Williams plot",
            "Local prediction error",
            "Performance inside and outside the applicability domain",
            "Activity cliffs",
            "Training leakage, structural similarity and uncertainty",
            "Reproducibility record",
            "File identities",
        ):
            self.assertIn(required, titles)
        self.assertLess(titles.index("Audit findings"), titles.index("Model replay and evaluation scores"))
        self.assertIn("not an OECD", html_text)
        self.assertIn("flag-box has-flags", html_text)

    def test_audit_clean_scenario_has_no_false_alarms(self):
        data_path, model_path = self._make_clean_model_and_data()
        page = doqsh.audit(data_path, model_path, output=self.root / "clean", scientific=False)
        html_text = page.read_text(encoding="utf-8")
        outline = self._assert_structural_invariants(html_text)
        titles = [t for _, t in outline.h2s]
        self.assertGreaterEqual(len(titles), 15)
        self.assertIn("Audit findings", titles)
        self.assertIn("Model replay and evaluation scores", titles)
        self.assertIn("File identities", titles)
        self.assertIn("Exact overlaps (train/test)", html_text)
        self.assertIn("flag-box no-flags", html_text)
        self.assertNotIn("flag-box has-flags", html_text)

    def test_audit_flagged_scenario_reports_leakage_overlap_mismatch_and_rdkit(self):
        data_path, model_path = self._make_clean_model_and_data()
        rows = data_path.read_text(encoding="utf-8").splitlines()
        rows.append("tr_bad,???,train,1.0,")
        rows.append("te_overlap,c1ccccc1,test,2.0,999.0")
        dirty_csv = self.root / "dirty_data.csv"
        dirty_csv.write_text("\n".join(rows) + "\n", encoding="utf-8")

        spec = json.loads(model_path.read_text(encoding="utf-8"))
        spec["rdkit_version"] = "2019.03.1"
        dirty_model = self.root / "dirty_model.json"
        dirty_model.write_text(json.dumps(spec), encoding="utf-8")

        manifest = self.root / "manifest.json"
        manifest.write_text(
            json.dumps([{"stage": "scaler", "fit_ids": ["tr1", "te1"]}]),
            encoding="utf-8",
        )

        page = doqsh.audit(
            dirty_csv,
            dirty_model,
            output=self.root / "dirty",
            scientific=False,
            fit_manifest=manifest,
        )
        html_text = page.read_text(encoding="utf-8")
        self._assert_structural_invariants(html_text)
        self.assertIn("flag-box has-flags", html_text)
        self.assertNotIn("flag-box no-flags", html_text)
        self.assertIn("outside replay tolerance", html_text)
        self.assertIn("Fit log records held-out molecules", html_text)
        self.assertIn("Molecule overlap (train / test)", html_text)
        self.assertIn("RDKit version mismatch", html_text)
        self.assertIn("unreadable training structure", html_text)

    def test_audit_predictions_and_deepchem_branding_and_sections(self):
        csv_path = self.root / "preds.csv"
        csv_path.write_text(
            "smiles,split,y,y_pred\nc1ccccc1,train,1,1\nc1ccncc1,train,2,2\n"
            "c1ccoc1,test,3,3.1\nc1ccsc1,test,4,3.9\n",
            encoding="utf-8",
        )
        pred_page = audit_predictions(csv_path, output=self.root / "pred_out")
        pred_html = pred_page.read_text(encoding="utf-8")
        pred_outline = self._assert_structural_invariants(pred_html)
        pred_titles = [t for _, t in pred_outline.h2s]
        self.assertGreaterEqual(len(pred_titles), 4)
        for required in (
            "Audit findings",
            "Performance of submitted predictions",
            "test · classical metrics",
            "File identities",
        ):
            self.assertIn(required, pred_titles)
        self.assertIn("flag-box no-flags", pred_html)

        dc = SimpleNamespace(__version__="fixture", data=SimpleNamespace(NumpyDataset=lambda **kw: kw))
        model = SimpleNamespace(predict=lambda ds, transformers: np.array([1.0, 2.0, 3.1, 9.0]))
        feat = SimpleNamespace(featurize=lambda ss: np.ones((len(ss), 2)))
        with patch.dict("sys.modules", deepchem=dc):
            dc_page = audit_deepchem(model, feat, csv_path, output=self.root / "dc_out")
        dc_html = dc_page.read_text(encoding="utf-8")
        dc_outline = self._assert_structural_invariants(dc_html)
        dc_titles = [t for _, t in dc_outline.h2s]
        self.assertGreaterEqual(len(dc_titles), 4)
        self.assertIn("Performance of reproduced predictions", dc_titles)
        self.assertIn("flag-box has-flags", dc_html)
        self.assertIn("outside tolerance", dc_html)

    def test_m1_predictions_without_train_shows_not_verified_overlap(self):
        csv_path = self.root / "no_train.csv"
        csv_path.write_text(
            "smiles,split,y,y_pred\nc1ccccc1,test,1.0,1.1\nc1ccncc1,test,2.0,1.9\n",
            encoding="utf-8",
        )
        page = audit_predictions(csv_path, output=self.root / "no_train_out")
        html_text = page.read_text(encoding="utf-8")
        self._assert_structural_invariants(html_text)
        self.assertIn(
            '<div class="stat-label">Exact overlaps (train/test)</div><div class="stat-value">Not verified</div>',
            html_text,
        )
        self.assertNotIn(
            '<div class="stat-label">Exact overlaps (train/test)</div><div class="stat-value">0</div>',
            html_text,
        )
        self.assertIn("flag-box has-flags", html_text)
        self.assertIn("partially evaluated", html_text)

    def test_m2_stereo_only_match_triggers_notice_flag(self):
        csv_path = self.root / "stereo.csv"
        csv_path.write_text(
            "smiles,split,y,y_pred\n"
            "C[C@H](O)c1ccccc1,train,1.0,1.0\n"
            "C[C@@H](O)c1ccccc1,test,2.0,2.0\n"
            "c1ccncc1,train,3.0,3.0\n"
            "c1ccoc1,test,4.0,4.0\n",
            encoding="utf-8",
        )
        page = audit_predictions(csv_path, output=self.root / "stereo_out")
        html_text = page.read_text(encoding="utf-8")
        self._assert_structural_invariants(html_text)
        self.assertIn("flag-box has-flags", html_text)
        self.assertNotIn("flag-box no-flags", html_text)
        self.assertIn("Records matching the training set except for stereochemistry (Match observed)", html_text)

    def test_conformal_intervals_computed_below_target_and_blocked(self):
        rows = [["t", "CO", "train", "", ""]] + [
            [str(n), "C" * n, "calibration", str(n), "0"] for n in range(1, 11)
        ] + [["e", "CN", "test", "10", "0"], ["q", "CS", "test", "", "1"]]
        src = self.root / "uq.csv"
        with src.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["record_id", "smiles", "split", "y", "y_pred"])
            w.writerows(rows)

        ok_page = conformal_intervals(src, output=self.root / "uq_ok")
        ok_html = ok_page.read_text(encoding="utf-8")
        ok_outline = self._assert_structural_invariants(ok_html)
        ok_titles = [t for _, t in ok_outline.h2s]
        self.assertGreaterEqual(len(ok_titles), 4)
        for required in ("Intervals generated", "Calibration summary", "Group coverage", "Input and provenance"):
            self.assertIn(required, ok_titles)
        # Provenance caveat always surfaces as a Notice flag rather than silently showing no-flags.
        self.assertIn("flag-box has-flags", ok_html)
        self.assertIn("No fit log was provided", ok_html)

        # M3: Test observation far outside calibration radius -> coverage < 0.90 triggers Notice -> #group-coverage.
        low_rows = [list(r) for r in rows]
        low_rows[-2][3] = "100"
        low_src = self.root / "uq_low.csv"
        with low_src.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["record_id", "smiles", "split", "y", "y_pred"])
            w.writerows(low_rows)
        low_page = conformal_intervals(low_src, output=self.root / "uq_low")
        low_html = low_page.read_text(encoding="utf-8")
        self._assert_structural_invariants(low_html)
        self.assertIn("flag-box has-flags", low_html)
        self.assertIn("below 90% target", low_html)
        self.assertIn('href="#group-coverage"', low_html)

        # Blocked due to overlap between train and test.
        rows[-1][1] = rows[0][1]
        blocked_src = self.root / "uq_blocked.csv"
        with blocked_src.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["record_id", "smiles", "split", "y", "y_pred"])
            w.writerows(rows)
        blk_page = conformal_intervals(blocked_src, output=self.root / "uq_blk")
        blk_html = blk_page.read_text(encoding="utf-8")
        blk_outline = self._assert_structural_invariants(blk_html)
        blk_titles = [t for _, t in blk_outline.h2s]
        self.assertGreaterEqual(len(blk_titles), 2)
        self.assertIn("Interval generation blocked", blk_titles)
        self.assertIn("Input and provenance", blk_titles)
        self.assertIn("flag-box has-flags", blk_html)

    def test_extract_section_rejects_missing_heading_without_default_title(self):
        with self.assertRaises(ValueError):
            report_html.extract_section("x", "<p>body</p>")
        with self.assertRaises(ValueError):
            report_html.extract_section("x", "<h2>   </h2><p>body</p>")
        self.assertEqual(
            report_html.extract_section("x", "<p>body</p>", default_title="Fallback"),
            ("x", "Fallback", "<p>body</p>"),
        )
        self.assertEqual(
            report_html.extract_section("x", "<h2>My &amp; Title</h2><p>body</p>"),
            ("x", "My & Title", "<p>body</p>"),
        )

    def test_xss_escaping_in_new_components(self):
        data_path, model_path = self._make_clean_model_and_data()
        spec = json.loads(model_path.read_text(encoding="utf-8"))
        spec["rdkit_version"] = "<script>alert('rdkit')</script>"
        xss_model = self.root / "xss_model.json"
        xss_model.write_text(json.dumps(spec), encoding="utf-8")

        card = self.root / "card.json"
        card.write_text(json.dumps({"endpoint": "<script>alert('card')</script>"}), encoding="utf-8")

        manifest = self.root / "xss_manifest.json"
        manifest.write_text(
            json.dumps([{"stage": "<script>alert('stage')</script>", "fit_ids": ["tr1", "te1"]}]),
            encoding="utf-8",
        )

        page = doqsh.audit(
            data_path,
            xss_model,
            metadata=card,
            output=self.root / "xss_out",
            scientific=False,
            fit_manifest=manifest,
        )
        html_text = page.read_text(encoding="utf-8")
        self.assertNotIn("<script>", html_text)
        self.assertIn("&lt;script&gt;alert(&#x27;rdkit&#x27;)&lt;/script&gt;", html_text)
        self.assertIn("&lt;script&gt;alert(&#x27;card&#x27;)&lt;/script&gt;", html_text)
        self.assertIn("&lt;script&gt;alert(&#x27;stage&#x27;)&lt;/script&gt;", html_text)

        doc = report_html.render_document(
            "<script>title</script>",
            "<script>h1</script>",
            "",
            [("dup", "<script>s1</script>", "<p>a</p>"), ("dup", "Second", "<p>b</p>")],
            subtitle="<script>sub</script>",
        )
        self.assertNotIn("<script>", doc)
        self.assertIn("&lt;script&gt;s1&lt;/script&gt;", doc)
        outline = _parse_outline(doc)
        self.assertEqual([sid for sid, _ in outline.h2s], ["dup", "dup-2"])

    def test_legacy_audit_model_render_keeps_default_brand_and_schema(self):
        report = dict(
            findings=[],
            metrics={},
            counts={},
            inputs={},
            rdkit="2025.09.6",
            report_schema=audit_model.REPORT_SCHEMA,
            version="1.2.3",
            scope="Legacy scope.",
            stereo_overlap=[],
            masked_excluded={},
        )
        page = audit_model.render(report)
        self.assertIn("QSAR-Inspector", page)
        self.assertIn("Version 1.2.3", page)
        self.assertIn(f"Report schema {audit_model.REPORT_SCHEMA}", page)
        self._assert_structural_invariants(page, forbid_legacy_brand=False)


if __name__ == "__main__":
    unittest.main()
