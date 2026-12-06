import csv
import json
from pathlib import Path
import tempfile
import sys
import unittest
from unittest.mock import patch

from doqsh import conformal_intervals
from doqsh.uncertainty import _radius


class ConformalTests(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root=Path(t.name)
        self.rows=[["t","CO","train","",""]]+[
            [str(n),"C"*n,"calibration",str(n),"0"] for n in range(1,11)
        ]+[["e","CN","test","10","0"],["q","CS","test","","1"]]

    def run_case(self,name,method="global",manifest=None):
        src=self.root/(name+".csv")
        with src.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f); w.writerow(["record_id","smiles","split","y","y_pred"]);w.writerows(self.rows)
        path=conformal_intervals(src,output=self.root/name,method=method,fit_manifest=manifest)
        self.assertTrue(path.is_file())
        return json.loads(path.with_name("audit.json").read_text(encoding="utf-8"))

    def test_finite_sample_rank(self):
        self.assertIsNone(_radius(range(8))["radius"])
        self.assertEqual(_radius(range(1,10)),dict(n=9,rank=9,radius=9))
        self.assertEqual(_radius(range(1,20)),dict(n=19,rank=18,radius=18))

    def test_cli_blocks_overlap_and_writes_report(self):
        from doqsh import cli
        self.rows[-1][1]=self.rows[0][1]
        self.run_case("input")
        with patch.object(sys,"argv",["doqsh","intervals",str(self.root/"input.csv"),"--output",str(self.root/"cli")]):
            with self.assertRaises(SystemExit) as exc: cli()
        self.assertEqual(exc.exception.code,2)
        self.assertTrue((self.root/"cli/report.html").is_file())
        self.assertFalse((self.root/"cli/intervals.csv").exists())

    def test_no_test_target_used_to_calibrate(self):
        a=self.run_case("a")
        self.assertEqual(a["groups"]["all"],dict(n=2,issued=2,scored=1,covered=1,coverage=1.,mean_width=20.))
        self.assertEqual(a["fit_trace"]["status"],"unverified")
        self.rows[-2][3]="100"
        b=self.run_case("b")
        self.assertEqual(a["calibration"],b["calibration"])
        self.assertEqual(b["groups"]["all"]["covered"],0)
        self.assertEqual(b["records"][0]["upper"],a["records"][0]["upper"])
        with self.assertRaises(FileExistsError): self.run_case("b")

    def test_all_overlap_combinations(self):
        for i,j in [(0,1),(0,-1),(1,-1),(1,2),(-2,-1)]:
            with self.subTest(i=i,j=j):
                old=self.rows[j][1];self.rows[j][1]=self.rows[i][1]
                name=f"dups{i}_{j}"
                r=self.run_case(name)
                self.assertEqual(r["status"],"blocked")
                self.assertFalse((self.root/name/"intervals.csv").exists())
                self.rows[j][1]=old

    def test_manifest_leaked_and_unknown(self):
        for i,ids in enumerate([["1"],["e"],["unlisted"],["t"]]):
            p=self.root/f"m{i}.json";p.write_text(json.dumps([dict(stage="scaler",fit_ids=ids)]),encoding="utf-8")
            r=self.run_case(f"fit{i}",manifest=p)
            self.assertEqual(r["status"],"computed" if i==3 else "blocked")

    def test_sparse_group_no_fallback(self):
        # Nine calibration members in near, one in far. Assign boundary exactly to near.
        def neighbors(raw,records):
            return dict(method="fixture",records=[dict(row=r["row"],tanimoto=.69 if r["row"] in (3,14) else .70) for r in records])
        with patch("doqsh.uncertainty.neighborhood",neighbors):
            r=self.run_case("sim","similarity")
        self.assertEqual(r["status"],"partial")
        self.assertEqual(r["groups"]["far"]["issued"],0)
        self.assertEqual(r["groups"]["near"]["issued"],1)
        self.assertEqual(r["groups"]["all"]["scored"],1)

    def test_invalid_structure_and_missing_calibration(self):
        self.rows[1][1]="bad!"
        with self.assertRaisesRegex(ValueError,"structure"): self.run_case("bad")
        self.rows[1][1]="C"
        for row in self.rows:
            if row[2]=="calibration":row[3]=""
        r=self.run_case("nolabel")
        self.assertEqual(len(r["excluded_calibration_rows"]),10)
        self.assertEqual(r["status"],"insufficient_calibration")

    def test_blank_weight_cell_counts_as_one(self):
        src=self.root/"blankw.csv"
        with src.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f);w.writerow(["record_id","smiles","split","y","y_pred","w"])
            for i,r in enumerate(self.rows):
                w.writerow(r+["" if i%2 else "1"])
        page=conformal_intervals(src,output=self.root/"blankw")
        r=json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["excluded_calibration_rows"],[])
        self.assertEqual(r["calibration"]["all"]["n"],10)

    def test_masked_censored_rows_do_not_calibrate(self):
        src=self.root/"masked.csv"
        with src.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f);w.writerow(["record_id","smiles","split","y","y_pred","w","relation"])
            for i,r in enumerate(self.rows):
                w.writerow(r+[0 if i==1 else 1,"<" if i==2 else "="])
        page=conformal_intervals(src,output=self.root/"masked")
        r=json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["excluded_calibration_rows"],[3,4])
        self.assertEqual(r["calibration"]["all"]["n"],8)
        self.assertEqual(r["groups"]["all"]["issued"],0)
