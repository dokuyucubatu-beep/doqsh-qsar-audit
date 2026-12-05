import csv
import tempfile
import unittest
from pathlib import Path
from doqsh.targets import compare,write_csv

class ReferenceTests(unittest.TestCase):
    def check(self,rows,refs,unit="kcal/mol",tol=1e-6):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"source.csv"
            with p.open("w",newline="",encoding="utf-8") as f:
                w=csv.writer(f);w.writerow(["compound_id","smiles","y","unit"]);w.writerows(refs)
            rr=[dict(compound_id=i,smiles=s,y=y,split="test") for i,s,y in rows]
            return compare(rr,p,unit,tol)["records"]
    def test_signed_conversion_both_directions(self):
        for unit,src,val,ref in [("kcal/mol","kJ/mol",-2,-8.368),("kJ/mol","kcal/mol",-8.368,-2)]:
            self.assertEqual(self.check([("1","OCC",val)],[("1","CCO",ref,src)],unit)[0]["status"],"match")
    def test_alternative_unit_is_only_a_hint(self):
        r=self.check([("a","C",-8.368),("b","O",15)],[("a","C",-2,"kcal/mol"),("b","O",1,"kcal/mol")])
        self.assertEqual([x["status"] for x in r],["value_mismatch"]*2)
        self.assertEqual(r[0]["hint"],"numeric_value_consistent_with_kJ/mol")
        self.assertIsNone(r[1]["hint"])
    def test_missing_and_duplicates(self):
        r=self.check([("a","C",1),("b","C",1)],[("a","C",1,"kcal/mol")]*2)
        self.assertEqual([x["status"] for x in r],["ambiguous_reference","reference_missing"])
    def test_structure_and_unit_guard(self):
        for s,v,u,status in [("O",1,"kcal/mol","structure_mismatch"),("C",1,"nM","unsupported_unit"),("C","nan","kcal/mol","unusable_measurement")]:
            self.assertEqual(self.check([("a","C",1)],[("a",s,v,u)])[0]["status"],status)
    def test_tolerance(self):
        self.assertEqual(self.check([("a","C",1.0001)],[("a","C",1,"kcal/mol")],tol=.001)[0]["status"],"match")
    def test_no_arbitrary_conversion(self):
        with self.assertRaises(ValueError):
            self.check([("a","C",1)],[("a","C",1,"kcal/mol")],"mg")
