"""Tests for the definitions layer.

The headline case is the one that produced the defect: the same records give
44 or 45 conflicting structures depending on the pool, and both answers are
correct. The layer's job is to make that visible rather than silent.
"""

import dataclasses
import json
import unittest

from doqsh import definitions

from doqsh.definitions import (
    KEY_FULL, KEY_SKELETON, POOL_ALL, POOL_MODELLING, SPLIT_TEST, SPLIT_TRAIN,
    Definition, DefinitionMismatch, Record, compare_with_documented,
    from_rows, require_same_definition, summarize,
)


def record(key, split=None, value=None):
    return Record(key=key, split=split, value=value)


def error_floor_of(records, definition=None):
    """The error floor, asserted present, so the comparison stays typed."""
    counts = summarize(records) if definition is None else summarize(
        records, definition)
    if counts.error_floor is None:
        raise AssertionError("error_floor is None, expected a number")
    return counts.error_floor


class DefectTests(unittest.TestCase):
    """The defect this module exists to prevent."""

    def test_pool_changes_the_answer_and_both_answers_are_right(self):
        """One unflagged record is enough to change a headline count.

        Two structures conflict. One of them conflicts only because of a record
        that carries no train/test flag, so it belongs to the file but not to
        the modelling set.
        """
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 90.0),
            record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TRAIN, 20.0),
            record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", None, 70.0),
        ]

        modelling = summarize(records, Definition(pool=POOL_MODELLING))
        everything = summarize(records, Definition(pool=POOL_ALL))

        self.assertEqual(modelling.conflicting_structures, 1)
        self.assertEqual(modelling.conflicting_records, 2)
        self.assertEqual(everything.conflicting_structures, 2)
        self.assertEqual(everything.conflicting_records, 4)

        # Both carry their definition, so neither can be quoted bare.
        self.assertIn("modelling set", modelling.definition.label())
        self.assertIn("all distributed records", everything.definition.label())

    def test_comparing_across_definitions_raises(self):
        records = [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0)]
        a = summarize(records, Definition(pool=POOL_MODELLING))
        b = summarize(records, Definition(pool=POOL_ALL))

        with self.assertRaises(DefinitionMismatch):
            require_same_definition(a, b)

        self.assertEqual(require_same_definition(a, a), a.definition)

    def test_line_prints_number_with_its_definition(self):
        records = [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0)]
        counts = summarize(records, Definition(pool=POOL_MODELLING))
        line = counts.line("distinct_structures")
        self.assertIn("distinct_structures = 1", line)
        self.assertIn("modelling set", line)


class CountingTests(unittest.TestCase):

    def test_identical_values_do_not_conflict(self):
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 5.0),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 5.0),
        ]
        counts = summarize(records)
        self.assertEqual(counts.conflicting_structures, 0)
        self.assertEqual(counts.distinct_structures, 1)
        self.assertEqual(counts.error_floor, 0.0)

    def test_tolerance_absorbs_a_small_difference(self):
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 5.00),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 5.04),
        ]
        self.assertEqual(summarize(records).conflicting_structures, 1)
        loose = Definition(value_tolerance=0.1)
        self.assertEqual(summarize(records, loose).conflicting_structures, 0)

    def test_structures_spanning_the_split_are_counted_separately(self):
        records = [
            # conflicting, and split across train and test
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 90.0),
            # conflicting, but wholly inside training
            record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TRAIN, 20.0),
            record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TRAIN, 70.0),
        ]
        counts = summarize(records)
        self.assertEqual(counts.conflicting_structures, 2)
        self.assertEqual(counts.conflicting_structures_spanning_split, 1)

    def test_skeleton_key_collapses_stereoisomers(self):
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
            record("AAAAAAAAAAAAAA-QWERTYUIOP-N", SPLIT_TEST, 90.0),
        ]
        full = Definition(key=KEY_FULL)
        self.assertEqual(summarize(records, full).distinct_structures, 2)
        self.assertEqual(summarize(records, full).conflicting_structures, 0)

        skeleton = Definition(key=KEY_SKELETON)
        self.assertEqual(summarize(records, skeleton).distinct_structures, 1)
        self.assertEqual(summarize(records, skeleton).conflicting_structures, 1)

    def test_records_without_a_key_are_not_grouped(self):
        records = [
            record("", SPLIT_TRAIN, 10.0),
            record("", SPLIT_TRAIN, 90.0),
        ]
        counts = summarize(records)
        self.assertEqual(counts.records_in_pool, 2)
        self.assertEqual(counts.distinct_structures, 0)
        self.assertEqual(counts.conflicting_structures, 0)

    def test_records_supplied_counts_everything_even_outside_the_pool(self):
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0),
            record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", None, 2.0),
        ]
        counts = summarize(records, Definition(pool=POOL_MODELLING))
        self.assertEqual(counts.records_supplied, 2)
        self.assertEqual(counts.records_in_pool, 1)


class ErrorFloorTests(unittest.TestCase):

    def test_error_floor_is_the_rms_residual_about_group_means(self):
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 0.0),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
        ]
        # Two measurements 10 apart: the sample standard deviation is
        # 10/sqrt(2) = 7.0711. Dividing the squared residuals by the record
        # count instead of the degrees of freedom gave 5.0, understating the
        # measurement noise by 29%.
        self.assertAlmostEqual(error_floor_of(records), 10 / 2 ** 0.5)

    def test_error_floor_is_unknown_when_nothing_was_measured_twice(self):
        """Two structures measured once each say nothing about measurement noise.

        This returned 0.0, which reads as "the measurements are exact" — the
        strongest claim the number can make, from no evidence at all. None says
        there is nothing to report, and error_floor_structures says why.
        """
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 3.0),
            record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TEST, 9.0),
        ]
        counts = summarize(records)
        self.assertIsNone(counts.error_floor)
        self.assertEqual(counts.error_floor_structures, 0)
        self.assertEqual(counts.error_floor_records, 0)

    def test_the_floor_says_how_much_it_rests_on(self):
        records = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 0.0),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
            record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TEST, 9.0),
        ]
        counts = summarize(records)
        self.assertEqual(counts.error_floor_structures, 1)
        self.assertEqual(counts.error_floor_records, 2)
        self.assertIn("error_floor_structures", counts.as_dict())

    def test_a_structure_measured_once_does_not_dilute_the_floor(self):
        """The old denominator counted records that carry no information.

        A singleton contributes 0 to the squared residuals and 1 to the record
        count, so adding singletons drove the floor towards zero: on a set where
        they outnumbered replicate pairs 20 to 1 the floor came out 78% below
        the noise actually in the data.
        """
        pair = [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 0.0),
                record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0)]
        alone = [record(f"{chr(66 + i) * 14}-UHFFFAOYSA-N", SPLIT_TEST, float(i))
                 for i in range(20)]
        self.assertAlmostEqual(summarize(pair).error_floor,
                               summarize(pair + alone).error_floor)

    def test_error_floor_is_none_without_values(self):
        records = [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, None)]
        self.assertIsNone(summarize(records).error_floor)

    def test_error_floor_ignores_records_with_no_value(self):
        with_gap = [
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 0.0),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
            record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, None),
        ]
        # The record with no value is not a third measurement: the floor is the
        # one from the two numbers, 10/sqrt(2), not a number diluted by it.
        self.assertAlmostEqual(error_floor_of(with_gap), 10 / 2 ** 0.5)
        self.assertEqual(summarize(with_gap).error_floor_records, 2)


class DocumentedFigureTests(unittest.TestCase):

    @staticmethod
    def _records():
        return (
            [record(f"K{i:013d}-UHFFFAOYSA-N", SPLIT_TRAIN, float(i))
             for i in range(10)]
            + [record("K0000000000000-UHFFFAOYSA-N", SPLIT_TEST, 999.0)]
        )

    def test_documented_figure_tracking_records_is_reported_as_such(self):
        counts = summarize(self._records())
        self.assertEqual(counts.records_in_pool, 11)
        self.assertEqual(counts.distinct_structures, 10)

        report = compare_with_documented(counts, 11, "QMRF section 6.2")
        self.assertEqual(report["documented_figure_tracks"], "records")
        self.assertEqual(report["gap_to_records"], 0)
        self.assertEqual(report["gap_to_distinct_structures"], 1)
        self.assertEqual(report["definition"]["pool"], POOL_MODELLING)

    def test_documented_figure_tracking_structures_is_reported_as_such(self):
        report = compare_with_documented(
            summarize(self._records()), 10, "QMRF section 6.2")
        self.assertEqual(report["documented_figure_tracks"], "structures")


class InputHelperTests(unittest.TestCase):

    def test_from_rows_maps_flags_and_blanks(self):
        rows = [
            {"k": "AAAAAAAAAAAAAA-UHFFFAOYSA-N", "s": "1", "v": "10.5"},
            {"k": "BBBBBBBBBBBBBB-UHFFFAOYSA-N", "s": "0", "v": "2"},
            {"k": "CCCCCCCCCCCCCC-UHFFFAOYSA-N", "s": "", "v": ""},
            {"k": "DDDDDDDDDDDDDD-UHFFFAOYSA-N", "s": "9", "v": "not a number"},
        ]
        built = from_rows(rows, "k", "s", "v")
        self.assertEqual([r.split for r in built],
                         [SPLIT_TRAIN, SPLIT_TEST, None, None])
        self.assertEqual(built[0].value, 10.5)
        self.assertIsNone(built[2].value)
        self.assertIsNone(built[3].value)

        counts = summarize(built, Definition(pool=POOL_MODELLING))
        self.assertEqual(counts.records_supplied, 4)
        self.assertEqual(counts.records_in_pool, 2)


class DefinitionValidityTests(unittest.TestCase):

    def test_invalid_definitions_are_refused(self):
        cases = (
            ("pool", lambda: Definition(pool="whatever")),
            ("key", lambda: Definition(key="whatever")),
            ("value_tolerance", lambda: Definition(value_tolerance=-1.0)),
        )
        for field, build in cases:
            with self.subTest(field=field):
                with self.assertRaises(ValueError):
                    build()

    def test_definition_is_frozen(self):
        definition = Definition()
        # FrozenInstanceError, not Exception: a blind assertion would also pass if
        # the assignment failed for some unrelated reason, which proves nothing
        # about the dataclass being frozen.
        with self.assertRaises(dataclasses.FrozenInstanceError):
            definition.pool = POOL_ALL  # type: ignore[misc]

    def test_counts_serialise_with_their_definition(self):
        counts = summarize(
            [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0)])
        payload = counts.as_dict()
        self.assertEqual(payload["definition"]["pool"], POOL_MODELLING)
        self.assertEqual(payload["definition"]["key"], KEY_FULL)
        self.assertIn("label", payload["definition"])




class CensoredRecordTests(unittest.TestCase):
    """A bound is not a missing value.

    Published collections report "<0.5" routinely. float("<0.5") fails, so such
    a record used to arrive with value None and was counted as missing, which
    conflates "the source gave no number" with "the source gave a bound". A
    bound and a number are also not comparable by value_tolerance, so a censored
    record is counted on its own and is read neither as agreement nor as a
    conflict.
    """

    @staticmethod
    def _rows():
        return [dict(key="AAAAAAAAAAAAAA-AAAAAAAAAA-A", flag="1", value="0.3", rel=""),
                dict(key="AAAAAAAAAAAAAA-AAAAAAAAAA-A", flag="1", value="<0.5", rel="<"),
                dict(key="BBBBBBBBBBBBBB-BBBBBBBBBB-B", flag="1", value="1.0", rel=""),
                dict(key="CCCCCCCCCCCCCC-CCCCCCCCCC-C", flag="1", value="", rel="")]

    def test_a_declared_bound_is_recorded(self):
        records = definitions.from_rows(self._rows(), "key", "flag", "value",
                                        relation_field="rel")
        self.assertEqual([r.relation for r in records], [None, "<", None, None])
        self.assertEqual([r.censored for r in records], [False, True, False, False])
        # The bound itself is not a number, so no value is invented for it.
        self.assertIsNone(records[1].value)

    def test_without_the_column_nothing_is_guessed(self):
        records = definitions.from_rows(self._rows(), "key", "flag", "value")
        self.assertEqual([r.relation for r in records], [None]*4)
        self.assertEqual([r.censored for r in records], [False]*4)

    def test_other_content_in_the_column_is_not_read_as_a_relation(self):
        rows = [dict(key="AAAAAAAAAAAAAA-AAAAAAAAAA-A", flag="1", value="0.3", rel="approx")]
        self.assertIsNone(definitions.from_rows(rows, "key", "flag", "value",
                                                relation_field="rel")[0].relation)

    def test_censored_records_are_counted_and_not_compared(self):
        records = definitions.from_rows(self._rows(), "key", "flag", "value",
                                        relation_field="rel")
        counts = definitions.summarize(records)
        self.assertEqual(counts.censored_records, 1)
        # The bound carries no value, so structure A has one comparable number
        # and raises no conflict.
        self.assertEqual(counts.conflicting_structures, 0)
        self.assertEqual(counts.conflicting_records, 0)


class GuardTests(unittest.TestCase):
    """The guards this module exists for.

    Its stated purpose is that no number travels without the definition behind
    it. Five ways round that were open: a non-finite tolerance, a non-finite
    measured value, a count whose name said more than it counted, a silent
    all-zero result from a mismatched split encoding, and two public functions
    missing from __all__.
    """

    KEY_A = "AAAAAAAAAAAAAA-AAAAAAAAAA-A"
    KEY_B = "BBBBBBBBBBBBBB-BBBBBBBBBB-B"

    def test_a_non_finite_tolerance_is_refused(self):
        for bad in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(value=bad):
                with self.assertRaises(ValueError):
                    Definition(value_tolerance=bad)

    def test_a_non_finite_measurement_is_treated_as_absent(self):
        for text in ("nan", "inf", "-inf", "NaN"):
            with self.subTest(text=text):
                rows = [dict(k=self.KEY_A, f="1", v="1.0"), dict(k=self.KEY_A, f="1", v=text)]
                records = definitions.from_rows(rows, "k", "f", "v")
                self.assertIsNone(records[1].value)
                counts = definitions.summarize(records)
                # One comparable number is left, so there is no conflict — and no
                # replicate either, so the floor is unknown rather than zero.
                self.assertEqual(counts.conflicting_structures, 0)
                self.assertIsNone(counts.error_floor)
                self.assertEqual(counts.error_floor_records, 0)
                self.assertNotIn("NaN", json.dumps(counts.as_dict(), allow_nan=False))

    def test_the_split_overlap_count_covers_agreeing_structures_too(self):
        # One structure on both sides with the same value: no conflict, but it
        # is present in both splits, which is what an overlap figure reports.
        rows = [dict(k=self.KEY_A, f="1", v="1.0"), dict(k=self.KEY_A, f="0", v="1.0"),
                dict(k=self.KEY_B, f="1", v="1.0"), dict(k=self.KEY_B, f="0", v="9.0")]
        counts = definitions.summarize(definitions.from_rows(rows, "k", "f", "v"))
        self.assertEqual(counts.structures_in_both_splits, 2)
        self.assertEqual(counts.conflicting_structures_spanning_split, 1)
        self.assertIn("structures_in_both_splits", counts.as_dict())

    def test_a_split_encoding_that_matches_nothing_is_refused(self):
        # This project's own files spell the split with words; the helper's
        # defaults are the 1/0 flags a distributed dataset commonly uses. A
        # complete mismatch used to return all-zero counts in silence.
        rows = [dict(k=self.KEY_A, f="train", v="1.0"), dict(k=self.KEY_B, f="test", v="2.0")]
        with self.assertRaises(ValueError) as caught:
            definitions.from_rows(rows, "k", "f", "v")
        self.assertIn("train", str(caught.exception))
        # With the right values it reads the same file without complaint.
        counts = definitions.summarize(definitions.from_rows(
            rows, "k", "f", "v", train_value="train", test_value="test"))
        self.assertEqual(counts.records_in_pool, 2)

    def test_an_empty_file_is_not_refused(self):
        self.assertEqual(definitions.from_rows([], "k", "f", "v"), [])

    def test_every_public_name_is_exported(self):
        public = {n for n in dir(definitions)
                  if not n.startswith("_") and n not in ("annotations", "math", "field",
                                                         "dataclass", "defaultdict",
                                                         "Iterable", "Sequence")}
        missing = sorted(n for n in ("compare_with_documented", "from_rows", "summarize",
                                     "require_same_definition") if n not in definitions.__all__)
        self.assertEqual(missing, [], "a documented, tested function is not exported")
        self.assertTrue(set(definitions.__all__) <= public)




class ReplicateDepthTests(unittest.TestCase):
    """The conflicting-structure count depends on how often things were measured.

    max - min is the right test for the claim being made — two records of this
    structure disagree by more than the tolerance — but the range grows with the
    number of draws, so the count is not comparable between datasets of
    different replicate depth. Measured on identical noise (sd 1.0, tolerance
    2.0): flagged 16% of the time at two replicates, 61% at five, always at
    fifty. The depth is reported rather than the statistic changed, because
    changing it would make the number mean something other than what it says.
    """

    @staticmethod
    def _group(key, values):
        return [record(key, SPLIT_TRAIN, v) for v in values]

    def test_the_depth_of_every_replicated_structure_is_reported(self):
        records = (self._group("AAAAAAAAAAAAAA-UHFFFAOYSA-N", [1.0, 1.1])
                   + self._group("BBBBBBBBBBBBBB-UHFFFAOYSA-N", [2.0, 2.1])
                   + self._group("CCCCCCCCCCCCCC-UHFFFAOYSA-N", [3.0, 3.1, 3.2])
                   + self._group("DDDDDDDDDDDDDD-UHFFFAOYSA-N", [4.0]))
        counts = summarize(records)
        self.assertEqual(counts.replicate_depth, ((2, 2), (3, 1)))
        self.assertEqual(counts.as_dict()["replicate_depth"], {"2": 2, "3": 1})

    def test_a_structure_measured_once_has_no_depth_entry(self):
        counts = summarize(self._group("AAAAAAAAAAAAAA-UHFFFAOYSA-N", [1.0]))
        self.assertEqual(counts.replicate_depth, ())

    def test_more_measurements_of_the_same_noise_reach_the_tolerance(self):
        """Pins the dependence the field exists to expose, rather than hiding it."""
        tight = Definition(value_tolerance=1.5)
        few = summarize(self._group("AAAAAAAAAAAAAA-UHFFFAOYSA-N", [0.0, 1.0]), tight)
        many = summarize(self._group("AAAAAAAAAAAAAA-UHFFFAOYSA-N",
                                     [0.0, 0.5, 1.0, 1.5, 2.0]), tight)
        self.assertEqual(few.conflicting_structures, 0)
        self.assertEqual(many.conflicting_structures, 1)
        self.assertEqual(few.replicate_depth, ((2, 1),))
        self.assertEqual(many.replicate_depth, ((5, 1),))


if __name__ == "__main__":
    unittest.main()
