"""Tests for the definitions layer.

The headline case is the one that produced the defect: the same records give
44 or 45 conflicting structures depending on the pool, and both answers are
correct. The layer's job is to make that visible rather than silent.
"""

import pytest

from doqsh.definitions import (
    KEY_FULL, KEY_SKELETON, POOL_ALL, POOL_MODELLING, SPLIT_TEST, SPLIT_TRAIN,
    Definition, DefinitionMismatch, Record, compare_with_documented,
    from_rows, require_same_definition, summarize,
)


def record(key, split=None, value=None):
    return Record(key=key, split=split, value=value)


# --- the defect this module exists to prevent ------------------------------

def test_pool_changes_the_answer_and_both_answers_are_right():
    """One unflagged record is enough to change a headline count.

    Two structures conflict. One of them conflicts only because of a record
    that carries no train/test flag, so it belongs to the file but not to the
    modelling set.
    """
    records = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 90.0),
        record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TRAIN, 20.0),
        record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", None, 70.0),
    ]

    modelling = summarize(records, Definition(pool=POOL_MODELLING))
    everything = summarize(records, Definition(pool=POOL_ALL))

    assert modelling.conflicting_structures == 1
    assert modelling.conflicting_records == 2
    assert everything.conflicting_structures == 2
    assert everything.conflicting_records == 4

    # Both carry their definition, so neither can be quoted bare.
    assert "modelling set" in modelling.definition.label()
    assert "all distributed records" in everything.definition.label()


def test_comparing_across_definitions_raises():
    records = [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0)]
    a = summarize(records, Definition(pool=POOL_MODELLING))
    b = summarize(records, Definition(pool=POOL_ALL))

    with pytest.raises(DefinitionMismatch):
        require_same_definition(a, b)

    assert require_same_definition(a, a) == a.definition


def test_line_prints_number_with_its_definition():
    records = [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0)]
    counts = summarize(records, Definition(pool=POOL_MODELLING))
    line = counts.line("distinct_structures")
    assert "distinct_structures = 1" in line
    assert "modelling set" in line


# --- counting --------------------------------------------------------------

def test_identical_values_do_not_conflict():
    records = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 5.0),
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 5.0),
    ]
    counts = summarize(records)
    assert counts.conflicting_structures == 0
    assert counts.distinct_structures == 1
    assert counts.error_floor == 0.0


def test_tolerance_absorbs_a_small_difference():
    records = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 5.00),
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 5.04),
    ]
    assert summarize(records).conflicting_structures == 1
    loose = Definition(value_tolerance=0.1)
    assert summarize(records, loose).conflicting_structures == 0


def test_structures_spanning_the_split_are_counted_separately():
    records = [
        # conflicting, and split across train and test
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TEST, 90.0),
        # conflicting, but wholly inside training
        record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TRAIN, 20.0),
        record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TRAIN, 70.0),
    ]
    counts = summarize(records)
    assert counts.conflicting_structures == 2
    assert counts.structures_spanning_split == 1


def test_skeleton_key_collapses_stereoisomers():
    records = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
        record("AAAAAAAAAAAAAA-QWERTYUIOP-N", SPLIT_TEST, 90.0),
    ]
    assert summarize(records, Definition(key=KEY_FULL)).distinct_structures == 2
    assert summarize(records, Definition(key=KEY_FULL)).conflicting_structures == 0

    skeleton = Definition(key=KEY_SKELETON)
    assert summarize(records, skeleton).distinct_structures == 1
    assert summarize(records, skeleton).conflicting_structures == 1


def test_records_without_a_key_are_not_grouped():
    records = [
        record("", SPLIT_TRAIN, 10.0),
        record("", SPLIT_TRAIN, 90.0),
    ]
    counts = summarize(records)
    assert counts.records_in_pool == 2
    assert counts.distinct_structures == 0
    assert counts.conflicting_structures == 0


def test_records_supplied_counts_everything_even_outside_the_pool():
    records = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0),
        record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", None, 2.0),
    ]
    counts = summarize(records, Definition(pool=POOL_MODELLING))
    assert counts.records_supplied == 2
    assert counts.records_in_pool == 1


# --- error floor -----------------------------------------------------------

def test_error_floor_is_the_rms_residual_about_group_means():
    records = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 0.0),
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
    ]
    # mean 5, residuals -5 and +5, rms = 5
    assert summarize(records).error_floor == pytest.approx(5.0)


def test_error_floor_is_zero_when_no_structure_disagrees():
    records = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 3.0),
        record("BBBBBBBBBBBBBB-UHFFFAOYSA-N", SPLIT_TEST, 9.0),
    ]
    assert summarize(records).error_floor == 0.0


def test_error_floor_is_none_without_values():
    records = [record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, None)]
    assert summarize(records).error_floor is None


def test_error_floor_ignores_records_with_no_value():
    with_gap = [
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 0.0),
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 10.0),
        record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, None),
    ]
    assert summarize(with_gap).error_floor == pytest.approx(5.0)


# --- documented figures ----------------------------------------------------

def test_documented_figure_tracking_records_is_reported_as_such():
    records = (
        [record(f"K{i:013d}-UHFFFAOYSA-N", SPLIT_TRAIN, float(i)) for i in range(10)]
        + [record("K0000000000000-UHFFFAOYSA-N", SPLIT_TEST, 999.0)]
    )
    counts = summarize(records)
    assert counts.records_in_pool == 11
    assert counts.distinct_structures == 10

    report = compare_with_documented(counts, 11, "QMRF section 6.2")
    assert report["documented_figure_tracks"] == "records"
    assert report["gap_to_records"] == 0
    assert report["gap_to_distinct_structures"] == 1
    assert report["definition"]["pool"] == POOL_MODELLING


def test_documented_figure_tracking_structures_is_reported_as_such():
    records = (
        [record(f"K{i:013d}-UHFFFAOYSA-N", SPLIT_TRAIN, float(i)) for i in range(10)]
        + [record("K0000000000000-UHFFFAOYSA-N", SPLIT_TEST, 999.0)]
    )
    report = compare_with_documented(summarize(records), 10, "QMRF section 6.2")
    assert report["documented_figure_tracks"] == "structures"


# --- input helper ----------------------------------------------------------

def test_from_rows_maps_flags_and_blanks():
    rows = [
        {"k": "AAAAAAAAAAAAAA-UHFFFAOYSA-N", "s": "1", "v": "10.5"},
        {"k": "BBBBBBBBBBBBBB-UHFFFAOYSA-N", "s": "0", "v": "2"},
        {"k": "CCCCCCCCCCCCCC-UHFFFAOYSA-N", "s": "", "v": ""},
        {"k": "DDDDDDDDDDDDDD-UHFFFAOYSA-N", "s": "9", "v": "not a number"},
    ]
    built = from_rows(rows, "k", "s", "v")
    assert [r.split for r in built] == [SPLIT_TRAIN, SPLIT_TEST, None, None]
    assert built[0].value == 10.5
    assert built[2].value is None
    assert built[3].value is None

    counts = summarize(built, Definition(pool=POOL_MODELLING))
    assert counts.records_supplied == 4
    assert counts.records_in_pool == 2


# --- definition validity ---------------------------------------------------

@pytest.mark.parametrize("kwargs", [
    {"pool": "whatever"},
    {"key": "whatever"},
    {"value_tolerance": -1.0},
])
def test_invalid_definitions_are_refused(kwargs):
    with pytest.raises(ValueError):
        Definition(**kwargs)


def test_definition_is_frozen():
    definition = Definition()
    with pytest.raises(Exception):
        definition.pool = POOL_ALL  # type: ignore[misc]


def test_counts_serialise_with_their_definition():
    counts = summarize([record("AAAAAAAAAAAAAA-UHFFFAOYSA-N", SPLIT_TRAIN, 1.0)])
    payload = counts.as_dict()
    assert payload["definition"]["pool"] == POOL_MODELLING
    assert payload["definition"]["key"] == KEY_FULL
    assert "label" in payload["definition"]
