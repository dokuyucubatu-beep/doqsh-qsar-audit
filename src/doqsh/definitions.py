"""Single source of truth for the definitional choices behind every reported number.

Why this module exists
----------------------
During the OPERA melting-point audit (2026-12-25) three numbers disagreed between
our own documents:

    conflicting structures   44  vs  45
    distinct structures      8590 vs "approximately 8592"
    error floor              8.32 vs 8.59 degrees C

None of them was a computation bug. Each was computed over a different pool of
records, and the pool was never stated. One figure was additionally derived by
arithmetic instead of being counted.

That is the same class of defect this tool reports in the data it audits: a
documented number that the data does not support. An audit tool cannot credibly
raise it in someone else's work while committing it in its own.

So: a number is meaningless without the definition that produced it. This module
makes the definition an explicit, frozen value, carries it inside every result,
and refuses to compare results computed under different definitions.

Usage
-----
    from doqsh.definitions import Definition, Record, summarize, POOL_MODELLING

    counts = summarize(records, Definition(pool=POOL_MODELLING))
    print(counts.conflicting_structures, counts.definition.label())

Every number a report prints should come from a Counts object, and every Counts
object should be serialised with its definition attached (``as_dict``).
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Iterable, Sequence

__all__ = [
    "POOL_MODELLING", "POOL_ALL", "KEY_FULL", "KEY_SKELETON",
    "SPLIT_TRAIN", "SPLIT_TEST",
    "Definition", "Record", "Counts",
    "summarize", "require_same_definition", "DefinitionMismatch",
    "compare_with_documented", "from_rows", "RELATIONS",
]

# --- pools -----------------------------------------------------------------
# Which distributed records a number is computed over.

#: Only records carrying a train/test flag, i.e. the set the model was built and
#: evaluated on. Use this whenever a number is compared with something the model
#: documentation states, because documentation describes the modelling set.
POOL_MODELLING = "modelling"

#: Every record in the distributed file, flagged or not. Use this to describe the
#: file as shipped. Never compare it with a documented modelling-set figure.
POOL_ALL = "all"

# --- structure keys --------------------------------------------------------

#: Full InChIKey. Two records match only if they are the same structure including
#: stereochemistry and isotopes.
KEY_FULL = "full"

#: First InChIKey block only (the connectivity layer). Stereoisomers, tautomers
#: recorded as such, and isotopologues collapse together.
KEY_SKELETON = "skeleton"

SPLIT_TRAIN = "train"
SPLIT_TEST = "test"


class DefinitionMismatch(ValueError):
    """Raised when numbers computed under different definitions are combined."""


@dataclass(frozen=True)
class Definition:
    """The definitional choices behind a set of numbers.

    Frozen on purpose: a Counts object must never be able to outlive, or drift
    from, the definition that produced it.

    Args:
        pool: POOL_MODELLING or POOL_ALL.
        key: KEY_FULL or KEY_SKELETON.
        value_tolerance: two measured values count as the same when they differ
            by at most this much. 0.0 means exact equality. Use it only when the
            source documents a measurement precision; do not tune it to make a
            finding go away.
    """

    pool: str = POOL_MODELLING
    key: str = KEY_FULL
    value_tolerance: float = 0.0

    def __post_init__(self) -> None:
        if self.pool not in (POOL_MODELLING, POOL_ALL):
            raise ValueError(f"unknown pool: {self.pool!r}")
        if self.key not in (KEY_FULL, KEY_SKELETON):
            raise ValueError(f"unknown key: {self.key!r}")
        if not math.isfinite(self.value_tolerance):
            # A nan tolerance makes `spread > tolerance` false for every group,
            # so conflicting_structures reads 0 whatever the data says, and an
            # inf tolerance accepts any spread. Either way the module would
            # report a number the data does not support, which is what it exists
            # to prevent; and as_dict() could not be serialised with
            # allow_nan=False, which the rest of the package uses.
            raise ValueError("value_tolerance must be a finite number")
        if self.value_tolerance < 0:
            raise ValueError("value_tolerance must not be negative")

    def label(self) -> str:
        """A short phrase to print next to any number computed under this."""
        pool = ("modelling set" if self.pool == POOL_MODELLING
                else "all distributed records")
        key = "full InChIKey" if self.key == KEY_FULL else "connectivity skeleton"
        out = f"{pool}, {key}"
        if self.value_tolerance:
            out += f", values equal within {self.value_tolerance:g}"
        return out

    def as_dict(self) -> dict:
        return {"pool": self.pool, "key": self.key,
                "value_tolerance": self.value_tolerance, "label": self.label()}


@dataclass(frozen=True)
class Record:
    """One distributed record, reduced to what any of these numbers depends on.

    Args:
        key: the supplied QSAR-ready InChIKey, or empty when absent.
        split: SPLIT_TRAIN, SPLIT_TEST, or None when the record carries no flag.
        value: the measured value, or None when absent or censored.
        relation: "<" or ">" when the source reports a bound rather than a
            value, otherwise None. A bound and a number are not comparable by
            `value_tolerance`, so a censored record is counted on its own and
            is never read as agreement or as a conflict. Without this field a
            censored record was indistinguishable from one with no value at all.
    """

    key: str
    split: str | None = None
    value: float | None = None
    relation: str | None = None

    @property
    def censored(self) -> bool:
        """True when the source reports a bound rather than a value."""
        return self.relation in ("<", ">")

    def structure(self, definition: Definition) -> str:
        if definition.key == KEY_SKELETON:
            return self.key.split("-")[0]
        return self.key


@dataclass(frozen=True)
class Counts:
    """Numbers, inseparable from the definition that produced them."""

    definition: Definition
    records_supplied: int
    records_in_pool: int
    distinct_structures: int
    conflicting_structures: int
    conflicting_records: int
    conflicting_structures_spanning_split: int
    error_floor: float | None
    structures_in_both_splits: int = 0
    censored_records: int = 0
    #: How much the floor rests on. A floor from three replicate pairs is not
    #: the same claim as one from four hundred, and the number alone hides which.
    error_floor_structures: int = 0
    error_floor_records: int = 0
    #: (replicates, structures measured that many times), ascending. Without it
    #: a conflicting-structure count cannot be compared between two datasets,
    #: since max - min grows with the number of measurements.
    replicate_depth: tuple[tuple[int, int], ...] = ()
    conflicting_keys: tuple[str, ...] = field(default=(), repr=False)

    def as_dict(self) -> dict:
        return {
            "definition": self.definition.as_dict(),
            "records_supplied": self.records_supplied,
            "records_in_pool": self.records_in_pool,
            "distinct_structures": self.distinct_structures,
            "conflicting_structures": self.conflicting_structures,
            "conflicting_records": self.conflicting_records,
            "conflicting_structures_spanning_split": self.conflicting_structures_spanning_split,
            "structures_in_both_splits": self.structures_in_both_splits,
            "error_floor": self.error_floor,
            "error_floor_structures": self.error_floor_structures,
            "error_floor_records": self.error_floor_records,
            "replicate_depth": {str(n): count for n, count in self.replicate_depth},
        }

    def line(self, name: str) -> str:
        """One line fit to paste into a report, number and definition together."""
        value = getattr(self, name)
        shown = f"{value:.2f}" if isinstance(value, float) else value
        return f"{name} = {shown}  [{self.definition.label()}]"


def _in_pool(record: Record, definition: Definition) -> bool:
    if definition.pool == POOL_ALL:
        return True
    return record.split in (SPLIT_TRAIN, SPLIT_TEST)


def summarize(records: Iterable[Record], definition: Definition | None = None) -> Counts:
    """Compute every structure-level count under one explicit definition.

    A structure is *conflicting* when two or more records in the pool share its
    key and carry measured values that are not all equal within the tolerance.

    The *error floor* is the root mean squared residual about the per-structure
    means, over the pool. Any model whose only input is the standardized
    structure assigns one value per structure; among such functions the group
    mean minimises squared error, so this is a lower bound on the error of any
    such model, whatever the algorithm. It is not a prediction of how a
    particular model performs, and it does not become one by being small.

    Args:
        records: the distributed records.
        definition: the choices to compute under; defaults to the modelling set
            and full InChIKey.

    Returns:
        Counts, carrying the definition.
    """
    definition = definition or Definition()
    records = list(records)
    pool = [r for r in records if _in_pool(r, definition)]

    groups: dict[str, list[Record]] = defaultdict(list)
    for record in pool:
        structure = record.structure(definition)
        if structure:
            groups[structure].append(record)

    conflicting: list[str] = []
    conflicting_records = 0
    spanning = 0
    in_both = 0
    residual_sum = 0.0
    residual_df = 0
    depth: dict[int, int] = {}
    replicated_structures = 0
    replicated_records = 0

    for structure, members in groups.items():
        # Counted for every structure, not only the conflicting ones: a
        # structure measured identically on both sides of the split is still
        # present on both sides, and that is what a reader of a train/test
        # overlap figure is asking about.
        if len({m.split for m in members if m.split in (SPLIT_TRAIN, SPLIT_TEST)}) > 1:
            in_both += 1
        valued = [m for m in members if m.value is not None]
        values = [m.value for m in valued if m.value is not None]
        # Only a structure measured more than once says anything about
        # measurement noise, and each group spends one degree of freedom on its
        # own mean. Summing over every group and dividing by the record count
        # understated the floor badly: with two replicates throughout by 25%,
        # and by 78% on a set where singletons outnumber replicates 20 to 1,
        # because a structure measured once contributes 0 to the numerator and
        # 1 to the denominator while carrying no information at all.
        if len(values) > 1:
            mean = sum(values) / len(values)
            residual_sum += sum((v - mean) ** 2 for v in values)
            residual_df += len(values) - 1
            replicated_structures += 1
            replicated_records += len(values)

        if len(values) > 1:
            depth[len(values)] = depth.get(len(values), 0) + 1
            # max - min, deliberately. The claim is that two records of this
            # structure disagree by more than the tolerance, which is true
            # whatever the replicate count — but the count of such structures is
            # not comparable between datasets of different replicate depth,
            # because the range grows with the number of draws. Measured on
            # identical noise (sd 1.0, tolerance 2.0): a structure measured
            # twice is flagged 16% of the time, five times 61%, fifty times
            # always. replicate_depth is reported so that dependence is visible
            # instead of hidden inside one number.
            spread = max(values) - min(values)
            if spread > definition.value_tolerance:
                conflicting.append(structure)
                conflicting_records += len(valued)
                splits = {m.split for m in members
                          if m.split in (SPLIT_TRAIN, SPLIT_TEST)}
                if len(splits) > 1:
                    spanning += 1

    # None, not 0.0, when nothing was measured twice: a set with no replicates
    # supports no statement about its measurement noise, and a floor of zero
    # would read as one.
    floor = math.sqrt(residual_sum / residual_df) if residual_df else None

    return Counts(
        definition=definition,
        records_supplied=len(records),
        records_in_pool=len(pool),
        distinct_structures=len(groups),
        conflicting_structures=len(conflicting),
        conflicting_records=conflicting_records,
        conflicting_structures_spanning_split=spanning,
        structures_in_both_splits=in_both,
        error_floor=floor,
        error_floor_structures=replicated_structures,
        error_floor_records=replicated_records,
        replicate_depth=tuple(sorted(depth.items())),
        # Counted, never compared: a bound and a number cannot be read as
        # agreement or as a conflict by value_tolerance, so these records are
        # reported rather than folded into either number.
        censored_records=sum(1 for r in pool if r.censored),
        conflicting_keys=tuple(sorted(conflicting)),
    )


def require_same_definition(*counts: Counts) -> Definition:
    """Guard against the mistake this module exists to prevent.

    Call it before putting two numbers in the same sentence, table or ratio.

    Raises:
        DefinitionMismatch: if the counts were not computed alike.
    """
    if not counts:
        raise ValueError("nothing to compare")
    first = counts[0].definition
    for other in counts[1:]:
        if other.definition != first:
            raise DefinitionMismatch(
                "these numbers were computed under different definitions and "
                f"must not be compared: {first.label()!r} vs "
                f"{other.definition.label()!r}")
    return first


def compare_with_documented(counts: Counts, documented: int,
                            documented_source: str) -> dict:
    """Place a documented figure against what the data actually contains.

    The documented figure of a curated dataset is usually a count of *chemicals*
    after deduplication. Reporting it against the record count and against the
    distinct-structure count, side by side, is what shows which one it tracks —
    and that comparison is only meaningful inside one pool, which is why it
    lives here rather than in a report writer.

    Args:
        counts: the data side, under its definition.
        documented: the figure the source states.
        documented_source: where it is stated, precisely enough to re-check.

    Returns:
        A dict with both gaps and which of the two the documented figure is
        nearer to.
    """
    to_records = documented - counts.records_in_pool
    to_structures = documented - counts.distinct_structures
    nearer = ("records" if abs(to_records) <= abs(to_structures) else "structures")
    return {
        "documented": documented,
        "documented_source": documented_source,
        "records_in_pool": counts.records_in_pool,
        "distinct_structures": counts.distinct_structures,
        "gap_to_records": to_records,
        "gap_to_distinct_structures": to_structures,
        "documented_figure_tracks": nearer,
        "definition": counts.definition.as_dict(),
    }


RELATIONS = ("<", ">")


def from_rows(rows: Sequence[dict], key_field: str, split_field: str,
              value_field: str, train_value: str = "1",
              test_value: str = "0", relation_field: str | None = None) -> list[Record]:
    """Build Records from raw parsed rows, so callers do not each invent this.

    Anything that is neither train_value nor test_value becomes an unflagged
    record, which POOL_MODELLING then excludes.

    relation_field names the column holding "<" or ">" where the source reports
    a bound. Published collections carry such rows routinely, and parsing "<0.5"
    as a number fails, so without this the record arrived with no value and was
    counted as missing. Any other content in that column is left as None: this
    reads a declared relation, it does not guess one.

    train_value and test_value default to "1" and "0" because this layer
    describes a dataset someone else distributed, which commonly flags the split
    that way. This project's own audit input spells the split `train`, `test`
    and `external` instead, so a caller reading one of those files must pass
    those words. Raises ValueError when rows were supplied and not one of them
    matched either value: an all-zero result would otherwise be indistinguishable
    from a file with no flagged records at all.
    """
    out = []
    for row in rows:
        raw_split = str(row.get(split_field, "") or "").strip()
        split = (SPLIT_TRAIN if raw_split == train_value
                 else SPLIT_TEST if raw_split == test_value else None)
        raw_value = row.get(value_field)
        try:
            value = float(raw_value) if raw_value not in (None, "") else None
        except (TypeError, ValueError):
            value = None
        # float() accepts "nan", "inf" and "-inf". Such a value is not None, so
        # it would enter the group statistics: max - min is nan, `spread >
        # tolerance` is false, and the structure is silently never reported as
        # conflicting, while error_floor becomes nan for the whole set. Treat it
        # as absent, the same as any other content float() cannot use.
        if value is not None and not math.isfinite(value):
            value = None
        relation = None
        if relation_field is not None:
            text = str(row.get(relation_field, "") or "").strip()
            relation = text if text in RELATIONS else None
        out.append(Record(key=str(row.get(key_field, "") or "").strip(),
                          split=split, value=value, relation=relation))
    if rows and not any(r.split is not None for r in out):
        seen = sorted({str(row.get(split_field, "") or "").strip() for row in rows})
        raise ValueError(
            f"No row's {split_field!r} column matched {train_value!r} or {test_value!r}. "
            f"The column holds {seen[:5]!r}. Pass the values this file uses; "
            "this project's own audit input spells them 'train' and 'test'.")
    return out
