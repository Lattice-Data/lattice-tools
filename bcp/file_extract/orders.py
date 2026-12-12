"""Re-sequencing orders: parse them, find each file's GroupID, and route files.

An order is sometimes sequenced again under a new CRO order. ``fastq``, ``cram``
and ``h5`` can take those re-sequencing orders beside the main one, and each
re-sequenced file is routed by its GroupID, the first folder below its order:

- a GroupID the main order also has: the file joins the main order's outputs,
  next to the main order's own files, never replacing them;
- a GroupID new to the main order: the file goes into an output set of its own,
  named after the re-sequencing order it came from.

Routing by GroupID is only sound in the 10x layout, where that first folder
really is the GroupID::

    {order}/{GroupID}/raw/{file}              (fastq, cram)
    {order}/{GroupID}/processed/...           (h5)

Scale and sci deliveries put an experiment id there and the GroupID only in the
filename (``{order}/{experiment_id}/raw/{RunID}/{file}``), so every file is
checked against the layout and any other shape is refused rather than routed by
the wrong folder.

Pure by design: nothing in this module talks to S3.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from datetime import datetime, timezone
from typing import Callable, Iterable, Mapping, Sequence

from .constants import PIPELINE_CELLRANGER, PIPELINE_LABELS, PIPELINE_STARSOLO
from .models import ListedObject
from .s3_utils import parse_s3_uri, s3_uri_for

# Folder names that can sit right below an order but are never a GroupID. Seeing
# one means the prefix given was not the order folder itself.
STRUCTURAL_FOLDERS = frozenset({"raw", "processed", "per_sample_outs"})

# A GroupID folder holds at least one of these; any other top-level folder
# (run reports, QC) is not a GroupID.
GROUP_DATA_FOLDERS = frozenset({"raw", "processed"})

# How many offending paths an error names before summarising the rest.
MAX_REPORTED_PATHS = 5


class OrderError(ValueError):
    """Raised when the orders given cannot be routed safely."""


@dataclass(frozen=True)
class OrderPrefix:
    """One S3 order folder and the CRO order identifier its rows report."""

    bucket: str
    prefix: str
    cro_order: str
    is_primary: bool = False

    @property
    def uri(self) -> str:
        return f"s3://{self.bucket}/{self.prefix}"

    @property
    def role(self) -> str:
        return "main" if self.is_primary else "re-sequencing"


def order_id_from_prefix(prefix: str) -> str:
    """The order identifier: the last folder of the prefix."""
    return prefix.rstrip("/").rsplit("/", 1)[-1]


def split_order_values(values: Sequence[str] | None) -> list[str]:
    """Split ``nargs="+"`` values that may also be comma-separated."""
    tokens: list[str] = []
    for value in values or ():
        tokens.extend(part.strip() for part in (value or "").split(","))
    return tokens


def _nested(a: str, b: str) -> bool:
    return a.startswith(b) or b.startswith(a)


def parse_order_prefixes(
    main_uri: str,
    values: Sequence[str] | None,
    *,
    main_cro_order: str | None = None,
    validate_order_id: Callable[[str], str] | None = None,
) -> list[OrderPrefix]:
    """The main order followed by each ``--resequencing-orders`` value.

    ``main_cro_order`` is the main order's identifier when the mode takes one
    (``--cro-order``); otherwise it is the main prefix's last folder. It is used
    as given, since the caller validates its own flag. A re-sequencing order's
    identifier is always its prefix's last folder, passed through
    ``validate_order_id`` when one is supplied.

    Everything is checked here, before any S3 call: a re-sequencing order must
    be a folder (not a whole bucket) in the main order's bucket, must not
    overlap the main order or another re-sequencing order, and must not repeat
    an identifier.
    """
    try:
        main = parse_s3_uri(main_uri)
    except ValueError as exc:
        raise OrderError(str(exc)) from exc
    if not main.prefix:
        raise OrderError(
            f"The main order {main_uri!r} names a whole bucket; with "
            "--resequencing-orders it must be the order folder, because each "
            "file's GroupID is the first folder below it"
        )
    main_id = (main_cro_order or "").strip() or order_id_from_prefix(main.prefix)
    orders = [
        OrderPrefix(
            bucket=main.bucket,
            prefix=main.prefix,
            cro_order=main_id,
            is_primary=True,
        )
    ]
    # The main order's folder name is reserved too: its info TSV is named
    # after it, so a re-sequencing order of that name would overwrite it.
    taken_ids = {main_id: main_uri, order_id_from_prefix(main.prefix): main_uri}

    tokens = split_order_values(values)
    if not tokens:
        raise OrderError("--resequencing-orders must name at least one order")
    for token in tokens:
        if not token:
            raise OrderError("--resequencing-orders must not contain empty values")
        try:
            location = parse_s3_uri(token)
        except ValueError as exc:
            raise OrderError(f"Invalid --resequencing-orders {token!r}: {exc}") from exc
        if not location.prefix:
            raise OrderError(
                f"Invalid --resequencing-orders {token!r}: name the order "
                "folder; a bucket alone would be searched whole and could "
                "match files from an unrelated delivery"
            )
        if location.bucket != main.bucket:
            raise OrderError(
                f"Re-sequencing order {token!r} is in bucket "
                f"{location.bucket!r}, but the main order is in "
                f"{main.bucket!r}; every order must be in the same bucket"
            )
        for existing in orders:
            if location.prefix == existing.prefix:
                raise OrderError(
                    f"{token!r} is given more than once, or is the main order"
                )
            if _nested(location.prefix, existing.prefix):
                raise OrderError(
                    f"Re-sequencing order {token!r} overlaps "
                    f"{existing.uri!r}; one sits inside the other, so their "
                    "files would be counted twice"
                )
        order_id = order_id_from_prefix(location.prefix)
        if validate_order_id is not None:
            order_id = validate_order_id(order_id)
        if order_id in taken_ids:
            raise OrderError(
                f"Re-sequencing order {token!r} has order ID {order_id!r}, "
                f"which {taken_ids[order_id]!r} already uses; output files "
                "are named by order ID, so they would overwrite each other"
            )
        taken_ids[order_id] = token
        orders.append(
            OrderPrefix(
                bucket=location.bucket,
                prefix=location.prefix,
                cro_order=order_id,
            )
        )
    return orders


def group_id_for(key: str, prefix: str) -> str:
    """The first folder of ``key`` below ``prefix``, or ``""`` if none."""
    if not key.startswith(prefix):
        raise ValueError(f"{key!r} is not under {prefix!r}")
    head, slash, _rest = key[len(prefix) :].partition("/")
    return head if slash else ""


@dataclass(frozen=True)
class Layout:
    """The 10x shape a mode's files must have, below the order folder."""

    name: str
    description: str
    matches: Callable[[list[str]], bool]


# fastq and cram: the file sits directly inside {GroupID}/raw/.
RAW_LAYOUT = Layout(
    name="raw",
    description="{GroupID}/raw/{file}",
    matches=lambda parts: len(parts) == 3 and parts[1] == "raw",
)

# h5: Cell Ranger output sits somewhere under {GroupID}/processed/.
PROCESSED_LAYOUT = Layout(
    name="processed",
    description="{GroupID}/processed/.../{file}",
    matches=lambda parts: len(parts) >= 3 and parts[1] == "processed",
)


def _paths_block(uris: Sequence[str]) -> str:
    shown = list(uris[:MAX_REPORTED_PATHS])
    more = len(uris) - len(shown)
    lines = "".join(f"\n  {uri}" for uri in shown)
    if more:
        lines += f"\n  ... and {more} more"
    return lines


def check_layout(
    listings: Sequence[tuple[OrderPrefix, Sequence[ListedObject]]],
    layout: Layout,
) -> None:
    """Refuse any file whose path does not have the 10x shape.

    Every file in every order is checked, so an order that mixes layouts is
    caught as well. Raises one OrderError naming each kind of problem found.
    """
    no_group: list[str] = []
    structural: list[str] = []
    other_shape: list[str] = []
    for order, objects in listings:
        for obj in objects:
            uri = s3_uri_for(order.bucket, obj.key)
            parts = obj.key[len(order.prefix) :].split("/")
            if len(parts) == 1:
                no_group.append(uri)
            elif parts[0] in STRUCTURAL_FOLDERS:
                structural.append(uri)
            elif not layout.matches(parts):
                other_shape.append(uri)

    problems: list[str] = []
    if no_group:
        problems.append(
            f"{len(no_group)} file(s) sit directly in an order folder, with no "
            "GroupID folder, so no GroupID can be determined; the order folder "
            f"should contain GroupID folders:{_paths_block(no_group)}"
        )
    if structural:
        problems.append(
            f"{len(structural)} file(s) would get a GroupID of 'raw', "
            "'processed' or 'per_sample_outs'; each S3 path must be the order "
            f"folder itself, not a folder inside it:{_paths_block(structural)}"
        )
    if other_shape:
        problems.append(
            f"{len(other_shape)} file(s) are not in the 10x layout "
            f"{{order}}/{layout.description}; --resequencing-orders supports "
            "only the 10x layout (Scale and sci deliveries are not "
            f"supported):{_paths_block(other_shape)}"
        )
    if problems:
        raise OrderError("\n".join(problems))


@dataclass(frozen=True)
class RoutedFile:
    """A listed file, the order it came from, and its GroupID."""

    order: OrderPrefix
    obj: ListedObject
    group_id: str


@dataclass
class OutputSet:
    """Files written to one set of outputs, named after ``owner``."""

    owner: OrderPrefix
    files: list[RoutedFile] = field(default_factory=list)


@dataclass
class OrderReport:
    """What routing did with one order's files, for the run summary."""

    order: OrderPrefix
    matched: int = 0
    # Re-sequencing orders only: GroupID -> file count.
    added_to_main: dict[str, int] = field(default_factory=dict)
    new_groups: dict[str, int] = field(default_factory=dict)
    # Main order only.
    group_ids: list[str] = field(default_factory=list)
    # Re-sequencing orders with no matched file only (h5): how many GroupIDs
    # shared with the main order it adds FASTQs to, through derived_from.
    reads_only_shared: int = 0


@dataclass
class Routing:
    """Output sets, main first, and one report per order in the order given."""

    output_sets: list[OutputSet]
    reports: list[OrderReport]
    warnings: list[str] = field(default_factory=list)
    empty_orders: list[OrderPrefix] = field(default_factory=list)
    # False: files with GroupIDs new to the main order are left out of every
    # output (--resequencing-contains-new false); each report still counts them.
    include_new: bool = True
    left_out: list[RoutedFile] = field(default_factory=list)


@dataclass(frozen=True)
class OrderFolders:
    """The GroupID folders one order has, and which of them have processed/.

    ``with_raw`` holds the GroupIDs with a ``raw/`` folder, which is what
    makes a GroupID the main order's. ``with_fastqs`` holds the GroupIDs whose
    ``raw/`` has a selected FASTQ, when :func:`scan_order_folders` was given a
    FASTQ test. ``pipelines`` maps each GroupID with ``processed/`` output to
    the pipelines whose output is there: ``processed/starsolo/`` is STARsolo,
    anything else under ``processed/`` is Cell Ranger.
    """

    order: OrderPrefix
    group_ids: frozenset[str]
    processed: frozenset[str]
    with_fastqs: frozenset[str] = frozenset()
    with_raw: frozenset[str] = frozenset()
    # The .h5 basenames under each GroupID's processed/, for error messages.
    h5_names: Mapping[str, frozenset[str]] = field(
        default_factory=dict, compare=False, hash=False
    )
    pipelines: Mapping[str, frozenset[str]] = field(
        default_factory=dict, compare=False, hash=False
    )


def _pipeline_below_processed(parts: Sequence[str]) -> str:
    """``parts`` is ``[GroupID, "processed", ...]``; the folder after it decides."""
    if len(parts) >= 4 and parts[2].lower() == PIPELINE_STARSOLO:
        return PIPELINE_STARSOLO
    return PIPELINE_CELLRANGER


def scan_order_folders(
    order: OrderPrefix,
    objects: Sequence[ListedObject],
    *,
    is_fastq: Callable[[str], bool] | None = None,
) -> OrderFolders:
    """GroupIDs from every key in an order: folders holding raw/ or processed/.

    A GroupID with only ``raw/`` still counts, so a GroupID the main order
    holds only as raw data is still the main order's. A top-level folder with
    neither, such as a ``STARSolo/`` folder of run reports, is not a GroupID.
    """
    group_ids: set[str] = set()
    processed: set[str] = set()
    with_fastqs: set[str] = set()
    with_raw: set[str] = set()
    h5_names: dict[str, set[str]] = {}
    pipelines: dict[str, set[str]] = {}
    for obj in objects:
        parts = obj.key[len(order.prefix) :].split("/")
        if len(parts) < 3 or not parts[0] or parts[0] in STRUCTURAL_FOLDERS:
            continue
        if parts[1] not in GROUP_DATA_FOLDERS:
            continue
        group_ids.add(parts[0])
        if parts[1] == "processed":
            processed.add(parts[0])
            # A folder marker (key ending in "/") is no pipeline's output.
            if parts[-1]:
                pipelines.setdefault(parts[0], set()).add(
                    _pipeline_below_processed(parts)
                )
            if parts[-1].lower().endswith(".h5"):
                h5_names.setdefault(parts[0], set()).add(parts[-1])
            continue
        with_raw.add(parts[0])
        if is_fastq is not None and is_fastq(obj.key):
            with_fastqs.add(parts[0])
    return OrderFolders(
        order,
        frozenset(group_ids),
        frozenset(processed),
        frozenset(with_fastqs),
        frozenset(with_raw),
        {gid: frozenset(names) for gid, names in h5_names.items()},
        {gid: frozenset(found) for gid, found in pipelines.items()},
    )


def pipelines_by_group(folders: Sequence[OrderFolders]) -> dict[str, set[str]]:
    """GroupID -> every pipeline with output for it, in any of the orders."""
    present: dict[str, set[str]] = {}
    for f in folders:
        for gid, found in f.pipelines.items():
            present.setdefault(gid, set()).update(found)
    return present


def scope_to_pipelines(
    folders: Sequence[OrderFolders],
    chosen: Mapping[str, str],
    requested: str | None = None,
) -> list[OrderFolders]:
    """``folders`` with ``processed`` limited to the pipeline being extracted.

    A GroupID's ``processed/`` only counts in an order holding output of the
    pipeline ``chosen`` for it (``requested``, i.e. ``--pipeline``, when
    ``chosen`` does not name it). So :func:`resolve_h5s` does not call an
    order's ``processed/`` unused because it holds only the other pipeline's
    output. A GroupID neither names keeps every ``processed/``.
    """
    scoped: list[OrderFolders] = []
    for f in folders:
        keep = set()
        for gid in f.processed:
            pipeline = chosen.get(gid, requested)
            if pipeline is None or pipeline in f.pipelines.get(gid, ()):
                keep.add(gid)
        scoped.append(replace(f, processed=frozenset(keep)))
    return scoped


def extract_sample_name(key: str) -> str:
    """Directory immediately under ``per_sample_outs/``, or empty."""
    _head, marker, tail = key.partition("per_sample_outs/")
    if not marker:
        return ""
    sample, slash, _rest = tail.partition("/")
    if not slash or not sample:
        return ""
    return sample


def _utc(when: datetime) -> str:
    if when.tzinfo is not None:
        when = when.astimezone(timezone.utc)
    return when.strftime("%Y-%m-%d %H:%M UTC")


@dataclass
class H5Resolution:
    """The h5 listings to route, after the one-h5-per-GroupID rules."""

    listings: list[tuple[OrderPrefix, list[ListedObject]]]
    # The main order's GroupIDs: its raw/ folders, plus GroupIDs whose h5 is
    # in the main order while their raw/ is only in a re-sequencing order.
    main_group_ids: frozenset[str] = frozenset()
    # ERROR lines: each names a GroupID whose h5s were skipped or not used.
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    skipped: int = 0


def _names_block(names: Sequence[str]) -> str:
    shown = ", ".join(names[:MAX_REPORTED_PATHS])
    more = len(names) - MAX_REPORTED_PATHS
    return shown + (f" and {more} more" if more > 0 else "")


def _role(order: OrderPrefix) -> str:
    if order.is_primary:
        return f"the main order {order.cro_order}"
    return f"re-sequencing order {order.cro_order}"


def _dedupe_within_order(
    order: OrderPrefix,
    pairs: list[tuple[str, ListedObject]],
    checked: Callable[[str], bool],
    errors: list[str],
    warnings: list[str],
) -> list[tuple[str, ListedObject]]:
    """Keep the newest h5 per GroupID and sample within one order."""
    groups: dict[tuple[str, str], list[ListedObject]] = {}
    for gid, obj in pairs:
        groups.setdefault((gid, extract_sample_name(obj.key)), []).append(obj)
    drop: set[str] = set()
    for (gid, sample), objs in sorted(groups.items()):
        if len(objs) < 2 or not checked(gid):
            continue
        label = f"GroupID {gid}" + (f", sample {sample}" if sample else "")
        dates = [o.last_modified for o in objs]
        if any(d is None for d in dates):
            warnings.append(
                f"{label}: {len(objs)} h5 files in {order.cro_order}, and not "
                "every one has a LastModified date, so all are kept, one row "
                "each; check which to submit"
            )
            continue
        newest = max(dates)  # type: ignore[type-var]
        if sum(1 for d in dates if d == newest) > 1:
            warnings.append(
                f"{label}: {len(objs)} h5 files in {order.cro_order}, and more "
                f"than one has the newest LastModified ({_utc(newest)}), so all "
                "are kept, one row each; check which to submit"
            )
            continue
        older = [o for o in objs if o.last_modified != newest]
        drop.update(o.key for o in older)
        oldest = min(o.last_modified for o in older)  # type: ignore[type-var]
        errors.append(
            f"{label}: {len(objs)} h5 files in {order.cro_order}; keeping the "
            f"newest (last modified {_utc(newest)}) and skipping {len(older)} "
            f"older one(s) (last modified {_utc(oldest)}"
            + ("" if len(older) == 1 else " or later")
            + "), not in any output"
        )
    return [(gid, obj) for gid, obj in pairs if obj.key not in drop]


def resolve_h5s(
    listings: Sequence[tuple[OrderPrefix, Sequence[ListedObject]]],
    folders: Sequence[OrderFolders],
    *,
    include_new: bool,
    target_filename: str | None = None,
) -> H5Resolution:
    """Apply the one-h5-per-GroupID rules across the main and re-sequencing orders.

    ``listings`` (the matched h5s) and ``folders`` hold the main order first.
    An order has an h5 for a GroupID only if ``listings`` holds one; a
    ``processed/`` folder without one never wins. In order:

    1. The main order's GroupIDs are its ``raw/`` folders, plus each GroupID
       whose h5 is in the main order while its ``raw/`` is only in a
       re-sequencing order.
    2. A main order with h5s but no main GroupIDs at all stops the run
       (OrderError): every one of its h5s would be skipped.
    3. Within one order, several h5s for one GroupID and sample: the newest
       ``LastModified`` is kept and the rest skipped, with an ERROR line. A
       tie or a missing date keeps them all, with a WARNING line.
    4. Across orders, a GroupID's h5s all come from one order: a re-sequencing
       order's h5s win over the main order's (skipped, with an ERROR line, and
       a WARNING naming any main-order sample the winner lacks); a main h5 whose GroupID
       has no ``raw/`` in any order is skipped; an h5 in two or more
       re-sequencing orders cannot be decided, so the run stops (OrderError),
       before any file is read. GroupIDs new to the main order are checked
       only when ``include_new`` is true, since otherwise they are left out.

    Skipped h5s are in no output. ``target_filename`` is only used to name
    the file looked for in ERROR lines.
    """
    if not folders or not folders[0].order.is_primary:
        raise ValueError("resolve_h5s() needs the main order first")
    wanted = target_filename or "matching h5"
    main = folders[0]
    main_order = listings[0][0]
    by_order = [
        (order, [(group_id_for(o.key, order.prefix), o) for o in objects])
        for order, objects in listings
    ]

    main_h5_groups = {gid for gid, _obj in by_order[0][1]}
    reseq_raw = set().union(*(f.with_raw for f in folders[1:]))
    adopted = (main_h5_groups - main.with_raw) & reseq_raw
    main_group_ids = frozenset(main.with_raw | adopted)

    if by_order[0][1] and not main_group_ids:
        raise OrderError(
            f"The main order {main_order.cro_order} ({main_order.uri}) has "
            f"{len(by_order[0][1])} h5 file(s) but no {{GroupID}}/raw/ folder, "
            "and none of those GroupIDs has raw/ in a re-sequencing order. "
            "With --resequencing-orders, the main order's GroupIDs come from "
            "raw/ folders, so every one of its h5s would be skipped. To "
            "extract them, run without --resequencing-orders."
        )

    errors: list[str] = []
    warnings: list[str] = []
    for gid in sorted(adopted):
        others = ", ".join(f.order.cro_order for f in folders[1:] if gid in f.with_raw)
        warnings.append(
            f"GroupID {gid} has an h5 but no {gid}/raw/ in the main order "
            f"{main_order.cro_order}; {others} has {gid}/raw/, so it counts as "
            "a main-order GroupID"
        )

    # A main GroupID a re-sequencing order has an h5 for is won by that order
    # (or stops the run), so every main h5 for it is skipped in rule 4: do not
    # first pick a "newest" main h5 that is skipped anyway.
    reseq_h5_groups = {gid for _order, pairs in by_order[1:] for gid, _obj in pairs}

    def checked(order: OrderPrefix) -> Callable[[str], bool]:
        if order.is_primary:
            return lambda gid: gid in main_group_ids and gid not in reseq_h5_groups
        return lambda gid: include_new or gid in main_group_ids

    deduped = [
        (order, _dedupe_within_order(order, pairs, checked(order), errors, warnings))
        for order, pairs in by_order
    ]
    skipped = sum(len(a[1]) - len(b[1]) for a, b in zip(by_order, deduped))
    has_h5 = [{gid for gid, _obj in pairs} for _order, pairs in deduped]

    to_check = set(main_group_ids)
    if include_new:
        for f, groups in zip(folders[1:], has_h5[1:]):
            to_check |= (groups | f.processed) - main_group_ids

    undecided: dict[str, list[OrderPrefix]] = {}
    reseq_wins: dict[str, OrderPrefix] = {}
    unused: list[str] = []
    for gid in sorted(to_check):
        in_pool = [
            (f, groups)
            for f, groups in zip(folders, has_h5)
            if gid in main_group_ids or not f.order.is_primary
        ]
        reseq_h5 = [
            f.order for f, groups in in_pool if not f.order.is_primary and gid in groups
        ]
        if len(reseq_h5) > 1:
            undecided[gid] = reseq_h5
            continue
        main_has = gid in main_group_ids and gid in has_h5[0]
        if reseq_h5:
            winner: OrderPrefix | None = reseq_h5[0]
            if main_has:
                reseq_wins[gid] = reseq_h5[0]
        else:
            winner = main_order if main_has else None
        with_processed = [f for f, _groups in in_pool if gid in f.processed]
        if len(with_processed) < 2:
            continue
        keeping = (
            f"keeping {winner.cro_order}'s h5"
            if winner is not None
            else "no order has a matching h5 for it"
        )
        for f, groups in in_pool:
            if gid in f.processed and gid not in groups:
                names = sorted(f.h5_names.get(gid, ()))
                found = (
                    f"h5 files there: {_names_block(names)}; check --target-filename"
                    if names
                    else "no .h5 files there"
                )
                unused.append(
                    f"GroupID {gid}: {_role(f.order)} has {gid}/processed/ but "
                    f"no {wanted} in it ({found}), so it is not used; {keeping}"
                )
    if undecided:
        lines = [
            f"{len(undecided)} GroupID(s) have a matching h5 in more than one "
            "re-sequencing order; there must be one h5 per GroupID across "
            "orders, and which to keep cannot be chosen:"
        ]
        for gid, orders in undecided.items():
            lines.append(f"  GroupID {gid}:")
            lines.extend(
                f"    {s3_uri_for(o.bucket, f'{o.prefix}{gid}/processed/')}"
                f" (re-sequencing order {o.cro_order})"
                for o in orders
            )
        lines.append("Keep one re-sequencing order's h5 per GroupID, then re-run.")
        raise OrderError("\n".join(lines))

    no_raw: dict[str, int] = {}
    overridden: dict[str, int] = {}
    main_samples: dict[str, set[str]] = {}
    kept: list[ListedObject] = []
    for gid, obj in deduped[0][1]:
        if gid not in main_group_ids:
            no_raw[gid] = no_raw.get(gid, 0) + 1
        elif gid in reseq_wins:
            overridden[gid] = overridden.get(gid, 0) + 1
            main_samples.setdefault(gid, set()).add(extract_sample_name(obj.key))
        else:
            kept.append(obj)
    # h5s come from one order per GroupID, never a mix: a sample the main
    # order has but the winning re-sequencing order lacks is not taken from
    # the main order. Name those samples, so the gap is not silent.
    winner_samples: dict[str, set[str]] = {}
    for order, pairs in deduped[1:]:
        for gid, obj in pairs:
            if reseq_wins.get(gid) == order:
                winner_samples.setdefault(gid, set()).add(extract_sample_name(obj.key))

    for gid, count in sorted(no_raw.items()):
        errors.append(
            f"GroupID {gid}: the main order {main_order.cro_order} has "
            f"{count} h5 file(s) under {gid}/processed/ but no {gid}/raw/ "
            "folder in any order, so it is not a main-order GroupID; skipped, "
            "not in any output"
        )
    for gid in sorted(reseq_wins):
        winner = reseq_wins[gid]
        errors.append(
            f"GroupID {gid}: both the main order {main_order.cro_order} and "
            f"re-sequencing order {winner.cro_order} have an h5 for {gid}; "
            f"keeping {winner.cro_order}'s (the re-sequencing order wins) and "
            f"skipping the main order's ({overridden[gid]} h5 file(s), not in "
            "any output)"
        )
        missing = sorted(
            main_samples.get(gid, set()) - winner_samples.get(gid, set()) - {""}
        )
        if missing:
            warnings.append(
                f"GroupID {gid}: {len(missing)} sample(s) have an h5 in the "
                f"main order {main_order.cro_order} but not in re-sequencing "
                f"order {winner.cro_order}: {_names_block(missing)}. h5s come "
                "from one order per GroupID, so these samples are skipped and "
                "in no output; check that the re-sequencing order is complete"
            )
    errors.extend(unused)
    resolved = [(main_order, kept)] + [
        (order, [obj for _gid, obj in pairs]) for order, pairs in deduped[1:]
    ]
    return H5Resolution(
        listings=resolved,
        main_group_ids=main_group_ids,
        errors=errors,
        warnings=warnings,
        skipped=skipped + sum(no_raw.values()) + sum(overridden.values()),
    )


def h5_group_ids_in_main(
    listings: Sequence[tuple[OrderPrefix, Sequence[ListedObject]]],
    main_group_ids: Iterable[str],
) -> set[str]:
    """GroupIDs that will have a row in the main order's h5 TSV.

    The main order's own h5s, plus every re-sequencing h5 whose GroupID is the
    main order's (``route()`` adds those to the main set). Only these rows get
    ``derived_from``, so only these GroupIDs use another order's FASTQs.
    """
    main_groups = set(main_group_ids)
    found = {group_id_for(o.key, listings[0][0].prefix) for o in listings[0][1]}
    for order, objects in listings[1:]:
        for obj in objects:
            gid = group_id_for(obj.key, order.prefix)
            if gid in main_groups:
                found.add(gid)
    return found


def _normalized(group_id: str) -> str:
    return group_id.lower().replace("-", "_")


def route(
    listings: Sequence[tuple[OrderPrefix, Sequence[ListedObject]]],
    *,
    main_group_ids: Iterable[str] = (),
    include_new: bool = True,
    reads_only_shared: Mapping[str, int] | None = None,
    other_pipeline_orders: Mapping[str, str] | None = None,
) -> Routing:
    """Route every listed file into the main output set or its own order's.

    ``listings`` holds the main order first, then each re-sequencing order.
    The main order's GroupIDs come from the files it matched, plus any in
    ``main_group_ids`` (h5 passes ``H5Resolution.main_group_ids``, so one
    holding only ``raw/`` still counts). An output set is only made for a re-sequencing
    order that brought new GroupIDs, and only when ``include_new`` is true.
    With ``include_new`` false, files with new GroupIDs are re-sequencing for
    a separate order: they go into ``left_out`` and no output.

    ``reads_only_shared`` maps a re-sequencing order's ``cro_order`` to how
    many GroupIDs it has FASTQs in ``raw/`` for that will have a row in the
    main order's TSV (h5 passes it). Such an order that matched no file is a reads-only top-up,
    used through ``derived_from``: it is not empty, so it gets no warning and
    does not fail ``--strict``.

    ``other_pipeline_orders`` (order ID -> the pipeline not extracted) names
    orders whose h5s were all of the pipeline ``--pipeline`` did not choose.
    Such an order is not empty: it is warned about, but not listed in
    ``empty_orders``, so ``--strict`` does not fail on it.
    """
    if not listings or not listings[0][0].is_primary:
        raise ValueError("route() needs the main order first")
    main_order, main_objects = listings[0]
    main_set = OutputSet(owner=main_order)
    main_report = OrderReport(order=main_order, matched=len(main_objects))
    for obj in main_objects:
        main_set.files.append(
            RoutedFile(main_order, obj, group_id_for(obj.key, main_order.prefix))
        )
    main_groups = {routed.group_id for routed in main_set.files} | set(main_group_ids)
    main_report.group_ids = sorted(main_groups)
    main_by_normalized = {_normalized(gid): gid for gid in main_groups}

    routing = Routing(
        output_sets=[main_set], reports=[main_report], include_new=include_new
    )
    new_fate = (
        "goes into its own order's output set"
        if include_new
        else "is left out (--resequencing-contains-new false)"
    )
    if not main_groups:
        routing.warnings.append(
            f"The main order {main_order.cro_order} ({main_order.uri}) matched "
            f"no files, so every re-sequenced file {new_fate}"
        )

    for order, objects in listings[1:]:
        report = OrderReport(order=order, matched=len(objects))
        routing.reports.append(report)
        if not objects:
            shared = (reads_only_shared or {}).get(order.cro_order, 0)
            report.reads_only_shared = shared
            other = (other_pipeline_orders or {}).get(order.cro_order)
            if other:
                # Said even for a reads-only top-up: an h5 is being left out.
                routing.warnings.append(
                    f"Re-sequencing order {order.cro_order} ({order.uri}) has "
                    f"only {PIPELINE_LABELS[other]} output, which --pipeline "
                    "leaves out; none of its h5s are written"
                )
            if shared or other:
                continue
            routing.empty_orders.append(order)
            routing.warnings.append(
                f"Re-sequencing order {order.cro_order} ({order.uri}) matched no files"
            )
            continue
        own_set = OutputSet(owner=order)
        for obj in objects:
            routed = RoutedFile(order, obj, group_id_for(obj.key, order.prefix))
            if routed.group_id in main_groups:
                main_set.files.append(routed)
                tally = report.added_to_main
            else:
                own_set.files.append(routed)
                tally = report.new_groups
            tally[routed.group_id] = tally.get(routed.group_id, 0) + 1
        if own_set.files:
            if include_new:
                routing.output_sets.append(own_set)
            else:
                routing.left_out.extend(own_set.files)
        if not report.added_to_main and main_groups:
            fate = (
                "go into its own output set"
                if include_new
                else "are left out (--resequencing-contains-new false)"
            )
            routing.warnings.append(
                f"None of re-sequencing order {order.cro_order}'s "
                f"{len(report.new_groups)} GroupID(s) are in the main order "
                f"{main_order.cro_order}, so all its files {fate}; check that "
                "this is the right order"
            )
        for gid in sorted(report.new_groups):
            near = main_by_normalized.get(_normalized(gid))
            if near is not None:
                routing.warnings.append(
                    f"GroupID {gid!r} in {order.cro_order} differs from "
                    f"{near!r} in {main_order.cro_order} only by '-'/'_' or "
                    "case; it is treated as a new GroupID"
                    + ("" if include_new else " and left out")
                )
    return routing
