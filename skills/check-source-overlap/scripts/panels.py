"""Exact sensitivity of an additive contrast to overlap between whole cases."""

import json
import sys
from collections import defaultdict
from functools import cache
from typing import NamedTuple


class Result(NamedTuple):
    size: int
    count: int
    possible: int
    low: tuple[int, tuple[str, ...]]
    high: tuple[int, tuple[str, ...]]


def solve(ids, units, costs):
    masks = [sum(1 << j for j, b in enumerate(ids) if units[a] & units[b]) for a in ids]

    @cache
    def visit(mask):
        if not mask:
            return Result(0, 1, 0, (0, ()), (0, ()))
        bit = mask & -mask
        index = bit.bit_length() - 1
        name = ids[index]
        # The chosen case blocks itself and every direct neighbor.
        rest = visit(mask & ~masks[index])

        def extend(witness):
            delta, tail = witness
            return delta + costs[name], (name,) + tail

        take = Result(
            rest.size + 1,
            rest.count,
            rest.possible | bit,
            extend(rest.low),
            extend(rest.high),
        )
        skip = visit(mask ^ bit)
        if take.size != skip.size:
            return max((take, skip), key=lambda x: x.size)
        # In a tie the branch taking the first name is lexicographically first.
        return Result(
            take.size,
            take.count + skip.count,
            take.possible | skip.possible,
            take.low if take.low[0] <= skip.low[0] else skip.low,
            take.high if take.high[0] >= skip.high[0] else skip.high,
        )

    result = visit((1 << len(ids)) - 1)
    visit.cache_clear()
    return result


def identifier(value):
    if not isinstance(value, str) or not value or value.strip() != value:
        raise ValueError("expected a nonempty identifier without surrounding spaces")
    return value


def labels(values):
    if not isinstance(values, list):
        raise TypeError("expected a list of source identifiers")
    return {identifier(x) for x in values}


def audit(data):
    """Exclude direct exposure, then optimize size before considering signed delta."""
    if not isinstance(data, dict) or set(data) != {"cases", "exposed"}:
        raise ValueError("declare exactly cases and exposed")
    exposed = labels(data["exposed"])
    if not isinstance(data["cases"], list) or not data["cases"]:
        raise ValueError("expected at least one case")
    costs, units, excluded = {}, {}, []
    owners = defaultdict(list)
    for row in data["cases"]:
        if not isinstance(row, dict) or set(row) != {"id", "units", "delta"}:
            raise ValueError("each case needs exactly id, units and delta")
        name = identifier(row["id"])
        sources = labels(row["units"])
        if name in costs or not sources or type(row["delta"]) is not int:
            raise ValueError(
                "require unique case ids, nonempty units and integer deltas"
            )
        costs[name] = row["delta"]
        if sources & exposed:
            excluded.append(name)
        else:
            units[name] = sources
            for source in sources:
                owners[source].append(name)

    size, count, absent = 0, 1, []
    extrema = {"low": {"delta": 0, "ids": []}, "high": {"delta": 0, "ids": []}}
    remaining = set(units)
    while remaining:
        group = []
        pending = [remaining.pop()]
        while pending:
            current = pending.pop()
            group.append(current)
            if len(group) > 20:
                raise ValueError("overlap component exceeds 20 eligible cases")
            for source in units[current]:
                for other in owners.pop(source, ()):
                    if other in remaining:
                        remaining.remove(other)
                        pending.append(other)
        group.sort()
        part = solve(group, units, costs)
        size += part.size
        count *= part.count
        absent.extend(x for i, x in enumerate(group) if not part.possible & (1 << i))
        for key, (cost, names) in (("low", part.low), ("high", part.high)):
            extrema[key]["delta"] += cost
            extrema[key]["ids"].extend(names)
    for record in extrema.values():
        record["ids"].sort()
    return {
        "eligible": len(units),
        "excluded": sorted(excluded),
        "never_in_largest": sorted(absent),
        "size": size,
        "panels": count if size else 0,
        "low": extrema["low"] if size else None,
        "high": extrema["high"] if size else None,
    }


def unique_fields(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate JSON key")
    return obj


if __name__ == "__main__":
    try:
        report = audit(json.load(sys.stdin, object_pairs_hook=unique_fields))
        print(json.dumps(report, sort_keys=True))
    except (TypeError, ValueError) as exc:
        sys.exit(str(exc))
