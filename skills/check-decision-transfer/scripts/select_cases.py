"""Select minimum-cost examples that distinguish a fixed decision from listed rivals."""

import json
import sys


def _names(values):
    return (type(values) is list
            and all(type(v) is str and v.strip() for v in values)
            and len(values) == len(set(values)))


def _validate(data):
    if type(data) is not dict or set(data) != {"alternatives", "cases"}:
        raise ValueError("expected alternatives and cases")
    names, rows = data["alternatives"], data["cases"]
    if not _names(names) or not 1 <= len(names) <= 16:
        raise ValueError("provide one to sixteen distinct alternative names")
    if type(rows) is not list:
        raise ValueError("expected a list of cases")
    for row in rows:
        if type(row) is not dict or set(row) != {"id", "cost", "source", "expected", "answers"}:
            raise ValueError("wrong case fields")
        if row["source"] not in ("recorded", "synthetic"):
            raise ValueError("source must be recorded or synthetic")
        if type(row["cost"]) is not int or row["cost"] < 0:
            raise ValueError("use nonnegative integer costs")
        if type(row["expected"]) is not bool:
            raise ValueError("expected must be a boolean")
        answers = row["answers"]
        if type(answers) is not dict or set(answers) != set(names):
            raise ValueError("include every alternative on every case")
        if any(v is not None and type(v) is not bool for v in answers.values()):
            raise ValueError("answers must be booleans or null")
    if not _names([row["id"] for row in rows]):
        raise ValueError("provide distinct nonempty case IDs")
    return names, rows


def select_cases(data):
    """Cover all observable disagreements. Never count a missing result as evidence."""
    names, rows = _validate(data)
    masks = {}
    recorded = target = 0
    # Keep the cheapest prefix for every subset already distinguished.
    # Ties favor fewer cases, then the sorted tuple of identifiers.
    best = {0: (0, 0, ())}
    for row in sorted(rows, key=lambda r: r["id"]):
        bits = sum(1 << i for i, name in enumerate(names)
                   if row["answers"][name] is (not row["expected"]))
        if not bits:
            continue
        masks[row["id"]] = bits
        if row["source"] == "recorded":
            recorded |= bits
        target |= bits
        for mask, (cost, count, ids) in list(best.items()):
            union = mask | bits
            if mask == union:
                continue
            plan = cost + row["cost"], count + 1, ids + (row["id"],)
            if union not in best or plan < best[union]:
                best[union] = plan
    cost, _, chosen = best[target]

    def missing(bits):
        return [name for i, name in enumerate(names) if not bits & (1 << i)]

    return {"cost": cost, "selected": list(chosen),
            "recorded_unresolved": missing(recorded), "unresolved": missing(target),
            "witness": {name: next(k for k in chosen if masks[k] & (1 << i))
                        for i, name in enumerate(names) if target & (1 << i)}}


def _unique(pairs):
    out = dict(pairs)
    if len(pairs) != len(out):
        raise ValueError("duplicate JSON key")
    return out


if __name__ == "__main__":
    try:
        if len(sys.argv) != 1:
            raise ValueError("read one JSON document from standard input")
        print(json.dumps(select_cases(json.load(sys.stdin, object_pairs_hook=_unique))))
    except ValueError as exc:
        sys.exit(str(exc))
