#!/usr/bin/env python3
"""Check that field_table.hpp misses no member of Variables and SurfaceInfo and no dataset.

A row says whether a frame saves the member, how a restart gets it back, and by its section
whether the compute ranks of an MPI run hold it. A member without a row can be lost at a
restart, or stay unallocated on the compute ranks, where a kernel that reads it does nothing
or reads stale data. The check reads the sources and needs no build; the compiler checks the
opposite, that a row names a member. The members of the structs inside Variables, such as
SideProfile, are not checked.

Every dataset name that is a string in a write or read call must be in a row too. A name that
the code puts together, such as the side_prof_ ones, is not seen here. And every function that a
derived() row says rebuilds the field must be defined.
"""
import argparse
from collections import Counter
from fnmatch import fnmatchcase
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
ROW = re.compile(r'\bF\(\s*(?:"([^"]+)"|([\w.]+))\s*,')
DERIVED = re.compile(r'\bF\(\s*("[^"]+"|[\w.]+)\s*,\s*derived\("([^"]+)"')


def without_comments(text):
    """In one pass, as a // comment can hold a /* and a string can hold either."""
    token = r"""("(?:\\.|[^"\\\n])*"|'(?:\\.|[^'\\\n])+')|//[^\n]*|/\*.*?\*/"""
    return re.sub(token, lambda match: match.group(1) or "", text, flags=re.S)


def block(text, head):
    """What follows a pattern that ends with an opening brace, up to the closing one."""
    start = re.search(head, text, re.M).end()
    depth, end = 1, start
    while depth:
        depth += {"{": 1, "}": -1}.get(text[end], 0)
        end += 1
    return text[start:end-1]


def members(text, name):
    """The data members of a struct, the ones under any #ifdef included."""
    body = re.sub(r"^\s*#.*", "", block(text, rf"^struct {name}\b[^;{{]*{{"), flags=re.M)
    body = re.sub(rf"\b{name}\(\)\s*{{.*?\n    }}", "", body, flags=re.S)   # the constructor
    while re.search(r"{[^{}]*}", body):                                     # initializers
        body = re.sub(r"{[^{}]*}", "", body)
    found = []
    for statement in body.split(";"):
        statement = re.sub(r"=[^,]*", "", statement)
        while re.search(r"<[^<>]*>", statement):
            statement = re.sub(r"<[^<>]*>", "", statement)
        statement = re.sub(r"\[[^\]]*\]", "", statement)
        for declarator in statement.split(","):
            match = re.search(r"(\w+)\s*$", declarator)
            if match:
                found.append(match.group(1))
    return found


def dataset_names(text):
    """The strings in the calls that write, read or look for a dataset; not error messages."""
    call = re.compile(r"\b(?:write_(?:scalar|fieldData|\w*array|\w+_alias)|"
                      r"read_(?:scalar|array|required)|has_array)\(")
    found = set()
    for match in call.finditer(text):
        depth, end = 1, match.end()
        while depth:
            depth += {"(": 1, ")": -1}.get(text[end], 0)
            end += 1
        names = re.findall(r'"([^"]*)"', text[match.end():end-1])
        found.update(n for n in names if re.match(r"\w", n) and not n.endswith("."))
    return found


def is_defined(function, text):
    """A definition starts at the head of a line and has a body, not a semicolon."""
    return re.search(rf"^\w[\w:<>,&* ]*\b{function}\([^;{{]*\)[^;{{]*{{", text, re.M) is not None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="repository root")
    root = parser.parse_args().root.resolve()

    parameters = without_comments((root / "parameters.hpp").read_text())
    expected = [m for m in members(parameters, "Variables") if m != "surfinfo"]
    expected += ["surfinfo." + m for m in members(parameters, "SurfaceInfo")]
    table = without_comments((root / "field_table.hpp").read_text())
    rows = Counter(quoted or member for quoted, member in ROW.findall(table))

    listed = {name.strip(" ?") for text in re.findall(r'"([^"]*)"', table) for name in text.split(",")}
    unlisted = {}
    sources = {source.name: without_comments(source.read_text()) for source in sorted(root.glob("*.cxx"))}
    for source, text in sources.items():
        for name in dataset_names(text):
            if not any(fnmatchcase(name, pattern) for pattern in listed):
                unlisted.setdefault(name, source)

    code = "\n".join(sources.values())
    undefined = [(name, function) for name, functions in DERIVED.findall(table)
                 for function in functions.split(", ") if not is_defined(function, code)]
    missing = [m for m in expected if not rows[m]]
    repeated = [name for name, count in rows.items() if count > 1]
    for name in missing:
        print(f"'{name}' of parameters.hpp has no row in field_table.hpp")
    for name in repeated:
        print(f"'{name}' has {rows[name]} rows in field_table.hpp")
    for name, source in unlisted.items():
        print(f"{source}: dataset '{name}' is in no row of field_table.hpp")
    for name, function in undefined:
        print(f"{name}: no source file defines {function}(), which its row says rebuilds it")
    if missing or repeated or unlisted or undefined:
        print("Name each dataset in a row. Give each member one row, in an MPI_ section if a "
              "distributed kernel reads it.")
        return 1
    print(f"{len(expected)} members of Variables and SurfaceInfo, each with one row; "
          f"{len(rows) - len(expected)} rows for other data; no dataset without a row")
    return 0


if __name__ == "__main__":
    sys.exit(main())
