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

Each function of UPDATE_CALLS, and each one that a REBUILT row names, must have a MARK_CALL(), or one of
its forms MARK_CALL_IF() and MARK_CALL_BUT().

Each function that the time loop, the explicit step, update_mesh() or the isostasy adjustment calls must
have a row in UPDATE_CALLS or a line in WITHOUT_ROW. A call inside such a function is not seen here.
"""
import argparse
from collections import Counter
from fnmatch import fnmatchcase
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
ROW = re.compile(r'\bF\(\s*(?:"([^"]+)"|([\w.]+))\s*,')
# The tables that hold no rows of fields.
OTHER_TABLES = re.compile(r"#define (UPDATE_CALLS|MASS_FIELDS|INPUTS)\b.*?\n\n", re.S)
DERIVED = re.compile(r'\bF\(\s*("[^"]+"|[\w.]+)\s*,\s*derived\("([^"]+)", [^",]*, (?:"[^"]*", )?(\w+)\)')

# The parts of dynearthsol.cxx that advance the run, each up to its opening brace.
LOOPS = {
    "the time loop": r"while \(continues\(\)\) {",
    "run_physical_step_explicit()": r"static void run_physical_step_explicit\([^{;]*{",
    "update_explicit_motion()": r"static void update_explicit_motion\([^{;]*{",
    "prepare_next_coupled_step()": r"static void prepare_next_coupled_step\([^{;]*{",
    "update_mesh()": r"static MeshUpdate update_mesh\([^{;]*{",
    "the isostasy adjustment": r"for \(int n=0; n<iso_steps; n\+\+\) {",
}
# The functions that they call without a row in UPDATE_CALLS. First those whose fields or calls the run
# checks in another way, then those that only report or write, then those that change no field.
WITHOUT_ROW = set("""
    run_physical_step_explicit update_explicit_motion update_mesh remesh_if_needed
    prepare_next_coupled_step compute_mass refresh_materials build_serpentinization_grid

    calculate_residual_force monitor_write_if_due handle_ats_output write
    regular_output_is_due last_frame_step warn print_time_ns get_nanoseconds

    mark_due check_calls check_early_stop require_pt_convergence check_saturation_phase_change
    has_waves centers_velocity needs_local_step_refresh hydraulic_coupling_control has_temperature_transport has_surface_exchange hydraulic_strain_form hydraulic_mean_stress_source
    uses_serpentinization_grid can_deposit sediment_limits_dt masses_follow_state material_weight side_wall_top_z distributed collect boundary empty resize
""".split())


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


def marked_functions(text):
    """The name of each function with a MARK_CALL(), without its class."""
    for match in re.finditer(r"\bMARK_CALL(?:_IF|_BUT)?\(.*var\);", text):
        head = re.compile(r"^\w[\w:<>,&* ]*?(\w+)\s*\([^;{]*\)\s*(?:const)?\s*{", re.M)
        yield [m[1] for m in head.finditer(text, 0, match.start())][-1]


def check_marks(table, code, derived):
    """The functions that a row names and that have no MARK_CALL()."""
    rows = next(match[0] for match in OTHER_TABLES.finditer(table) if match[1] == "UPDATE_CALLS")
    listed = [(name, "UPDATE_CALLS lists") for name in re.findall(r"^ F\(([\w:]+),", rows, re.M)]
    listed += [(name, f"the row of {field} names") for field, name, at_remesh in derived if at_remesh == "REBUILT"]
    marked = set(marked_functions(code))
    for name, by in dict(listed).items():
        if name.split("::")[-1] not in marked:
            yield f"{name}(), which {by}, has no MARK_CALL()"


def check_loops(table, main, code):
    """The functions that the time loop calls and that have no row in UPDATE_CALLS."""
    rows = next(match[0] for match in OTHER_TABLES.finditer(table) if match[1] == "UPDATE_CALLS")
    listed = {name.split("::")[-1] for name in re.findall(r"^ F\(([\w:]+),", rows, re.M)}
    defined = set(re.findall(r"^\s*\w[\w:<>,&* ]*?[ *&:](\w+)\([^;{}]*\)[^;{}()]*{", code, re.M))
    called = set()
    for loop, head in LOOPS.items():
        names = set(re.findall(r"\b(\w+)\(", block(main, head))) & defined - listed
        called |= names
        for name in sorted(names - WITHOUT_ROW):
            yield f"{loop} calls {name}(), which has no row in UPDATE_CALLS"
    for name in sorted(WITHOUT_ROW - called):
        yield f"no part of the time loop calls {name}(), which WITHOUT_ROW names"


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
    fields = OTHER_TABLES.sub("", table)
    rows = Counter(quoted or member for quoted, member in ROW.findall(fields))

    listed = {name.strip(" ?") for text in re.findall(r'"([^"]*)"', fields) for name in text.split(",")}
    unlisted = {}
    sources = {source.name: without_comments(source.read_text()) for source in sorted(root.glob("*.cxx"))}
    for source, text in sources.items():
        for name in dataset_names(text):
            if not any(fnmatchcase(name, pattern) for pattern in listed):
                unlisted.setdefault(name, source)

    headers = "\n".join(without_comments(header.read_text()) for header in sorted(root.glob("*.hpp")))
    code = "\n".join(sources.values()) + headers
    derived = [(name, function, at_remesh) for name, functions, at_remesh in DERIVED.findall(table)
               for function in functions.split(", ")]
    undefined = [(name, function) for name, function, _ in derived if not is_defined(function, code)]
    mistakes = [*check_marks(table, code, derived), *check_loops(table, sources["dynearthsol.cxx"], code)]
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
    for mistake in mistakes:
        print(mistake)
    if missing or repeated or unlisted or undefined or mistakes:
        print("Name each dataset in a row. Give each member one row, in an MPI_ section if a "
              "distributed kernel reads it (doc/field-table.md).")
        return 1
    print(f"{len(expected)} members of Variables and SurfaceInfo, each with one row; "
          f"{len(rows) - len(expected)} rows for other data; no dataset without a row")
    return 0


if __name__ == "__main__":
    sys.exit(main())
