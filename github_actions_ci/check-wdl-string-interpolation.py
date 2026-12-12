#!/usr/bin/env python3
"""Flag String values spliced directly into WDL task command scripts.

A ~{x} placeholder pastes x into the script text before bash (or a Python/R
heredoc) ever runs, so the value is parsed as code. Quoting does not help:
"~{x}" still runs $(...) and backticks, '~{x}' breaks on a ', and a string
literal in a Python heredoc breaks on its own quote character. WDL 1.1's
quote()/squote() do not escape embedded quotes either.

The safe idiom is to render only an engine-generated file path into the
script and carry the value inside that file:

    shell scalar:   NAME="$(< "~{write_lines([name])}")"   ... "$NAME"
    Python/R:       cfg = json.load(open("~{write_json(cfg)}"))   (cfg declared in the task body)
    option string:  xargs -r printf '%s\\n' < "~{write_lines([opts])}" > opts.argv || exit 1
                    mapfile -t OPTS < opts.argv   ...   tool "${OPTS[@]}"

xargs groups words with single or double quotes and honors a backslash only
outside quotes; it never expands anything. On unbalanced quotes it prints the
words parsed so far and exits 1, hence the explicit `|| exit 1`.

Test whether an optional input was given with ~{defined(x)}, not [ -s FILE ]:
Cromwell writes write_lines([]) as a lone newline, miniwdl as an empty file
(so mapfile of an empty array yields one "" element on Cromwell).
Cromwell cannot parse a map, object or struct literal inside a command
placeholder, so declare those in the task body and pass the variable to
write_json(). Python heredocs should use a quoted delimiter (<<'CODE') so
bash does not expand $(...) in them either.

This check walks every task with miniwdl's parser and reports each command
placeholder whose rendered text comes from a String, Array[String] or Map
value, in any quoting context. It also counts a File declared from a String
expression (File out = "~{name}.tsv": its path is the String's text) or from
read_*() (File f = read_string(fofn)), including such paths held in a Pair,
Map or struct, and any read_*() call, which pastes file contents. Exempt: references that only reach
the output through write_*() (which renders a file path), defined(), length()
or size().

Known findings live in wdl-string-interpolation-allowlist.txt, one
"file<TAB>task<TAB>variable" per line. The check fails on any finding not in
the allowlist, and on allowlist entries that no longer match anything, so the
list can only shrink.

What this check does NOT catch:
  * argument injection through a safely tokenized option string (for example
    a user-supplied `tar --to-command=...`); the tokens are still passed to
    the tool, so trust in those inputs is a separate decision
  * secrets rendered into the script (they land in plaintext in the
    execution directory)
  * hostile names of File inputs (localized paths keep the basename, which can
    carry a sample name; File inputs themselves are not checked)
  * a second use of an already-allowlisted variable in the same task (the
    allowlist is keyed per variable, not per use)
  * taint: it does not know which values come from untrusted data, so
    prioritizing fixes still needs a human
The quoting context in the report ("unquoted", "double", ...) comes from a
per-line heuristic and is informational only; every context is flagged.

Usage (needs the miniwdl Python package):
    github_actions_ci/check-wdl-string-interpolation.py
    github_actions_ci/check-wdl-string-interpolation.py --write-allowlist
"""

import argparse
import bisect
import glob
import os
import re
import sys

import WDL

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ALLOWLIST = os.path.join(REPO, "github_actions_ci", "wdl-string-interpolation-allowlist.txt")
WDL_GLOBS = ("pipes/WDL/tasks/*.wdl", "pipes/WDL/workflows/*.wdl")

# functions whose result does not carry the text of their String arguments
OPAQUE_FUNCTIONS = {"defined", "length", "size"}


def is_stringy(t):
    if isinstance(t, WDL.Type.File) or isinstance(t, WDL.Type.Directory):
        return False
    if isinstance(t, WDL.Type.String):
        return True
    if isinstance(t, WDL.Type.Array):
        return is_stringy(t.item_type)
    if isinstance(t, WDL.Type.Map):
        return is_stringy(t.item_type[0]) or is_stringy(t.item_type[1])
    if isinstance(t, WDL.Type.Pair):
        return is_stringy(t.left_type) or is_stringy(t.right_type)
    if isinstance(t, WDL.Type.StructInstance) and t.members:
        return any(is_stringy(m) for m in t.members.values())
    return False


def is_pathy(t):
    if isinstance(t, (WDL.Type.File, WDL.Type.Directory)):
        return True
    if isinstance(t, WDL.Type.Array):
        return is_pathy(t.item_type)
    if isinstance(t, WDL.Type.Map):
        return is_pathy(t.item_type[0]) or is_pathy(t.item_type[1])
    if isinstance(t, WDL.Type.Pair):
        return is_pathy(t.left_type) or is_pathy(t.right_type)
    if isinstance(t, WDL.Type.StructInstance) and t.members:
        return any(is_pathy(m) for m in t.members.values())
    return False


def rendered_reads(expr):
    """Names of read_*() calls whose result (file contents) ends up in the rendered placeholder."""
    if isinstance(expr, WDL.Expr.Apply):
        if expr.function_name.startswith("write_") or expr.function_name in OPAQUE_FUNCTIONS:
            return set()
        if expr.function_name.startswith("read_"):
            return {expr.function_name + "()"}
    if isinstance(expr, WDL.Expr.IfThenElse):
        return rendered_reads(expr.consequent) | rendered_reads(expr.alternative)
    out = set()
    for child in expr.children:
        out |= rendered_reads(child)
    return out


def rendered_idents(expr):
    """Identifiers whose text can end up in the rendered placeholder."""
    if isinstance(expr, WDL.Expr.Apply):
        if expr.function_name.startswith("write_") or expr.function_name in OPAQUE_FUNCTIONS:
            return set()
    if isinstance(expr, WDL.Expr.IfThenElse):
        # the condition only selects a branch; its text is not rendered
        return rendered_idents(expr.consequent) | rendered_idents(expr.alternative)
    if isinstance(expr, WDL.Expr.Ident):
        return {expr.name.split(".")[0]}
    out = set()
    for child in expr.children:
        out |= rendered_idents(child)
    return out


def quote_context(before):
    """Shell quote state at the end of `before` (one line of text)."""
    q = None
    i = 0
    while i < len(before):
        c = before[i]
        if q is None:
            if c == "\\":
                i += 1
            elif c in "'\"":
                q = c
        elif q == "'" and c == "'":
            q = None
        elif q == '"':
            if c == "\\":
                i += 1
            elif c == '"':
                q = None
        i += 1
    return {None: "unquoted", "'": "single", '"': "double"}[q]


def scan_task(relpath, task):
    decls = list(task.inputs or []) + list(task.postinputs)
    stringy = {d.name for d in decls if is_stringy(d.type)}
    # a File/Directory declared from a String expression (e.g. File out = "~{name}.tsv") or from
    # file contents (e.g. File f = read_string(fofn)) is not localized: its path is that text, so
    # treat it as a String too. Same for Pair/Map/struct values holding such paths.
    changed = True
    while changed:
        changed = False
        for d in decls:
            if d.name not in stringy and d.expr is not None and is_pathy(d.type) \
                    and (rendered_idents(d.expr) & stringy or rendered_reads(d.expr)):
                stringy.add(d.name)
                changed = True

    text = ""
    placeholders = []
    for part in task.command.parts:
        if isinstance(part, str):
            text += part
        else:
            placeholders.append((len(text), part))
            text += "\x00"

    # line starts, and which lines sit inside a heredoc body
    lines = text.split("\n")
    starts, contexts = [], []
    heredoc_end = None
    pos = 0
    for line in lines:
        starts.append(pos)
        if heredoc_end is not None:
            if line.strip() == heredoc_end:
                contexts.append("shell")
                heredoc_end = None
            else:
                contexts.append("heredoc")
        else:
            contexts.append("shell")
            m = re.search(r"<<-?\s*(['\"]?)([A-Za-z_][A-Za-z0-9_]*)\1", line)
            if m and "<<<" not in line:
                heredoc_end = m.group(2)
        pos += len(line) + 1

    findings = []
    for offset, ph in placeholders:
        # read_*() in a command pastes file contents into the script
        names = (rendered_idents(ph.expr) & stringy) | rendered_reads(ph.expr)
        if not names:
            continue
        li = bisect.bisect_right(starts, offset) - 1
        before = lines[li][: offset - starts[li]]
        ctx = contexts[li]
        if ctx == "shell":
            ctx = quote_context(before)
        lineno = task.command.pos.line + text[:offset].count("\n")
        for name in sorted(names):
            findings.append((relpath, task.name, name, lineno, ctx))
    return findings


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--write-allowlist", action="store_true",
                    help="overwrite the allowlist with every current finding")
    args = ap.parse_args()

    findings = []
    for pattern in WDL_GLOBS:
        for path in sorted(glob.glob(os.path.join(REPO, pattern))):
            relpath = os.path.relpath(path, REPO)
            with open(path) as inf:
                if not re.search(r"^\s*task\s", inf.read(), re.M):
                    continue  # no task definitions here (loading imports is slow)
            doc = WDL.load(path)
            for task in doc.tasks:
                findings.extend(scan_task(relpath, task))

    keys = {(f, t, v) for f, t, v, _, _ in findings}

    if args.write_allowlist:
        with open(ALLOWLIST, "w") as out:
            out.write("# Known String interpolations in WDL task commands; see\n"
                      "# github_actions_ci/check-wdl-string-interpolation.py.\n"
                      "# Remove entries as they are fixed; never add new ones for new code.\n")
            for key in sorted(keys):
                out.write("\t".join(key) + "\n")
        print(f"wrote {len(keys)} entries to {os.path.relpath(ALLOWLIST, REPO)}")
        return 0

    allowed = set()
    if os.path.exists(ALLOWLIST):
        with open(ALLOWLIST) as inf:
            for n, line in enumerate(inf, 1):
                line = line.rstrip("\n")
                if line and not line.startswith("#"):
                    fields = tuple(line.split("\t"))
                    if len(fields) != 3:
                        print(f"{os.path.relpath(ALLOWLIST, REPO)}:{n}: expected 3 tab-separated "
                              f"fields (file, task, variable), got: {line!r}", file=sys.stderr)
                        return 2
                    allowed.add(fields)

    new = [f for f in findings if (f[0], f[1], f[2]) not in allowed]
    stale = sorted(allowed - keys)

    for f, t, v, lineno, ctx in new:
        print(f"{f}:{lineno}: task {t}: String '{v}' interpolated into command ({ctx})")
    for f, t, v in stale:
        print(f"{f}: task {t}: allowlist entry for '{v}' no longer matches; remove it from "
              f"{os.path.relpath(ALLOWLIST, REPO)}")

    if new or stale:
        print(f"\n{len(new)} new finding(s), {len(stale)} stale allowlist entr(ies). Pass String values "
              "through write_lines()/write_json() instead of splicing them into the script; see the "
              "header of this script for idioms.", file=sys.stderr)
        return 1
    print(f"ok: {len(findings)} known findings in allowlist, no new ones")
    return 0


if __name__ == "__main__":
    sys.exit(main())
