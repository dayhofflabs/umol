#!/usr/bin/env python3
"""Antigravity Stop hook: audit non-test symbol additions and mechanical AGENTS.md rules.

Read-only with respect to git and the workspace. Runs when the agent finishes a turn
(`terminationReason == "NO_TOOL_CALL"`, `continuationActive == false`) and edited
non-test Rust or Python source files in this repository during that turn.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path
import re
import subprocess
import sys

REPO_ROOT = Path(__file__).resolve().parents[2]

EXCLUDED_PATH_PARTS = frozenset(
    {
        ".agents",
        ".claude",
        ".venv",
        "benches",
        "examples",
        "fuzz",
        "materials",
        "scratch",
        "target",
        "tests",
        "vendor",
    }
)

RUST_ITEM_RE = re.compile(
    r"^\s*"
    r"(?:(?P<vis>pub(?:\s*\([^)]*\))?)\s+)?"
    r"(?:(?:default|const|async|unsafe)\s+)*"
    r"(?:extern(?:\s+\"[^\"]*\")?\s+)?"
    r"(?P<kind>fn|struct|enum|trait|type|mod)\s+"
    r"(?P<name>[A-Za-z_][A-Za-z0-9_]*)\b"
)

PY_ITEM_RE = re.compile(
    r"^\s*(?:async\s+)?(?P<kind>class|def)\s+(?P<name>[A-Za-z_][A-Za-z0-9_]*)\b"
)

DISCUSSION_CITE_RE = re.compile(
    r"(?:discussion/|discussion\s+doc(?:ument)?s?\b|\bdoc\s+\d{2,4}\b)",
    re.IGNORECASE,
)

CFG_TEST_RE = re.compile(r"#\s*\[\s*cfg\s*\([^]]*\btest\b[^]]*\)\s*\]")
IMPL_START_RE = re.compile(r"^\s*(?:unsafe\s+)?impl\b")


@dataclass(frozen=True)
class SymbolInfo:
    rel_path: str
    line: int
    vis: str
    kind: str
    name: str

    def format_bullet(self) -> str:
        return f"- `{self.rel_path}:{self.line}`: `{self.vis} {self.kind} {self.name}`"


def unwrap_arg(value: object) -> str | None:
    if not isinstance(value, str):
        return None
    if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
        try:
            decoded = json.loads(value)
            if isinstance(decoded, str):
                return decoded
        except json.JSONDecodeError:
            pass
    return value


def is_non_test_source(path: Path) -> bool:
    try:
        rel = path.resolve().relative_to(REPO_ROOT)
    except ValueError:
        return False
    if path.suffix not in (".rs", ".py"):
        return False
    if any(part in EXCLUDED_PATH_PARTS for part in rel.parts):
        return False
    name = path.name
    if path.suffix == ".rs" and (name == "tests.rs" or name.endswith("_tests.rs")):
        return False
    if path.suffix == ".py" and (name.startswith("test_") or name.endswith("_test.py")):
        return False
    return True


def is_forbidden_mod_rs(path: Path) -> bool:
    try:
        rel = path.resolve().relative_to(REPO_ROOT)
    except ValueError:
        return False
    if path.name != "mod.rs":
        return False
    return not any(part in EXCLUDED_PATH_PARTS for part in rel.parts)


def strip_rust_comments_and_strings(line: str, state: dict[str, int]) -> str:
    """Return code-only characters for brace tracking across lines."""
    out: list[str] = []
    i = 0
    n = len(line)
    while i < n:
        block_depth = state["block_comment"]
        raw_hashes = state["raw_string"]

        if block_depth > 0:
            if line.startswith("/*", i):
                state["block_comment"] += 1
                i += 2
            elif line.startswith("*/", i):
                state["block_comment"] -= 1
                i += 2
            else:
                i += 1
            continue

        if raw_hashes >= 0:
            if line[i] == '"' and line[i + 1 : i + 1 + raw_hashes] == "#" * raw_hashes:
                state["raw_string"] = -1
                i += 1 + raw_hashes
            else:
                i += 1
            continue

        if state["in_string"]:
            if line[i] == "\\":
                i += 2
            elif line[i] == '"':
                state["in_string"] = 0
                i += 1
            else:
                i += 1
            continue

        if line.startswith("//", i):
            break
        if line.startswith("/*", i):
            state["block_comment"] += 1
            i += 2
            continue
        if line[i] == "r":
            prev_is_ident = i > 0 and (line[i - 1].isalnum() or line[i - 1] == "_")
            prev_is_raw_prefix = (
                i > 0
                and line[i - 1] in ("b", "c")
                and (i == 1 or not (line[i - 2].isalnum() or line[i - 2] == "_"))
            )
            if not prev_is_ident or prev_is_raw_prefix:
                j = i + 1
                while j < n and line[j] == "#":
                    j += 1
                if j < n and line[j] == '"':
                    state["raw_string"] = j - (i + 1)
                    i = j + 1
                    continue
        if line[i] == '"':
            state["in_string"] = 1
            i += 1
            continue
        if line[i] == "'":
            # Char literal (e.g. 'a', '\n', '\x7f', '\u{1234}') vs lifetime ('a).
            if i + 2 < n and line[i + 1] == "\\":
                close = line.find("'", i + 2)
                if close != -1 and close - i <= 12:
                    i = close + 1
                    continue
            elif i + 2 < n and line[i + 2] == "'":
                i += 3
                continue
        out.append(line[i])
        i += 1
    return "".join(out)


def classify_rust_lines(lines: list[str]) -> tuple[set[int], set[int]]:
    """Return 1-based line sets for #[cfg(test)] items and trait `impl ... for ...` bodies."""
    test_lines: set[int] = set()
    trait_impl_lines: set[int] = set()

    lex_state = {"block_comment": 0, "raw_string": -1, "in_string": 0}
    brace_depth = 0

    pending_cfg_test = False
    cfg_test_depth: int | None = None

    in_impl_header = False
    impl_header_parts: list[str] = []
    trait_impl_depth: int | None = None

    for lineno, raw_line in enumerate(lines, start=1):
        code = strip_rust_comments_and_strings(raw_line, lex_state)
        stripped = code.strip()

        if cfg_test_depth is not None:
            test_lines.add(lineno)
        elif CFG_TEST_RE.search(code):
            pending_cfg_test = True
            test_lines.add(lineno)
        elif pending_cfg_test:
            test_lines.add(lineno)

        if trait_impl_depth is not None:
            trait_impl_lines.add(lineno)
        elif not in_impl_header and cfg_test_depth is None and IMPL_START_RE.match(code):
            in_impl_header = True
            impl_header_parts = []

        if in_impl_header:
            before_brace = code.split("{", 1)[0]
            impl_header_parts.append(before_brace)

        for ch in code:
            if ch == "{":
                brace_depth += 1
                if pending_cfg_test and cfg_test_depth is None:
                    cfg_test_depth = brace_depth
                    pending_cfg_test = False
                if in_impl_header:
                    header_text = " ".join(impl_header_parts)
                    header_before_where = re.split(r"\bwhere\b", header_text, maxsplit=1)[0]
                    if re.search(r"\bfor\b", header_before_where):
                        trait_impl_depth = brace_depth
                        trait_impl_lines.add(lineno)
                    in_impl_header = False
                    impl_header_parts = []
            elif ch == "}":
                if cfg_test_depth is not None and brace_depth == cfg_test_depth:
                    cfg_test_depth = None
                if trait_impl_depth is not None and brace_depth == trait_impl_depth:
                    trait_impl_depth = None
                brace_depth = max(0, brace_depth - 1)
            elif ch == ";":
                if pending_cfg_test and cfg_test_depth is None and not stripped.startswith("#["):
                    pending_cfg_test = False
                if in_impl_header:
                    in_impl_header = False
                    impl_header_parts = []

    return test_lines, trait_impl_lines


def normalize_vis(vis: str | None) -> str:
    if not vis:
        return "private"
    return re.sub(r"\s+", "", vis)


def parse_item_from_line(line: str, suffix: str) -> tuple[str, str, str] | None:
    if suffix == ".rs":
        stripped = line.lstrip()
        if stripped.startswith(("//", "/*", "*")):
            return None
        match = RUST_ITEM_RE.match(line)
        if not match:
            return None
        return (normalize_vis(match.group("vis")), match.group("kind"), match.group("name"))
    if suffix == ".py":
        stripped = line.lstrip()
        if stripped.startswith("#"):
            return None
        match = PY_ITEM_RE.match(line)
        if not match:
            return None
        name = match.group("name")
        if name.startswith("__") and name.endswith("__"):
            return None
        vis = "private" if name.startswith("_") else "pub"
        return (vis, match.group("kind"), name)
    return None


def extract_comment_citations(lines: list[str], suffix: str) -> Counter[str]:
    citations: Counter[str] = Counter()
    prefix = "//" if suffix == ".rs" else "#"
    for raw in lines:
        stripped = raw.strip()
        if stripped.startswith(prefix) and DISCUSSION_CITE_RE.search(stripped):
            citations[stripped] += 1
    return citations


def scan_current_file(path: Path) -> tuple[dict[tuple[str, str, str], int], set[str]]:
    """Return non-test, non-trait-impl items mapped to line number, plus non-test comment citations."""
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    if path.suffix == ".rs":
        test_lines, trait_impl_lines = classify_rust_lines(lines)
    else:
        test_lines, trait_impl_lines = set(), set()

    items: dict[tuple[str, str, str], int] = {}
    citations: set[str] = set()
    comment_prefix = "//" if path.suffix == ".rs" else "#"

    for lineno, line in enumerate(lines, start=1):
        if lineno in test_lines:
            continue
        stripped = line.strip()
        if stripped.startswith(comment_prefix) and DISCUSSION_CITE_RE.search(stripped):
            citations.add(stripped)
        if lineno in trait_impl_lines:
            continue
        parsed = parse_item_from_line(line, path.suffix)
        if parsed is not None:
            items.setdefault(parsed, lineno)
    return items, citations


def read_current_turn_from_transcript(
    transcript_path: Path,
) -> tuple[dict[Path, list[tuple[str, str]]], str]:
    """Return per-file (removed_text, added_text) pairs and the final assistant reply for this turn."""
    full_path = transcript_path.with_name("transcript_full.jsonl")
    source_path = full_path if full_path.exists() else transcript_path
    if not source_path.exists():
        return {}, ""

    # Read backwards in chunks until the last USER_INPUT entry is included.
    chunk_size = 512 * 1024
    file_size = source_path.stat().st_size
    offset = file_size
    chunks: list[bytes] = []
    entries: list[dict[str, object]] = []

    with source_path.open("rb") as fh:
        while offset > 0:
            read_size = min(chunk_size, offset)
            offset -= read_size
            fh.seek(offset)
            chunks.append(fh.read(read_size))
            data = b"".join(reversed(chunks)).decode("utf-8", errors="replace")
            raw_lines = data.splitlines()
            if offset > 0 and raw_lines:
                raw_lines = raw_lines[1:]
            parsed: list[dict[str, object]] = []
            last_user_idx = -1
            for line in raw_lines:
                if not line.strip():
                    continue
                try:
                    obj = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if obj.get("type") == "USER_INPUT":
                    last_user_idx = len(parsed)
                parsed.append(obj)
            if last_user_idx != -1 or offset == 0:
                entries = parsed[last_user_idx + 1 :] if last_user_idx != -1 else parsed
                break

    edits_by_file: dict[Path, list[tuple[str, str]]] = {}
    final_reply = ""
    for entry in entries:
        if entry.get("type") != "PLANNER_RESPONSE":
            continue
        content = entry.get("content")
        if isinstance(content, str) and content.strip():
            final_reply = content
        tool_calls = entry.get("tool_calls")
        if not isinstance(tool_calls, list):
            continue
        for tc in tool_calls:
            if not isinstance(tc, dict):
                continue
            name = tc.get("name")
            args = tc.get("args")
            if not isinstance(args, dict):
                continue
            raw_path = unwrap_arg(args.get("Path"))
            if not raw_path:
                continue
            path = Path(raw_path)
            if name == "edit_file":
                target = unwrap_arg(args.get("Target")) or ""
                replacement = unwrap_arg(args.get("Replacement")) or ""
                edits_by_file.setdefault(path, []).append((target, replacement))
            elif name == "write_file":
                body = unwrap_arg(args.get("Content")) or ""
                edits_by_file.setdefault(path, []).append(("", body))

    return edits_by_file, final_reply


def audit_edits(
    edits_by_file: dict[Path, list[tuple[str, str]]],
) -> tuple[list[SymbolInfo], list[str]]:
    new_symbols: list[SymbolInfo] = []
    violations: list[str] = []

    for path, pairs in sorted(edits_by_file.items(), key=lambda kv: str(kv[0])):
        if not path.exists():
            continue
        if is_forbidden_mod_rs(path):
            rel = str(path.resolve().relative_to(REPO_ROOT))
            violations.append(f"Forbidden `mod.rs` path (`AGENTS.md` requires `module.rs`): `{rel}`")
        if not is_non_test_source(path):
            continue

        rel = str(path.resolve().relative_to(REPO_ROOT))
        current_items, current_citations = scan_current_file(path)

        removed_items: Counter[tuple[str, str, str]] = Counter()
        added_items: Counter[tuple[str, str, str]] = Counter()
        removed_cites: Counter[str] = Counter()
        added_cites: Counter[str] = Counter()

        for removed_text, added_text in pairs:
            rem_lines = removed_text.splitlines()
            add_lines = added_text.splitlines()
            for line in rem_lines:
                parsed = parse_item_from_line(line, path.suffix)
                if parsed is not None:
                    removed_items[parsed] += 1
            for line in add_lines:
                parsed = parse_item_from_line(line, path.suffix)
                if parsed is not None:
                    added_items[parsed] += 1
            removed_cites.update(extract_comment_citations(rem_lines, path.suffix))
            added_cites.update(extract_comment_citations(add_lines, path.suffix))

        net_added = added_items - removed_items
        for sig in sorted(net_added.keys(), key=lambda s: current_items.get(s, 10**9)):
            lineno = current_items.get(sig)
            if lineno is not None:
                vis, kind, name = sig
                new_symbols.append(SymbolInfo(rel, lineno, vis, kind, name))

        net_cites = added_cites - removed_cites
        for cite in sorted(net_cites.keys()):
            if cite in current_citations:
                violations.append(
                    f"Discussion document cited in source comment (`{rel}`): `{cite}`"
                )

    return new_symbols, violations


def audit_git_working_tree() -> tuple[list[SymbolInfo], list[str]]:
    """Standalone read-only audit of current uncommitted git diff + untracked files."""
    diff_proc = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "diff", "--unified=0", "--", "*.rs", "*.py"],
        capture_output=True,
        text=True,
        check=False,
    )
    edits_by_file: dict[Path, list[tuple[str, str]]] = {}
    current_path: Path | None = None
    rem_buf: list[str] = []
    add_buf: list[str] = []

    def flush() -> None:
        if current_path is not None and (rem_buf or add_buf):
            edits_by_file.setdefault(current_path, []).append(
                ("\n".join(rem_buf), "\n".join(add_buf))
            )
            rem_buf.clear()
            add_buf.clear()

    for line in diff_proc.stdout.splitlines():
        if line.startswith("+++ b/"):
            flush()
            current_path = REPO_ROOT / line[6:]
        elif line.startswith("---") or line.startswith("@@"):
            continue
        elif line.startswith("+") and not line.startswith("+++"):
            add_buf.append(line[1:])
        elif line.startswith("-") and not line.startswith("---"):
            rem_buf.append(line[1:])
    flush()

    untracked_proc = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "ls-files", "--others", "--exclude-standard", "--", "*.rs", "*.py"],
        capture_output=True,
        text=True,
        check=False,
    )
    for rel in untracked_proc.stdout.splitlines():
        rel = rel.strip()
        if not rel:
            continue
        path = REPO_ROOT / rel
        if path.exists():
            edits_by_file.setdefault(path, []).append(
                ("", path.read_text(encoding="utf-8", errors="replace"))
            )

    return audit_edits(edits_by_file)


def symbol_reported(name: str, reply: str) -> bool:
    return bool(re.search(rf"\b{re.escape(name)}\b", reply))


def run_stop_hook() -> dict[str, str]:
    try:
        payload = json.load(sys.stdin)
    except Exception:
        return {"decision": "stop"}

    if not isinstance(payload, dict):
        return {"decision": "stop"}
    if payload.get("terminationReason") != "NO_TOOL_CALL":
        return {"decision": "stop"}
    if payload.get("continuationActive"):
        return {"decision": "stop"}

    raw_transcript = payload.get("transcriptPath")
    if not isinstance(raw_transcript, str) or not raw_transcript:
        return {"decision": "stop"}

    edits_by_file, final_reply = read_current_turn_from_transcript(Path(raw_transcript))
    if not edits_by_file:
        return {"decision": "stop"}

    new_symbols, violations = audit_edits(edits_by_file)
    unreported = [sym for sym in new_symbols if not symbol_reported(sym.name, final_reply)]

    if not violations and not unreported:
        return {"decision": "stop"}

    parts: list[str] = ["Stop hook audit found items to reconcile before finishing:"]
    if violations:
        parts.append("\nHard AGENTS.md violations (fix before finishing):")
        parts.extend(f"- {v}" for v in violations)
    if unreported:
        parts.append(
            "\nAdded/renamed/re-scoped non-test symbols not accounted for in your reply:"
        )
        parts.extend(sym.format_bullet() for sym in unreported)
        parts.append(
            "\nBefore finishing: remove any unnecessary glue helper or retired name/shape, "
            "check every new role/type suffix and term for parsimony against "
            "`docs/development/nomenclature.md`, and include a compact Symbol Diff listing "
            "each remaining item with a one-line reason."
        )

    return {"decision": "continue", "reason": "\n".join(parts)}


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit non-test symbol additions.")
    parser.add_argument(
        "--git-diff",
        action="store_true",
        help="Run standalone read-only audit against uncommitted git diff.",
    )
    args = parser.parse_args()

    if args.git_diff:
        symbols, violations = audit_git_working_tree()
        if violations:
            print("Violations:")
            for v in violations:
                print(f"  - {v}")
        if symbols:
            print("Added/renamed/re-scoped non-test symbols:")
            for s in symbols:
                print(f"  {s.format_bullet()}")
        if not violations and not symbols:
            print("Clean (no added/renamed non-test symbols or violations).")
        return 0

    result = run_stop_hook()
    json.dump(result, sys.stdout)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
