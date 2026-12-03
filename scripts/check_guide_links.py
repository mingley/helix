#!/usr/bin/env python3
"""Check local Markdown links in the repository's entry guides, using only the standard library."""

import argparse
from functools import cache
from html import unescape
from pathlib import Path
import re
import sys
import unicodedata
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
GUIDES = ("README.md", "research/README.md", "docs/architecture.md",
          "research/atlas-adjacency/README.md")

FENCE = re.compile(r"^ {0,3}(`{3,}|~{3,})(.*)$")
CODE_SPAN = re.compile(r"(?<!`)(`+)(?!`)(.*?)\1(?!`)", re.DOTALL)
# Inline destinations and reference definitions. Bare paths may contain escaped
# punctuation or a parenthesized component. Angle brackets permit spaces.
LINK = re.compile(
    r"(?:\]\(\s*|^ {0,3}\[(?:\\.|[^\]\n])+\]:[ \t]*)"
    r"(?:<([^>\n]+)>|((?:\\.|[^\\()\s]|\((?:\\.|[^\\()\s])*\))+))", re.MULTILINE)
HEADING = re.compile(r"^ {0,3}#{1,6}(?:[ \t]+|$)(.*)$")
SETEXT = re.compile(r"^ {0,3}(?:=+|-+)[ \t]*$")
HTML_ANCHOR = re.compile(r"""<(?:a|span)\b[^>]*\b(?:id|name)=["']([^"']+)["']""", re.I)


@cache
def prose(path):
    lines = []
    fence = None
    for line in path.read_text(encoding="utf-8").splitlines():
        match = FENCE.match(line)
        if fence is None:
            if not match:
                lines.append(line)
                continue
            fence = match[1]
        elif match and match[1].startswith(fence) and not match[2].strip():
            fence = None
        lines.append("")  # Preserve source line numbers.
    return "\n".join(lines)


def slug(title):
    title = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", title)
    title = unescape(re.sub(r"<[^>]+>", "", title)).strip().lower()
    return "".join(c for c in title if c in "_-" or unicodedata.category(c)[0] not in "CPS").replace(" ", "-")


@cache
def anchors(path):
    body = prose(path)
    used = set()
    lines = body.splitlines()
    for i, line in enumerate(lines):
        atx = HEADING.match(line)
        if atx:
            title = re.sub(r"[ \t]+#+[ \t]*$", "", atx[1])
        elif i and lines[i - 1].strip() and SETEXT.fullmatch(line):
            title = lines[i - 1]
        else:
            continue
        stem = slug(title)
        anchor = stem
        suffix = 0
        while anchor in used:
            suffix += 1
            anchor = f"{stem}-{suffix}"
        used.add(anchor)
    return used | set(HTML_ANCHOR.findall(body))


def broken(source, destination):
    url = urlsplit(re.sub(r"\\([()\\ ])", r"\1", destination))
    if url.scheme or url.netloc:
        return False
    name = unquote(url.path)
    target = source
    if name.startswith("/"):
        target = ROOT / name.lstrip("/")
    elif name:
        target = source.parent / name
    if not target.exists():
        return True
    if not url.fragment:
        return False
    if target.is_dir():
        target = target / "README.md"
        if not target.is_file():
            return True
    if target.suffix.lower() in (".md", ".markdown"):
        return unquote(url.fragment) not in anchors(target.resolve())
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("guides", nargs="*", default=GUIDES, help="paths relative to the repository root")
    guides = parser.parse_args().guides
    problems = []
    for guide in guides:
        source = (ROOT / guide).resolve()
        if not source.is_file():
            problems.append(f"{guide}: missing guide")
            continue
        # A code span can contain link-looking text, including newlines.
        body = CODE_SPAN.sub(lambda m: "\n" * m[0].count("\n"), prose(source))
        for match in LINK.finditer(body):
            destination = match[1] or match[2]
            if broken(source, destination):
                line = body.count("\n", 0, match.start()) + 1
                problems.append(f"{guide}:{line}: unresolved local link {destination}")
    if problems:
        print("\n".join(problems), file=sys.stderr)
        return 1
    print(f"Checked local links in {len(guides)} guides.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
