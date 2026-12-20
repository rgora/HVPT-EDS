#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Doxygen INPUT_FILTER for the Markdown pages: GitHub math -> Doxygen math.

The pages in docs/ are written for GitHub (they render there as they are); Doxygen reads them through this
filter.  ```math blocks and $$...$$ become \\f[ ... \\f], inline $...$ becomes \\f$ ... \\f$.  Code blocks
and code spans are left alone.  Python sources pass through unchanged.
"""
import re
import sys

INLINE = re.compile(r"(?<![\\$])\$(?!\$)([^$\n]+?)(?<!\\)\$(?!\$)")


def inline_math(line):
    parts = re.split(r"(`[^`]*`)", line)          # keep code spans as they are
    return "".join(p if p.startswith("`") else INLINE.sub(r"\\f$\1\\f$", p) for p in parts)


def convert(text):
    out, fence, in_math = [], None, False         # fence: "math", "```" or "~~~" while inside a block
    for line in text.splitlines():
        s = line.strip()
        if fence == "math":
            if s.startswith("```"):
                out.append("\\f]")
                fence = None
            else:
                out.append(line)
        elif fence:
            out.append(line)
            if s.startswith(fence):
                fence = None
        elif s == "```math":
            out.append("\\f[")
            fence = "math"
        elif s.startswith(("```", "~~~")):
            out.append(line)
            fence = s[:3]
        elif s == "$$":
            out.append("\\f]" if in_math else "\\f[")
            in_math = not in_math
        else:
            out.append(line if in_math else inline_math(line))
    return "\n".join(out) + "\n"

if __name__ == "__main__":
    path = sys.argv[1]
    text = open(path, encoding="utf-8").read()
    sys.stdout.write(convert(text) if path.endswith(".md") else text)
