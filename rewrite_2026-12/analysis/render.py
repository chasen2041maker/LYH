# -*- coding: utf-8 -*-
"""Assemble the manuscript parts, resolve [@key] citations to numbers, inject tables.

usage: render.py OUT.md
"""
import io, json, re, sys, os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

PARTS = [
    "part_front.md",
    "part_intro.md",
    "part_results.md",
    "part_discussion.md",
    "part_methods.md",
    "part_appendix.md",
    "__REFS__",
    "part_supp.md",
]

CIT = re.compile(r"\[(@[A-Za-z0-9_]+(?:\s*[;,]\s*@?[A-Za-z0-9_]+)*)\]")


def load_tables(path):
    """Split tables.md into {'表 1': markdown, ...} keyed by its '### ' headings."""
    if not os.path.exists(path):
        return {}
    text = io.open(path, encoding="utf-8").read()
    out, key, buf = {}, None, []
    for line in text.split("\n"):
        m = re.match(r"^###\s+((?:表|补充表)\s*\S+)", line)
        if m:
            if key:
                out[key] = "\n".join(buf).strip()
            key = m.group(1).replace("　", " ").strip()
            buf = [line]
        elif key:
            buf.append(line)
    if key:
        out[key] = "\n".join(buf).strip()
    return out


def main():
    out_path = sys.argv[1]
    assert out_path.endswith(".md"), "refusing to write a non-.md output"
    bib = json.load(io.open(os.path.join(HERE, "bib.json"), encoding="utf-8"))
    tables = load_tables(os.path.join(HERE, "tables.md"))

    order, unknown = [], set()

    def number(key):
        if key not in bib:
            unknown.add(key)
            return None
        if key not in order:
            order.append(key)
        return order.index(key) + 1

    def collapse(nums):
        nums = sorted(set(n for n in nums if n))
        if not nums:
            return ""
        runs, start, prev = [], nums[0], nums[0]
        for n in nums[1:]:
            if n == prev + 1:
                prev = n
                continue
            runs.append((start, prev))
            start = prev = n
        runs.append((start, prev))
        parts = []
        for a, b in runs:
            if a == b:
                parts.append(str(a))
            elif b == a + 1:
                parts.append("%d,%d" % (a, b))
            else:
                parts.append("%d-%d" % (a, b))
        return ",".join(parts)

    def sub_cit(m):
        keys = [k.strip().lstrip("@") for k in re.split(r"[;,]", m.group(1))]
        s = collapse([number(k) for k in keys])
        return "[%s]" % s if s else ""

    missing_tables = []

    def sub_table(m):
        name = m.group(1).replace("　", " ").strip()
        if name in tables:
            return tables[name]
        missing_tables.append(name)
        return "<!-- missing table: %s -->" % name

    chunks = []
    for part in PARTS:
        if part == "__REFS__":
            chunks.append("__REFS_PLACEHOLDER__")
            continue
        p = os.path.join(HERE, part)
        text = io.open(p, encoding="utf-8").read().rstrip() + "\n"
        text = CIT.sub(sub_cit, text)
        text = re.sub(r"\{\{TABLE:([^}]+)\}\}", sub_table, text)
        chunks.append(text)

    doc = "\n\n".join(chunks)

    refs = ["## 参考文献", ""]
    for i, key in enumerate(order, 1):
        e = bib[key]
        url = e.get("url", "")
        line = "%d. %s" % (i, e["citation"])
        if url:
            line += " [原文](%s)" % url
        refs.append(line)
    doc = doc.replace("__REFS_PLACEHOLDER__", "\n".join(refs) + "\n")

    io.open(out_path, "w", encoding="utf-8").write(doc)

    unused = [k for k in bib if k not in order]
    print("引用 %d 条；未使用 %d 条" % (len(order), len(unused)))
    if unknown:
        print("  未知键：", ", ".join(sorted(unknown)))
    if missing_tables:
        print("  缺表：", ", ".join(sorted(set(missing_tables))))
    if unused:
        print("  未使用：", ", ".join(unused))
    print("written:", out_path)


if __name__ == "__main__":
    main()
