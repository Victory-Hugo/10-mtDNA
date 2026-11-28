#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""由原始 mtDNA 树文件生成单文件版 my_hapname.py（数据内嵌，无外部依赖）。

原始文件：
    1-PhyloTree-Build-17.2.json   PhyloTree Build 17.2
    2-Mitotree-20260601.json      Mitotree 20260601（含本研究并入的新单倍群）
    mitotree.tsv                  Mitotree 的 macro-haplogroup 注释表
    phylotree.tsv                 PhyloTree 的 macro-haplogroup 注释表（由 build_macro.py 生成）

macro 注释表在 --src 目录和本脚本所在目录中依次查找，缺失则该树不带 macro。

做法：把每棵树压成 {parent, level, mutations, macro} 的紧凑记录（lineage 可由
parent 链重建，不落盘），gzip 后 base64，写进 _template.py 的 @@EMBEDDED_DATA@@ 处。

用法:
    python build_my_hapname.py [--src 原始文件目录] [--out my_hapname.py]
"""

from __future__ import annotations

import argparse
import base64
import csv
import gzip
import json
import textwrap
from pathlib import Path

SOURCES = {
    "mitotree": {
        "json": "2-Mitotree-20260601.json",
        "tsv": "mitotree.tsv",
        "name": "Mitotree 20260601",
    },
    "phylotree17": {
        "json": "1-PhyloTree-Build-17.2.json",
        "tsv": "phylotree.tsv",
        "name": "PhyloTree Build 17.2",
    },
}

MARKER = "_DATA: dict[str, str] = {}  # @@EMBEDDED_DATA@@"


def find_tsv(name: str, src: Path) -> Path | None:
    """macro 注释表可能放在原始数据目录，也可能由 build_macro.py 生成在本项目里。"""
    for candidate in (src / name, Path(__file__).resolve().parent / name):
        if candidate.exists():
            return candidate
    return None


def build_payload(key: str, src: Path) -> dict:
    spec = SOURCES[key]
    raw = json.loads((src / spec["json"]).read_text(encoding="utf-8"))

    nodes: dict[str, dict] = {}
    for hg, rec in raw["haplogroups"].items():
        nodes[hg] = {
            "parent": rec.get("parent") or None,
            "level": rec.get("level"),
            "mutations": (rec.get("mutations") or "").split(),
        }

    tsv = find_tsv(spec["tsv"], src) if spec["tsv"] else None
    if tsv is None:
        if spec["tsv"]:
            print(f"  警告：找不到 {spec['tsv']}，{key} 将不带 macro-haplogroup")
    else:
        with tsv.open(encoding="utf-8", newline="") as fh:
            annotated = 0
            for row in csv.DictReader(fh, delimiter="\t"):
                node = nodes.get(row["Haplogroup"])
                if node is not None:
                    node["macro"] = row["Macro-Haplogroup-v2"]
                    node["macro_v1"] = row["Macro-Haplogroup-v1"]
                    annotated += 1
        # 根节点在 macro 表中不出现，其余节点都应有归类
        missing = [h for h, n in nodes.items() if "macro" not in n and n["parent"]]
        if missing:
            raise SystemExit(f"{key}: {len(missing)} 个节点缺 macro 标注，例如 {missing[:5]}")
        print(f"  {key}: 由 {tsv.name} 标注 {annotated} 个单倍群的 macro-haplogroup")

    roots = [hg for hg, n in nodes.items() if n["parent"] is None]
    dangling = [hg for hg, n in nodes.items() if n["parent"] and n["parent"] not in nodes]
    if dangling:
        raise SystemExit(f"{key}: {len(dangling)} 个节点的 parent 不存在，例如 {dangling[:5]}")
    if len(roots) != 1:
        raise SystemExit(f"{key}: 期望唯一根节点，实际得到 {roots}")

    return {
        "key": key,
        "name": spec["name"],
        "root": roots[0],
        "metadata": raw.get("metadata", {}),
        # PhyloTree 自带的旧写法纠正表，用作名称别名
        "aliases": raw.get("input_corrections", {}),
        "nodes": nodes,
    }


def encode(payload: dict) -> str:
    blob = json.dumps(payload, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return base64.b64encode(gzip.compress(blob, compresslevel=9)).decode("ascii")


def render_data_block(blobs: dict[str, str], counts: dict[str, int]) -> str:
    lines = ["_DATA: dict[str, str] = {"]
    for key, b64 in blobs.items():
        lines.append(f"    # {SOURCES[key]['name']}，{counts[key]} 个单倍群")
        lines.append(f'    "{key}": (')
        for chunk in textwrap.wrap(b64, 96):
            lines.append(f'        "{chunk}"')
        lines.append("    ),")
    lines.append("}")
    return "\n".join(lines)


def main() -> None:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--src", type=Path, default=here.parent,
                        help="原始 JSON/TSV 所在目录（默认为本项目的上级目录）")
    parser.add_argument("--template", type=Path, default=here / "_template.py")
    parser.add_argument("--out", type=Path, default=here / "my_hapname.py")
    args = parser.parse_args()

    blobs: dict[str, str] = {}
    counts: dict[str, int] = {}
    for key in SOURCES:
        payload = build_payload(key, args.src)
        blobs[key] = encode(payload)
        counts[key] = len(payload["nodes"])
        print(f"{key}: {counts[key]} 个单倍群 -> 内嵌 {len(blobs[key]) / 1e6:.2f} MB(base64)")

    template = args.template.read_text(encoding="utf-8")
    if MARKER not in template:
        raise SystemExit(f"模板 {args.template} 中找不到占位标记")
    out = template.replace(MARKER, render_data_block(blobs, counts))
    args.out.write_text(out, encoding="utf-8")
    print(f"已生成 {args.out}（{args.out.stat().st_size / 1e6:.2f} MB）")


if __name__ == "__main__":
    main()
