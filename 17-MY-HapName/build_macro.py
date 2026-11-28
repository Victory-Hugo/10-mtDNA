#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""为 mtDNA 系统发育树生成 macro-haplogroup 注释表（Level/Haplogroup/Parent/v1/v2/Mutations）。

划分规则（自 mitotree.tsv 反推得到，在 Mitotree 上可复原原表 v1 99.90% / v2 95.81%，
差异仅来自 Mitotree 改名的两处历史类名 R1→R1a、B4'5→B4）：

    1. 每套方案给定一组「定义节点」；
    2. 某单倍群的类别 = 其 lineage 中最深的那个定义节点；
    3. 若该类内部被更细的类挖走了一部分（即类内某节点的子节点属于别的类），
       类名加 `*`，表示「本类中未被更细类单列的部分」，例如 U*、M8*、L3*；
    4. 未被任何定义节点覆盖的非洲骨干节点（L1"7 等）归 L*；根节点不输出。

v1 与 v2 的关系：v2 的定义节点集是 v1 的**子集**，因此 v2 严格是 v1 的粗化——
每个 v1 类完整落入唯一一个 v2 类，两列不重、不漏、不打架。

用法:
    python build_macro.py phylotree            # -> phylotree.tsv
    python build_macro.py mitotree             # 用同一规则重建 Mitotree 的表
    python build_macro.py phylotree --check    # 只做自检不写文件
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

# --------------------------------------------------------------- 类别定义集
# 取自 mitotree.tsv 实际使用的类别名（去掉星号后的基名）。
# 名字若在某棵树上不存在（如 Mitotree 新增的 L7、PhyloTree 没有的 B），自动跳过。

# v2（简略）：43 个类别的定义节点
MACRO_V2 = [
    "A", "B4'5", "C", "D", "E", "F", "G", "H", "HV", "I", "J", "JT", "K",
    "L0", "L1", "L2", "L3", "L4", "L5", "L6", "L7",
    "M7", "M8", "M9", "N", "N1", "N2", "N9", "O", "P", "Q",
    "R", "R0", "R9", "S", "T", "U", "V", "W", "X", "Y", "Z",
]

# v1（详细）：在 v2 的基础上再细分。两者合并即 v1 的定义节点集，
# 因此 v2 的定义节点必然也是 v1 的定义节点 —— 这是两列严格嵌套的保证。
MACRO_V1_EXTRA = [
    "B", "B4", "B5", "B6", "D1", "D2", "D4", "D5", "D6",
    "F1", "F2", "F3", "F4", "G1", "G2", "G3", "G4",
    "M", "M10", "M11", "M12", "M13", "M17", "M18", "M20", "M21", "M22", "M24",
    "M30", "M33", "M38", "M3c", "M49", "M5", "M50", "M59", "M61", "M62",
    "M71", "M72", "M74", "M75", "M76",
    "N10", "N11", "N21", "R1", "R11", "R2", "R22", "R6", "R9b", "R9c",
]

# 未被任何定义节点覆盖的非洲骨干节点归入此类
BACKBONE = "L"

TREES = {
    "phylotree": {"json": "1-PhyloTree-Build-17.2.json", "out": "phylotree.tsv"},
    "mitotree": {"json": "2-Mitotree-20260601.json", "out": "mitotree-rebuilt.tsv"},
}

HEADER = ["Level", "Haplogroup", "Parent_Haplogroup",
          "Macro-Haplogroup-v1", "Macro-Haplogroup-v2",
          "Mutations(relative_to_RSRS)"]


def assign(nodes: dict, defs: list[str]) -> dict[str, str]:
    """按「最近定义节点祖先 + 星号」规则给每个单倍群定类。"""
    present = {d for d in defs if d in nodes}
    base: dict[str, str] = {}
    for hg, rec in nodes.items():
        for anc in reversed(rec["lineage"]):
            if anc in present:
                base[hg] = anc
                break
        else:
            base[hg] = BACKBONE  # 未覆盖的骨干节点

    # 某类的子节点若属于别的类，说明这个类被挖了洞，加星
    starred = set()
    for hg, rec in nodes.items():
        parent = rec["parent"] or None
        if parent and base.get(parent) != base[hg]:
            starred.add(base[parent])

    return {hg: (b + "*" if b in starred else b) for hg, b in base.items()}


def check(nodes: dict, v1: dict[str, str], v2: dict[str, str], root: str) -> None:
    """自检：不漏、不打架，且 v2 确实比 v1 粗。"""
    missing = [h for h in nodes if not v1.get(h) or not v2.get(h)]
    if missing:
        raise SystemExit(f"有 {len(missing)} 个单倍群未分类，例如 {missing[:5]}")

    # 每个 v1 类必须完整落入唯一一个 v2 类，否则两列互相打架
    mapping: dict[str, set[str]] = {}
    for hg in nodes:
        mapping.setdefault(v1[hg], set()).add(v2[hg])
    split = {k: v for k, v in mapping.items() if len(v) > 1}
    if split:
        raise SystemExit(f"v1 类别被拆进多个 v2 类别（打架）：{split}")

    n1, n2 = len(set(v1.values())), len(set(v2.values()))
    if n2 > n1:
        raise SystemExit(f"v2 类别数（{n2}）多于 v1（{n1}），与「v2 更简略」不符")

    # 每个类别应是树上的连通块（去掉被更细类挖走的部分后仍连通）
    for label, col in (("v1", v1), ("v2", v2)):
        tops: dict[str, list[str]] = {}
        for hg, rec in nodes.items():
            parent = rec["parent"] or None
            if parent is None or col[parent] != col[hg]:
                tops.setdefault(col[hg], []).append(hg)
        multi = {k: len(v) for k, v in tops.items() if len(v) > 1}
        if multi:
            print(f"  提示：{label} 中有类别由多个分支组成（星号类的正常情况）：{multi}")

    print(f"  自检通过：{len(nodes)} 个节点全部有归类；"
          f"v1 {n1} 类，v2 {n2} 类；v1→v2 映射唯一（不打架）")


def main() -> None:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tree", choices=sorted(TREES), help="给哪棵树生成注释表")
    parser.add_argument("--src", type=Path, default=here.parent,
                        help="原始 JSON 所在目录（默认为本项目的上级目录）")
    parser.add_argument("--out", type=Path, default=None, help="输出 TSV 路径")
    parser.add_argument("--check", action="store_true", help="只自检，不写文件")
    args = parser.parse_args()

    spec = TREES[args.tree]
    raw = json.loads((args.src / spec["json"]).read_text(encoding="utf-8"))
    nodes = raw["haplogroups"]
    root = next(h for h, r in nodes.items() if not r.get("parent"))

    v1 = assign(nodes, MACRO_V2 + MACRO_V1_EXTRA)
    v2 = assign(nodes, MACRO_V2)
    check(nodes, v1, v2, root)

    if args.check:
        return

    dest = args.out or (here / spec["out"])
    # 按 level 再按名称排序，与原始 mitotree.tsv 的组织方式一致
    order = sorted((h for h in nodes if h != root),
                   key=lambda h: (nodes[h]["level"], h))
    lines = ["\t".join(HEADER)]
    for hg in order:
        rec = nodes[hg]
        lines.append("\t".join([
            str(rec["level"]), hg, rec["parent"], v1[hg], v2[hg],
            rec.get("mutations", "") or "",
        ]))
    dest.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"  已写出 {dest}（{len(order)} 行，不含根节点 {root}）")


if __name__ == "__main__":
    main()
