"""
读取所有场景的 AMOVA 结果 TSV，生成与 Arlequin 输出格式一致的 Markdown 表格。

Arlequin 的 AMOVA 表对每个方差分量各报告一个 P 值，且三个 P 值来自三套不同的
置换方案，因此这里把 P 值随各自的方差百分比一同呈现：

  Among Groups                    ← σ²a，P 来自置换「群体 → 组」（Φ_CT 检验）
  Among Populations within Groups ← σ²b，P 来自组内置换「个体 → 群体」（Φ_SC 检验）
  Within Populations              ← σ²c，P 来自全局置换「个体 → 群体」（F_ST 检验）
"""

import argparse
import logging
import math
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

log = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────────────
# 辅助函数
# ──────────────────────────────────────────────────────────────────────

def _load_scenarios(scenarios_path: str) -> list[dict]:
    """解析 scenarios.yaml，返回场景列表。"""
    with open(scenarios_path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    return cfg.get("scenarios", [])


def _fmt_pct(val: float) -> str:
    """格式化百分比：保留2位小数；NaN 显示为 '-'。"""
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "-"
    return f"{float(val):.2f}"


def _fmt_pvalue(val: float) -> str:
    """
    格式化 P 值：
    - P < 0.001 显示为 '< 0.001'
    - P < 0.05  保留5位小数
    - 否则保留4位小数
    """
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "-"
    v = float(val)
    if v < 0.001:
        return "< 0.001"
    if v < 0.05:
        return f"{v:.5f}"
    return f"{v:.4f}"


def _fmt_phi(val: float) -> str:
    """格式化 Φ 统计量：保留5位小数；NaN 显示为空字符串。"""
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return ""
    return f"{float(val):.5f}"


def _is_nan(val) -> bool:
    return val is None or (isinstance(val, float) and math.isnan(val))


def _fmt_pct_with_p(pct: float, pval: float) -> str:
    """方差百分比 + 其对应置换检验的 P 值，例如 "0.23 (P < 0.001)"。"""
    if _is_nan(pct):
        return "-"
    if _is_nan(pval):
        return _fmt_pct(pct)
    return f"{_fmt_pct(pct)} (P {'<' if float(pval) < 0.001 else '='} " \
           f"{_fmt_pvalue(pval).lstrip('< ')})"


def _build_row(label: str, result: dict) -> dict:
    """将单个场景结果转换为表格行字典。"""
    two_level = bool(result.get("two_level", True))
    n_pops = int(result.get("n_pops", 0))
    n_groups = int(result.get("n_groups", 1))
    nan = float("nan")

    # 三个层次：方差百分比与各自置换检验的 P 值一一对应
    if two_level or n_groups <= 1:
        col_among_groups = "-"
    else:
        col_among_groups = _fmt_pct_with_p(
            result.get("pct_among_groups", nan), result.get("p_phi_ct", nan))

    col_among_pops = _fmt_pct_with_p(
        result.get("pct_among_pops", nan),
        result.get("p_phi_sc", nan) if not two_level else result.get("p_phi_st", nan))
    col_within = _fmt_pct_with_p(
        result.get("pct_within_pops", nan), result.get("p_phi_st", nan))

    # Φ 统计量列
    parts = []
    if not two_level and n_groups > 1:
        if _fmt_phi(result.get("phi_ct", nan)):
            parts.append(f"Φ_CT: {_fmt_phi(result.get('phi_ct', nan))}")
        if _fmt_phi(result.get("phi_sc", nan)):
            parts.append(f"Φ_SC: {_fmt_phi(result.get('phi_sc', nan))}")
    if _fmt_phi(result.get("phi_st", nan)):
        parts.append(f"F_ST: {_fmt_phi(result.get('phi_st', nan))}")
    col_phi = "<br>".join(parts) if parts else "-"

    return {
        "Groupings": label,
        "Number of Populations": n_pops,
        "Number of Groups": n_groups,
        "Among Groups": col_among_groups,
        "Among Populations within Groups": col_among_pops,
        "Within Populations": col_within,
        "Φ-statistics": col_phi,
    }


def _rows_to_markdown(rows: list[dict]) -> str:
    """将行列表转换为 Markdown 表格字符串。"""
    if not rows:
        return ""

    headers = list(rows[0].keys())
    lines = []

    # 表头
    lines.append("| " + " | ".join(headers) + " |")
    # 分隔线
    sep = [":---" if h == "Groupings" else "---:" for h in headers]
    lines.append("| " + " | ".join(sep) + " |")
    # 数据行
    for row in rows:
        cells = [str(row.get(h, "")) for h in headers]
        lines.append("| " + " | ".join(cells) + " |")

    return "\n".join(lines)


# ──────────────────────────────────────────────────────────────────────
# 核心业务函数
# ──────────────────────────────────────────────────────────────────────

def run(
    results_dir: str,
    scenarios_path: str,
    output_md: str,
    output_tsv: str | None = None,
) -> None:
    """
    汇总所有场景结果，生成 Markdown 报告。

    Args:
        results_dir    — 场景结果目录（每个场景一个子目录，含 amova_result.tsv）
        scenarios_path — scenarios.yaml 文件路径
        output_md      — 输出 Markdown 文件路径
        output_tsv     — 可选；合并所有场景原始结果的 TSV 文件路径
    """
    log.info("读取场景配置: %s", scenarios_path)
    scenarios = _load_scenarios(scenarios_path)

    rows = []
    raw_frames = []
    missing = []

    for scenario in scenarios:
        name = scenario["name"]
        label = scenario.get("label", name)
        result_path = Path(results_dir) / name / "amova_result.tsv"

        if not result_path.exists():
            log.warning("场景 '%s' 结果文件不存在: %s", name, result_path)
            missing.append(name)
            continue

        df = pd.read_csv(result_path, sep="\t")
        if df.empty:
            log.warning("场景 '%s' 结果文件为空: %s", name, result_path)
            continue

        raw_frames.append(df)
        result = df.iloc[0].to_dict()
        rows.append(_build_row(label, result))
        log.info("已加载场景: %s（F_ST=%.5f，P=%s）",
                 label, float(result.get("phi_st", float("nan"))),
                 _fmt_pvalue(result.get("p_phi_st")))

    if not rows:
        raise ValueError("所有场景均无有效结果，无法生成报告")

    if missing:
        log.warning("以下场景结果缺失，未纳入报告: %s", missing)

    # 合并所有场景的原始结果（保留全部列与完整精度）
    if output_tsv:
        merged = pd.concat(raw_frames, ignore_index=True, sort=False)
        front = [c for c in ("name", "label") if c in merged.columns]
        merged = merged[front + [c for c in merged.columns if c not in front]]
        Path(output_tsv).parent.mkdir(parents=True, exist_ok=True)
        merged.to_csv(output_tsv, sep="\t", index=False)
        log.info("已生成合并结果表: %s（%d 行）", output_tsv, len(merged))

    # 生成 Markdown 内容
    md_table = _rows_to_markdown(rows)
    md_content = (
        "Table 1. AMOVA results based on different groups.\n\n"
        + md_table
        + "\n\nPercentages are the proportion of total molecular variance attributable "
          "to each hierarchical level. AMOVA follows Excoffier et al. (1992) as "
          "implemented in Arlequin: squared distances between haplotypes are the "
          "number of differing sites (pairwise difference), missing genotypes are "
          "handled by pairwise deletion, and each P value comes from its own "
          "permutation scheme — populations permuted among groups for Φ_CT, "
          "individuals permuted among populations within groups for Φ_SC, and "
          "individuals permuted among populations globally for F_ST.\n"
    )

    # 写入文件
    Path(output_md).parent.mkdir(parents=True, exist_ok=True)
    with open(output_md, "w", encoding="utf-8") as fh:
        fh.write(md_content)

    log.info("已生成 Markdown 报告: %s（%d 行）", output_md, len(rows))


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="汇总所有 AMOVA 场景结果，生成 Markdown 报告表格"
    )
    p.add_argument("--results-dir", required=True,
                   help="场景结果目录（各场景子目录含 amova_result.tsv）")
    p.add_argument("--scenarios", required=True,
                   help="scenarios.yaml 文件路径")
    p.add_argument("--output-md", required=True,
                   help="输出 Markdown 报告路径")
    p.add_argument("--output-tsv", default=None,
                   help="可选：合并所有场景原始结果的 TSV 输出路径")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    args = build_parser().parse_args(argv)
    run(
        results_dir=args.results_dir,
        scenarios_path=args.scenarios,
        output_md=args.output_md,
        output_tsv=args.output_tsv,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
