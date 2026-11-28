#!/usr/bin/env bash
set -euo pipefail

#! conda create -n haplocheck -c bioconda -c conda-forge haplocheck=1.3.3 openjdk -y
#
# haplocheck：基于线粒体异质性检测样本污染 / 混样。
# https://github.com/genepi/haplocheck
#
# 用法：
#   1-haplocheck.sh --in <VCF 或含 VCF 的目录> --out <输出目录> [选项]
#
# 示例：
#   # 单个 VCF
#   1-haplocheck.sh --in cohort.vcf.gz --out ./output
#
#   # 目录内所有 *.vcf.gz 逐个运行并汇总（大队列分批时用）
#   1-haplocheck.sh --in ./vcf_batches --out ./output --pattern 'chrM_haplocheck_batch*.vcf.gz'
#
# 输入 VCF 的硬性要求：
#   必须保留异质性信息（FORMAT 含 AF，异质性位点 GT 为 0/1）。
#   haplocheck 判定污染的依据是单个样本中出现两套单倍群信号，若输入 VCF 已把
#   异质性位点压成 0/0 或 1/1（例如为 HaploGrep3 分型而做的纯质性化处理），
#   结果会是全部样本"零污染"的假阴性。

CONDA_ENV="haplocheck"
IN=""
OUTDIR=""
PATTERN="*.vcf.gz"
RAW="true"
MERGE="true"

usage() {
    sed -n '4,23p' "$0" | sed 's/^# \?//'
    cat <<'EOF'

选项：
  --in <path>       输入 VCF 文件，或包含多个 VCF 的目录（必填）
  --out <dir>       输出目录（必填）
  --pattern <glob>  --in 为目录时的文件匹配模式，默认 *.vcf.gz
  --env <name>      conda 环境名，默认 haplocheck
  --no-raw          不输出 raw 报告（默认输出）
  --no-merge        多文件时不合并汇总表（默认合并为 haplocheck_merged.txt）
  -h, --help        显示本帮助
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --in)      IN="$2";      shift 2 ;;
        --out)     OUTDIR="$2";  shift 2 ;;
        --pattern) PATTERN="$2"; shift 2 ;;
        --env)     CONDA_ENV="$2"; shift 2 ;;
        --no-raw)   RAW="false";   shift 1 ;;
        --no-merge) MERGE="false"; shift 1 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "未知参数: $1" >&2; usage; exit 1 ;;
    esac
done

[[ -z "$IN" ]]     && { echo "错误：缺少 --in" >&2;  usage; exit 1; }
[[ -z "$OUTDIR" ]] && { echo "错误：缺少 --out" >&2; usage; exit 1; }
[[ -e "$IN" ]]     || { echo "错误：输入不存在: $IN" >&2; exit 1; }

# ------------------------------------------------------------ 定位 haplocheck
# 优先使用 conda 环境里的可执行文件，避免依赖调用方已 activate
CONDA_BASE="$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")"
HAPLOCHECK="${CONDA_BASE}/envs/${CONDA_ENV}/bin/haplocheck"
if [[ ! -x "$HAPLOCHECK" ]]; then
    if command -v haplocheck >/dev/null 2>&1; then
        HAPLOCHECK="$(command -v haplocheck)"
    else
        echo "错误：找不到 haplocheck。请先执行：" >&2
        echo "  conda create -n ${CONDA_ENV} -c bioconda -c conda-forge haplocheck=1.3.3 openjdk -y" >&2
        exit 1
    fi
fi

mkdir -p "$OUTDIR"
OUTDIR="$(cd "$OUTDIR" && pwd)"

# ------------------------------------------------------------ 收集输入文件
declare -a VCFS=()
if [[ -d "$IN" ]]; then
    while IFS= read -r -d '' f; do
        VCFS+=("$f")
    done < <(find "$IN" -maxdepth 1 -name "$PATTERN" -print0 | sort -z)
    [[ ${#VCFS[@]} -eq 0 ]] && { echo "错误：$IN 中没有匹配 $PATTERN 的文件" >&2; exit 1; }
else
    VCFS=("$IN")
fi

echo "haplocheck : $HAPLOCHECK"
echo "输入文件数 : ${#VCFS[@]}"
echo "输出目录   : $OUTDIR"
echo

# ------------------------------------------------------------ 逐个运行
RAW_FLAG=()
[[ "$RAW" == "true" ]] && RAW_FLAG=(--raw)

FAILED=0
for vcf in "${VCFS[@]}"; do
    name="$(basename "$vcf")"
    name="${name%.vcf.gz}"; name="${name%.vcf}"
    report="${OUTDIR}/${name}.haplocheck.txt"
    log="${OUTDIR}/${name}.haplocheck.log"

    echo "[$(date '+%F %T')] 运行 ${name} ..."
    if "$HAPLOCHECK" "${RAW_FLAG[@]}" --out "$report" "$vcf" > "$log" 2>&1; then
        echo "  完成 -> $report"
    else
        echo "  失败，详见 $log" >&2
        FAILED=$((FAILED + 1))
    fi
done

# ------------------------------------------------------------ 合并汇总
if [[ "$MERGE" == "true" && ${#VCFS[@]} -gt 1 ]]; then
    merged="${OUTDIR}/haplocheck_merged.txt"
    first="true"
    : > "$merged"
    for report in "${OUTDIR}"/*.haplocheck.txt; do
        [[ -f "$report" ]] || continue
        if [[ "$first" == "true" ]]; then
            cat "$report" >> "$merged"
            first="false"
        else
            tail -n +2 "$report" >> "$merged"
        fi
    done
    echo
    echo "汇总表: $merged"
    total=$(( $(wc -l < "$merged") - 1 ))
    echo "汇总样本数: $total"
fi

echo
if [[ $FAILED -gt 0 ]]; then
    echo "警告：$FAILED 个文件运行失败" >&2
    exit 1
fi
echo "全部完成。"
echo
echo "结果解读："
echo "  Contamination 列  : YES / NO"
echo "  ContaminationLevel: 估计的污染比例"
echo "  Distance          : 两套单倍群间的系统发育距离，越大越可信"
echo "  SampleHomoplasmies / SampleHeteroplasmies: 纯质性 / 异质性位点数"
