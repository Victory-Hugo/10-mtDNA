# haplocheck —— 线粒体污染 / 混样检测

基于 mtDNA 异质性检测样本污染。原理是在单个样本中识别是否存在两套单倍群信号：
真实样本的异质性位点应零散分布，而混入外源 DNA 会让一批位点同时呈现另一单倍群的
特征模式，且这些位点的 AF 会聚集在相近水平。

官方仓库：https://github.com/genepi/haplocheck

## 安装

```bash
conda create -n haplocheck -c bioconda -c conda-forge haplocheck=1.3.3 openjdk -y
```

脚本会自动定位 `$(conda info --base)/envs/haplocheck/bin/haplocheck`，调用前无需 activate。

## 用法

```bash
# 单个 VCF
script/1-haplocheck.sh --in cohort.vcf.gz --out ./output

# 目录内所有 VCF 逐个运行并合并汇总（大队列分批时用）
script/1-haplocheck.sh --in ./vcf_batches --out ./output \
    --pattern 'chrM_haplocheck_batch*.vcf.gz'
```

| 选项 | 说明 |
|---|---|
| `--in` | 输入 VCF 文件，或包含多个 VCF 的目录（必填） |
| `--out` | 输出目录（必填） |
| `--pattern` | `--in` 为目录时的匹配模式，默认 `*.vcf.gz` |
| `--env` | conda 环境名，默认 `haplocheck` |
| `--no-raw` | 不输出 raw 报告 |
| `--no-merge` | 多文件时不合并汇总表 |

## 输入 VCF 的硬性要求（最容易踩的坑）

**输入必须保留异质性信息**：FORMAT 含 `AF`，异质性位点 GT 写作 `0/1`。

如果输入 VCF 已经为了 HaploGrep3 分型做过纯质性化处理（把 `0.05 ≤ AF < 0.95`
的位点压成 `0/0` 或 `1/1`），haplocheck 会因为找不到任何异质性位点而报告
**所有样本零污染**——这是假阴性，不是好消息。分型用的 VCF 和污染检测用的 VCF
必须分开生成。

同理，输入也可以直接用 mutserve 的输出或 BAM 派生的 VCF，只要 heteroplasmy 完整。

## 结果解读

主报告 `*.haplocheck.txt` 的关键列：

| 列 | 含义 |
|---|---|
| `Contamination` | `YES` / `NO` / `ND`（数据不足无法判定） |
| `ContaminationLevel` | 估计的污染比例 |
| `Distance` | 两套单倍群间的系统发育距离，越大越可信；距离过小可能只是同源异质性 |
| `SampleHomoplasmies` / `SampleHeteroplasmies` | 纯质性 / 异质性位点数 |
| `SampleCoverage` | 样本平均覆盖度 |

判读要点：

- `Contamination=YES` 且 `Distance` 较大 → 高可信度污染，建议剔除或重测
- `Contamination=YES` 但 `Distance` 很小 → 可能是同一单倍群内的真实异质性，需人工核查
- 异质性位点数异常偏高的样本，即使判为 `NO` 也值得复查
- 低覆盖样本容易得到 `ND`，应结合样本级深度指标一起看

`--raw` 生成的 raw 报告含每个样本的详细异质性位点列表，用于追溯具体判据。
