"""
AMOVA（Analysis of Molecular Variance）核心算法库。

实现 Excoffier et al. (1992) Genetics 131:479-491 的分层分子方差分析，
口径与 Arlequin 官方实现对齐：

  距离     —— pairwise difference：两条单倍型之间的平方距离取其差异位点数，
               对应 Arlequin 的「Number of different alleles / pairwise
               difference」距离，输出统计量为 Φ 统计量（非单倍型频率 FST）。
  缺失值   —— 成对删除（pairwise deletion）：每个位点各自使用该位点的有效
               样本数，缺失个体在该位点不参与配对，不丢弃整个位点。
  置换检验 —— 三个层次各用一套 Arlequin 规定的置换方案（见下）。

仅供 import 使用，无 CLI 入口。

## 计算加速

朴素实现需要 N × N 个体距离矩阵（N ≈ 9000 时约 320 MB，更大数据集不可行）。
本模块改用「群体 × 位点 × 等位基因」计数张量，把成对距离之和折叠为一个
P × P 的 Gram 矩阵：

    M[p,q] = Σ_{i∈p, j∈q} d_ij
           = Σ_l [ n_p(l) · n_q(l) − Σ_a c_pa(l) · c_qa(l) ]

其中 n_p(l) 为群体 p 在位点 l 的有效样本数，c_pa(l) 为等位基因计数。
该恒等式为精确等式（成对删除缺失），复杂度由 O(N²) 降到 O(P²·L·A)。
有了 M 之后，任意分层的离差平方和都是

    SSD(S) = Σ_{p,q∈S} M[p,q] / (2 · n_S)

于是「置换群体归属」检验 Φ_CT 的每次重复只需 O(P²)。

## 三个层次与对应置换方案（Arlequin 标准）

    Φ_CT  组间 / 总体          —— 置换「群体 → 组」的归属（保持各组群体数）
    Φ_SC  组内群体间 / 组内     —— 置换「个体 → 群体」的归属，限定在组内进行
    F_ST  群体间 / 总体         —— 置换「个体 → 群体」的归属，全局进行

P 值统一定义为 (统计量 ≥ 观测值的次数 + 1) / (置换次数 + 1)。
"""

from __future__ import annotations

import logging
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

log = logging.getLogger(__name__)

MISSING = -1          # 缺失等位基因编码
_LOCUS_CHUNK = 512    # 计数张量分块大小，控制中间数组内存

# 个体级置换的子进程共享状态。Linux 下 ProcessPoolExecutor 默认以 fork 启动，
# 基因型矩阵通过写时复制共享，无需序列化传递。
_WORKER_STATE: dict[str, Any] = {}


# ──────────────────────────────────────────────────────────────────────
# 结果容器
# ──────────────────────────────────────────────────────────────────────

@dataclass
class AmovaResult:
    """一次 AMOVA 的全部统计量。"""

    n_ind: int              # 个体数
    n_pops: int             # 群体数
    n_groups: int           # 组数（2级 AMOVA 时为 1）
    two_level: bool         # 是否为 2 级（无上层分组）
    ssd_among_groups: float
    ssd_among_pops: float
    ssd_within_pops: float
    ssd_total: float
    df_among_groups: int
    df_among_pops: int
    df_within_pops: int
    msd_among_groups: float
    msd_among_pops: float
    msd_within_pops: float
    sigma_a: float          # 组间方差分量
    sigma_b: float          # 组内群体间方差分量
    sigma_c: float          # 群体内方差分量
    pct_among_groups: float
    pct_among_pops: float
    pct_within_pops: float
    phi_ct: float
    phi_sc: float
    phi_st: float
    p_phi_ct: float = np.nan
    p_phi_sc: float = np.nan
    p_phi_st: float = np.nan
    n_perm_ct: int = 0
    n_perm_st: int = 0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ──────────────────────────────────────────────────────────────────────
# 群体 × 位点 × 等位基因 计数张量
# ──────────────────────────────────────────────────────────────────────

def population_allele_counts(
    genotypes: np.ndarray,
    pop_index: np.ndarray,
    n_pops: int,
    n_alleles: int | None = None,
) -> np.ndarray:
    """
    统计每个群体在每个位点上各等位基因的出现次数。

    Args:
        genotypes — (N, L) int8 个体等位基因矩阵，-1 表示缺失
        pop_index — (N,) 每个个体所属群体的整数索引，取值 [0, n_pops)
        n_pops    — 群体数
        n_alleles — 等位基因种类数；None 表示由数据推断

    Returns:
        (L, P, A) int32 计数张量
    """
    genotypes = np.asarray(genotypes)
    pop_index = np.asarray(pop_index, dtype=np.int64)
    if genotypes.shape[0] != pop_index.shape[0]:
        raise ValueError("genotypes 与 pop_index 的个体数不一致")

    n_sites = genotypes.shape[1]
    if n_alleles is None:
        n_alleles = int(genotypes.max()) + 1
    if n_alleles < 1:
        raise ValueError("等位基因种类数必须 >= 1")

    counts = np.zeros((n_sites, n_pops, n_alleles), dtype=np.int32)
    cell = n_pops * n_alleles

    # 分块累加：把 (位点, 群体, 等位基因) 压成一维编码后用 bincount 一次性统计
    for start in range(0, n_sites, _LOCUS_CHUNK):
        stop = min(start + _LOCUS_CHUNK, n_sites)
        block = genotypes[:, start:stop]
        valid = block >= 0
        if not valid.any():
            continue
        locus_offset = np.arange(stop - start, dtype=np.int64) * cell
        codes = locus_offset[None, :] + pop_index[:, None] * n_alleles + block
        flat = np.bincount(codes[valid].ravel(), minlength=(stop - start) * cell)
        counts[start:stop] = flat.reshape(stop - start, n_pops, n_alleles)

    return counts


def block_sums_of_squares(
    genotypes: np.ndarray,
    block_index: np.ndarray,
    n_blocks: int,
    n_alleles: int,
) -> np.ndarray:
    """
    求每个「个体集合」内部全部个体对的距离之和，即 Gram 矩阵的分块对角元。

    对集合 S 有  Σ_{i,j∈S} d_ij = Σ_l [ n_S(l)² − Σ_a c_Sa(l)² ]。

    与 population_allele_counts + gram_matrix 相比，本函数只需要对角信息，
    因此无需驻留 (L, P, A) 计数张量、也无需 P × P 矩阵乘法。个体级置换检验
    每次重复都要重算这一项，故单独提供此快速路径。

    Args:
        genotypes   — (N, L) 个体等位基因矩阵，-1 缺失
        block_index — (N,) 每个个体所属集合的整数索引
        n_blocks    — 集合数
        n_alleles   — 等位基因种类数

    Returns:
        (n_blocks,) float64 数组
    """
    genotypes = np.asarray(genotypes)
    block_index = np.asarray(block_index, dtype=np.int64)
    n_sites = genotypes.shape[1]
    cell = n_blocks * n_alleles
    out = np.zeros(n_blocks, dtype=np.float64)

    for start in range(0, n_sites, _LOCUS_CHUNK):
        stop = min(start + _LOCUS_CHUNK, n_sites)
        block = genotypes[:, start:stop]
        valid = block >= 0
        if not valid.any():
            continue
        locus_offset = np.arange(stop - start, dtype=np.int64) * cell
        codes = locus_offset[None, :] + block_index[:, None] * n_alleles + block
        flat = np.bincount(codes[valid].ravel(), minlength=(stop - start) * cell)
        chunk_counts = flat.reshape(stop - start, n_blocks, n_alleles)
        valid_counts = chunk_counts.sum(axis=2, dtype=np.int64)
        out += (valid_counts.astype(np.float64) ** 2
                - (chunk_counts.astype(np.float64) ** 2).sum(axis=2)).sum(axis=0)
    return out


def gram_matrix(counts: np.ndarray) -> np.ndarray:
    """由计数张量求 Gram 矩阵 M[p,q] = 群体 p 与 q 之间全部个体对的距离之和。"""
    # counts: (L, P, A) → 转为 (P, L) 的有效计数与每个等位基因的 (P, L) 计数
    valid = counts.sum(axis=2).T.astype(np.float64)          # (P, L)
    gram = valid @ valid.T
    for allele in range(counts.shape[2]):
        x_a = counts[:, :, allele].T.astype(np.float64)      # (P, L)
        gram -= x_a @ x_a.T
    return gram


# ──────────────────────────────────────────────────────────────────────
# 由 Gram 矩阵求方差分量
# ──────────────────────────────────────────────────────────────────────

def _ssd_of_block(gram: np.ndarray, idx: np.ndarray, n_total: float) -> float:
    """一个个体集合（由若干群体合并而成）的离差平方和 SSD = ΣΣ d_ij / (2 n)。"""
    if n_total <= 0:
        return 0.0
    return float(gram[np.ix_(idx, idx)].sum() / (2.0 * n_total))


def amova_from_gram(
    gram: np.ndarray,
    n_p: np.ndarray,
    group_of_pop: np.ndarray | None,
) -> AmovaResult:
    """
    由 Gram 矩阵与群体样本量计算 AMOVA 方差分量与 Φ 统计量。

    Args:
        gram         — (P, P) Gram 矩阵
        n_p          — (P,) 各群体样本量
        group_of_pop — (P,) 各群体所属组的整数标签；None 表示 2 级 AMOVA

    Returns:
        AmovaResult
    """
    gram = np.asarray(gram, dtype=np.float64)
    n_p = np.asarray(n_p, dtype=np.float64)
    n_pops = gram.shape[0]
    n_total = float(n_p.sum())
    if n_pops < 2:
        raise ValueError("AMOVA 至少需要 2 个群体")

    ssd_total = _ssd_of_block(gram, np.arange(n_pops), n_total)
    ssd_within_pops = float(sum(
        gram[p, p] / (2.0 * n_p[p]) for p in range(n_pops) if n_p[p] > 0
    ))
    if group_of_pop is None:
        ssd_within_groups = None
    else:
        group_of_pop = np.asarray(group_of_pop)
        ssd_within_groups = 0.0
        for g in np.unique(group_of_pop):
            idx = np.flatnonzero(group_of_pop == g)
            ssd_within_groups += _ssd_of_block(gram, idx, float(n_p[idx].sum()))

    return amova_from_sums(
        ssd_within_pops=ssd_within_pops,
        ssd_within_groups=ssd_within_groups,
        ssd_total=ssd_total,
        n_p=n_p,
        group_of_pop=group_of_pop,
    )


def amova_from_sums(
    ssd_within_pops: float,
    ssd_within_groups: float | None,
    ssd_total: float,
    n_p: np.ndarray,
    group_of_pop: np.ndarray | None,
) -> AmovaResult:
    """
    由三层离差平方和与群体样本量求方差分量与 Φ 统计量。

    这是 AMOVA 的纯代数部分，与遗传数据的表示方式无关，因此 Gram 矩阵路径
    （amova_from_gram）与置换检验的快速路径（block_sums_of_squares）共用同一
    份实现。

    期望均方（Excoffier et al. 1992, Table 1）：
        E[MSD_within]       = σ²_c
        E[MSD_among_pops]   = σ²_c + n1·σ²_b
        E[MSD_among_groups] = σ²_c + n2·σ²_b + n3·σ²_a

    注意 E[MSD_among_groups] 中 σ²_b 的系数是 n2 而非 n1；二者仅在完全平衡
    设计下相等，误用 n1 会让 σ²_a 产生 (n2 − n1)·σ²_b / n3 的偏差。

    Args:
        ssd_within_pops   — 群体内离差平方和
        ssd_within_groups — 组内离差平方和；None 表示 2 级 AMOVA
        ssd_total         — 总离差平方和
        n_p               — (P,) 各群体样本量
        group_of_pop      — (P,) 各群体所属组标签；None 表示 2 级 AMOVA

    Returns:
        AmovaResult
    """
    n_p = np.asarray(n_p, dtype=np.float64)
    n_pops = n_p.size
    n_total = float(n_p.sum())
    two_level = group_of_pop is None

    if two_level:
        df_within = int(n_total - n_pops)
        df_among_pops = n_pops - 1
        if df_within <= 0 or df_among_pops <= 0:
            raise ValueError("自由度不足，无法计算 2 级 AMOVA")

        ssd_among_pops = ssd_total - ssd_within_pops
        msd_within = ssd_within_pops / df_within
        msd_among_pops = ssd_among_pops / df_among_pops
        # n1 = (N − Σ n_p² / N) / (P − 1)
        n1 = (n_total - float((n_p ** 2).sum()) / n_total) / df_among_pops
        sigma_c = msd_within
        sigma_b = (msd_among_pops - sigma_c) / n1 if n1 != 0 else 0.0
        sigma_a = 0.0
        total = sigma_a + sigma_b + sigma_c
        return AmovaResult(
            n_ind=int(round(n_total)), n_pops=n_pops, n_groups=1, two_level=True,
            ssd_among_groups=0.0, ssd_among_pops=ssd_among_pops,
            ssd_within_pops=ssd_within_pops, ssd_total=ssd_total,
            df_among_groups=0, df_among_pops=df_among_pops, df_within_pops=df_within,
            msd_among_groups=np.nan, msd_among_pops=msd_among_pops,
            msd_within_pops=msd_within,
            sigma_a=sigma_a, sigma_b=sigma_b, sigma_c=sigma_c,
            pct_among_groups=np.nan,
            pct_among_pops=100.0 * sigma_b / total if total else np.nan,
            pct_within_pops=100.0 * sigma_c / total if total else np.nan,
            phi_ct=np.nan, phi_sc=np.nan,
            phi_st=sigma_b / total if total else np.nan,
        )

    group_of_pop = np.asarray(group_of_pop)
    groups = np.unique(group_of_pop)
    n_groups = len(groups)
    df_within = int(n_total - n_pops)
    df_among_pops = n_pops - n_groups
    df_among_groups = n_groups - 1
    if min(df_within, df_among_pops, df_among_groups) <= 0:
        raise ValueError(
            f"自由度不足（群体={n_pops}, 组={n_groups}, 个体={int(n_total)}）"
        )

    if ssd_within_groups is None:
        raise ValueError("3 级 AMOVA 需要提供组内离差平方和")

    n_g = np.zeros(n_groups)
    sum_np2_over_ng = 0.0
    for gi, g in enumerate(groups):
        idx = np.flatnonzero(group_of_pop == g)
        n_g[gi] = n_p[idx].sum()
        if n_g[gi] <= 0:
            continue
        sum_np2_over_ng += float((n_p[idx] ** 2).sum()) / n_g[gi]

    ssd_among_pops = ssd_within_groups - ssd_within_pops
    ssd_among_groups = ssd_total - ssd_within_groups

    msd_within = ssd_within_pops / df_within
    msd_among_pops = ssd_among_pops / df_among_pops
    msd_among_groups = ssd_among_groups / df_among_groups

    # Excoffier 1992 的三个方差分量系数
    n1 = (n_total - sum_np2_over_ng) / df_among_pops
    n2 = (sum_np2_over_ng - float((n_p ** 2).sum()) / n_total) / df_among_groups
    n3 = (n_total - float((n_g ** 2).sum()) / n_total) / df_among_groups

    sigma_c = msd_within
    sigma_b = (msd_among_pops - sigma_c) / n1 if n1 != 0 else 0.0
    sigma_a = (msd_among_groups - sigma_c - n2 * sigma_b) / n3 if n3 != 0 else 0.0
    total = sigma_a + sigma_b + sigma_c

    return AmovaResult(
        n_ind=int(round(n_total)), n_pops=n_pops, n_groups=n_groups, two_level=False,
        ssd_among_groups=ssd_among_groups, ssd_among_pops=ssd_among_pops,
        ssd_within_pops=ssd_within_pops, ssd_total=ssd_total,
        df_among_groups=df_among_groups, df_among_pops=df_among_pops,
        df_within_pops=df_within,
        msd_among_groups=msd_among_groups, msd_among_pops=msd_among_pops,
        msd_within_pops=msd_within,
        sigma_a=sigma_a, sigma_b=sigma_b, sigma_c=sigma_c,
        pct_among_groups=100.0 * sigma_a / total if total else np.nan,
        pct_among_pops=100.0 * sigma_b / total if total else np.nan,
        pct_within_pops=100.0 * sigma_c / total if total else np.nan,
        phi_ct=sigma_a / total if total else np.nan,
        phi_sc=sigma_b / (sigma_b + sigma_c) if (sigma_b + sigma_c) else np.nan,
        phi_st=(sigma_a + sigma_b) / total if total else np.nan,
    )


def phi_ct_only(gram: np.ndarray, n_p: np.ndarray, group_of_pop: np.ndarray) -> float:
    """只返回 Φ_CT 的轻量版本，供置换检验高频调用。"""
    try:
        return amova_from_gram(gram, n_p, group_of_pop).phi_ct
    except ValueError:
        return np.nan


# ──────────────────────────────────────────────────────────────────────
# 置换检验
# ──────────────────────────────────────────────────────────────────────

def permutation_test_phi_ct(
    gram: np.ndarray,
    n_p: np.ndarray,
    group_of_pop: np.ndarray,
    observed_phi_ct: float,
    n_perm: int,
    seed: int,
) -> float:
    """
    置换「群体 → 组」的归属，检验 Φ_CT（Arlequin 的 Va 检验）。

    保持每组的群体数不变，随机重排群体的组标签。每次重复仅 O(P²)。
    """
    if n_perm <= 0 or not np.isfinite(observed_phi_ct):
        return np.nan
    rng = np.random.default_rng(seed)
    labels = np.asarray(group_of_pop)
    count_ge = 0
    for _ in range(n_perm):
        permuted = rng.permutation(labels)
        value = phi_ct_only(gram, n_p, permuted)
        if np.isfinite(value) and value >= observed_phi_ct:
            count_ge += 1
    return (count_ge + 1) / (n_perm + 1)


def _init_permutation_worker(state: dict[str, Any]) -> None:
    """子进程初始化：把只读的置换上下文放进模块级全局变量。"""
    _WORKER_STATE.clear()
    _WORKER_STATE.update(state)


def _permutation_chunk(bounds: tuple[int, int]) -> int:
    """执行第 [start, stop) 批个体级置换，返回统计量不小于观测值的次数。"""
    start, stop = bounds
    st = _WORKER_STATE
    perm_seeds = st["perm_seeds"]
    pop_index = st["pop_index"]
    group_of_pop = st["group_of_pop"]
    n_alleles = st["n_alleles"]
    genotypes = st["genotypes"]
    n_p = st["n_p"]
    count_ge = 0

    for k in range(start, stop):
        # 每次重复用自己的种子，结果与批次如何划分（即 n_jobs）无关
        rng = np.random.default_rng(perm_seeds[k])
        permuted = pop_index.copy()
        for block in st["blocks"]:
            permuted[block] = rng.permutation(pop_index[block])

        pop_ss = block_sums_of_squares(genotypes, permuted, st["n_pops"], n_alleles)
        ssd_within_pops = float((pop_ss[n_p > 0] / (2.0 * n_p[n_p > 0])).sum())

        if group_of_pop is None:
            ssd_within_groups = None
        elif st["fixed_within_groups"] is not None:
            # Φ_SC 只在组内置换，个体的组归属不变，组内离差平方和是常数
            ssd_within_groups = st["fixed_within_groups"]
        else:
            # F_ST 全局置换会改变个体的组归属，组内离差平方和需重算
            ind_group = group_of_pop[permuted].astype(np.int64)
            n_groups = int(group_of_pop.max()) + 1
            group_ss = block_sums_of_squares(genotypes, ind_group, n_groups, n_alleles)
            n_g = np.bincount(ind_group, minlength=n_groups).astype(np.float64)
            ssd_within_groups = float((group_ss[n_g > 0] / (2.0 * n_g[n_g > 0])).sum())

        try:
            result = amova_from_sums(
                ssd_within_pops, ssd_within_groups, st["ssd_total"], n_p, group_of_pop)
        except ValueError:
            continue
        value = result.phi_st if st["statistic"] == "phi_st" else result.phi_sc
        if np.isfinite(value) and value >= st["observed"]:
            count_ge += 1
    return count_ge


def permutation_test_individual(
    genotypes: np.ndarray,
    pop_index: np.ndarray,
    n_pops: int,
    group_of_pop: np.ndarray | None,
    observed: float,
    statistic: str,
    n_perm: int,
    seed: int,
    n_alleles: int | None = None,
    n_jobs: int = 1,
) -> float:
    """
    置换「个体 → 群体」的归属，检验 F_ST 或 Φ_SC。

    F_ST 在全体个体间置换；Φ_SC 只在同一组内部置换，以保持组间结构不变
    （Excoffier 1992 / Arlequin 的标准做法）。

    每次重复都必须重新扫过 N × L 个基因型，代价无法进一步压缩，因此把置换
    批次分发到多个进程并行执行。各批次使用独立派生的随机种子，结果与批次
    完成顺序无关，可复现。
    """
    if n_perm <= 0 or not np.isfinite(observed):
        return np.nan
    if statistic not in {"phi_st", "phi_sc"}:
        raise ValueError(f"不支持的统计量: {statistic}")
    if statistic == "phi_sc" and group_of_pop is None:
        raise ValueError("Φ_SC 检验需要提供分组")

    pop_index = np.asarray(pop_index, dtype=np.int64)
    if n_alleles is None:
        n_alleles = int(genotypes.max()) + 1
    if group_of_pop is not None:
        group_of_pop = np.asarray(group_of_pop)

    # Φ_SC：预先按组切分个体索引，置换只在组内进行
    if statistic == "phi_sc":
        blocks = [
            np.flatnonzero(np.isin(pop_index, np.flatnonzero(group_of_pop == g)))
            for g in np.unique(group_of_pop)
        ]
    else:
        blocks = [np.arange(pop_index.size)]

    # 群体样本量与总离差平方和在个体置换下不变，只需计算一次
    n_p = np.bincount(pop_index, minlength=n_pops).astype(np.float64)
    n_total = float(n_p.sum())
    ssd_total = float(block_sums_of_squares(
        genotypes, np.zeros(pop_index.size, dtype=np.int64), 1, n_alleles)[0]
    ) / (2.0 * n_total)

    fixed_within_groups: float | None = None
    if statistic == "phi_sc":
        ind_group = group_of_pop[pop_index].astype(np.int64)
        n_groups = int(group_of_pop.max()) + 1
        group_ss = block_sums_of_squares(genotypes, ind_group, n_groups, n_alleles)
        n_g = np.bincount(ind_group, minlength=n_groups).astype(np.float64)
        fixed_within_groups = float((group_ss[n_g > 0] / (2.0 * n_g[n_g > 0])).sum())

    # 逐次重复各自派生种子，使 P 值只取决于 seed 与 n_perm，与并行度无关
    perm_seeds = np.random.SeedSequence(seed).generate_state(n_perm)

    state = {
        "genotypes": genotypes, "pop_index": pop_index, "n_pops": n_pops,
        "group_of_pop": group_of_pop, "n_alleles": n_alleles, "blocks": blocks,
        "n_p": n_p, "ssd_total": ssd_total,
        "fixed_within_groups": fixed_within_groups,
        "statistic": statistic, "observed": observed,
        "perm_seeds": perm_seeds,
    }

    n_workers = max(1, min(n_jobs, n_perm, os.cpu_count() or 1))
    edges = np.linspace(0, n_perm, n_workers + 1).astype(int)
    tasks = [(int(edges[i]), int(edges[i + 1])) for i in range(n_workers)]

    if n_workers == 1:
        _init_permutation_worker(state)
        count_ge = _permutation_chunk(tasks[0])
    else:
        with ProcessPoolExecutor(
            max_workers=n_workers,
            initializer=_init_permutation_worker,
            initargs=(state,),
        ) as pool:
            count_ge = sum(pool.map(_permutation_chunk, tasks))
    return (count_ge + 1) / (n_perm + 1)


# ──────────────────────────────────────────────────────────────────────
# 顶层入口：完整 AMOVA 流程
# ──────────────────────────────────────────────────────────────────────

def run_amova(
    genotypes: np.ndarray,
    pop_index: np.ndarray,
    n_pops: int,
    group_of_pop: np.ndarray | None,
    pop_names: list[str] | None = None,
    n_perm_ct: int = 1000,
    n_perm_st: int = 1000,
    random_seed: int = 42,
    n_alleles: int | None = None,
    n_jobs: int = 1,
) -> AmovaResult:
    """
    执行一次完整 AMOVA（方差分量 + Φ 统计量 + 三套置换检验）。

    Args:
        genotypes    — (N, L) int8 个体等位基因矩阵，-1 缺失
        pop_index    — (N,) 个体所属群体索引
        n_pops       — 群体数
        group_of_pop — (P,) 群体所属组的整数标签；None 表示 2 级 AMOVA
        pop_names    — 群体名称（仅用于日志）
        n_perm_ct    — Φ_CT 置换次数（群体级置换，代价低）
        n_perm_st    — Φ_SC / F_ST 置换次数（个体级置换，代价高）
        random_seed  — 随机种子
        n_alleles    — 等位基因种类数；None 表示由数据推断
        n_jobs       — 个体级置换的并行进程数

    Returns:
        AmovaResult
    """
    genotypes = np.asarray(genotypes)
    pop_index = np.asarray(pop_index, dtype=np.int64)
    if n_alleles is None:
        n_alleles = int(genotypes.max()) + 1

    n_groups = 1 if group_of_pop is None else len(np.unique(np.asarray(group_of_pop)))
    log.info("运行 AMOVA：%d 群体，%d 组，%d 个体，%d 位点，%s级结构",
             n_pops, n_groups, genotypes.shape[0], genotypes.shape[1],
             "2" if group_of_pop is None else "3")

    counts = population_allele_counts(genotypes, pop_index, n_pops, n_alleles)
    gram = gram_matrix(counts)
    # 样本量取名义个体数（与自由度 N − P 的定义一致）
    n_p = np.bincount(pop_index, minlength=n_pops).astype(np.float64)
    result = amova_from_gram(gram, n_p, group_of_pop)

    log.info("SSD — total=%.4f  within_pops=%.4f  among_pops=%.4f  among_groups=%.4f",
             result.ssd_total, result.ssd_within_pops,
             result.ssd_among_pops, result.ssd_among_groups)
    log.info("自由度 — groups=%d  pops=%d  within=%d",
             result.df_among_groups, result.df_among_pops, result.df_within_pops)
    log.info("方差分量 — σ²a=%.6f  σ²b=%.6f  σ²c=%.6f",
             result.sigma_a, result.sigma_b, result.sigma_c)
    log.info("Φ统计量 — Φ_CT=%s  Φ_SC=%s  F_ST=%.5f",
             f"{result.phi_ct:.5f}" if np.isfinite(result.phi_ct) else "N/A",
             f"{result.phi_sc:.5f}" if np.isfinite(result.phi_sc) else "N/A",
             result.phi_st)

    if group_of_pop is not None:
        group_of_pop = np.asarray(group_of_pop)
        log.info("置换检验 Φ_CT（群体级，n=%d）…", n_perm_ct)
        result.p_phi_ct = permutation_test_phi_ct(
            gram, n_p, group_of_pop, result.phi_ct, n_perm_ct, random_seed)
        result.n_perm_ct = n_perm_ct

        log.info("置换检验 Φ_SC（个体级组内，n=%d，进程数=%d）…", n_perm_st, n_jobs)
        result.p_phi_sc = permutation_test_individual(
            genotypes, pop_index, n_pops, group_of_pop, result.phi_sc,
            "phi_sc", n_perm_st, random_seed + 1, n_alleles, n_jobs)

    log.info("置换检验 F_ST（个体级全局，n=%d，进程数=%d）…", n_perm_st, n_jobs)
    result.p_phi_st = permutation_test_individual(
        genotypes, pop_index, n_pops, group_of_pop, result.phi_st,
        "phi_st", n_perm_st, random_seed + 2, n_alleles, n_jobs)
    result.n_perm_st = n_perm_st

    log.info("P 值 — Φ_CT=%s  Φ_SC=%s  F_ST=%s",
             f"{result.p_phi_ct:.5f}" if np.isfinite(result.p_phi_ct) else "N/A",
             f"{result.p_phi_sc:.5f}" if np.isfinite(result.p_phi_sc) else "N/A",
             f"{result.p_phi_st:.5f}" if np.isfinite(result.p_phi_st) else "N/A")
    return result
