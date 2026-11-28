# MY-HapName —— 内嵌 mtDNA 系统发育树的单文件查询工具

🌈本文件夹存放一个独立的Python工具🌈
🌈可以根据输入的单倍群进行快速查询父单倍群、子单倍群及突变位点并输出。🌈

| 树 | 键名 | 节点数 | 说明 |
|---|---|---|---|
| Mitotree 20260601 | `mitotree`（默认） | 53 708 | 含本研究并入的 120 个新单倍群 |
| PhyloTree Build 17.2 | `phylotree17` | 5 439 | 带旧写法别名表（`A+152` → `A_T152C`） |

速度超快⚡⚡⚡

# 使用方法
推荐使用命令行：

```bash
python3 ./MY-HapName.py -h # 查看帮助
```

## Python 用法

```python
from my_hapname import *   # 或按需 from my_hapname import lineage, children, mrca, tree

lineage("H1a1")                  # 根 → H1a1 的完整上游路径（18 个节点）
ancestors("H1a1")                # 全部上游，由近及远
parent("H1a1")                   # 直接上游
children("H1a")                  # 直接下游
descendants("H1a", depth=2)      # 两层以内的下游；不给 depth 则取全部
siblings("H1a")                  # 同一上游下的其他单倍群
leaves("H1a")                    # 该子树的叶节点

mrca("H1a1", "H2a", "U5b")       # 最近共同祖先 → 'R'
path("H1a1", "H2a")              # 经 MRCA 的完整路径
distance("H1a1", "H2a")          # 两者之间的边数
is_descendant("H1a1", "H")       # True；同一节点返回 False
is_ancestor("H", "H1a1")         # True

info("H1a1")                     # 层级/深度/上游/下游数/突变/macro 汇总 dict
mutations("H1a1")                # 该分支自身定义的突变
mutations("H1a1", cumulative=True)   # 自根累积的全部突变
macros("D4a1")                   # 两套划分一并给出 → {'v1': 'D4*', 'v2': 'D'}
macro("D4a1")                    # 只要 v2 简略划分 → 'D'
macro("D4a1", 1)                 # 只要 v1 详细划分 → 'D4*'
by_macro("D")                    # 反查：D 类包含哪些单倍群（默认按 v2，传 1 则按 v1）
macro_groups()                   # 全部 macro 类别及各自的单倍群数

find("H1a*")                     # 名称搜索：含 * ? 按通配符，否则按子串，均不区分大小写
find(r"^H1a[0-9]$", regex=True)  # 正则搜索
find_by_mutation("A235G", "G16319A")          # 同时由这些突变定义的单倍群
find_by_mutation("A235G", "G16319A", mode="any")
```

换一棵树，两种写法等价（树名可用能唯一匹配的简写，如 `phylotree`、`mito`）：

```python
tree("phylotree17").lineage("A+152")    # 面向对象写法，方法与上面完全一致
lineage("A+152", tree_name="phylotree")
```

导出：

```python
t = tree()
t.newick("H1a")                       # 子树 Newick；不给参数则导出整棵树
t.newick("H1a", with_lengths=True)    # 以突变个数作为枝长
t.to_table("H1a")                     # 一行一个单倍群的 dict 列表，可直接喂 pandas.DataFrame
                                      # 列：haplogroup/parent/level/depth/mutations/macro_v1/macro_v2
```

名称会自动归一化：大小写不敏感（`h1A1` → `H1a1`），并套用 PhyloTree 的旧写法别名表。
查不到时抛 `HaplogroupNotFound` 并给出相近名称建议；不想抛异常就先用 `exists()` 判断。


默认使用 Mitotree，`--tree/-t` 切换。列表类结果一行一个，直接可接 `grep`、`head`、`xargs`；
`macro`、`by-macro`、`macro-groups`、`table` 输出带表头的 TSV，可直接重定向成文件。

**所有与 macro-haplogroup 有关的命令都同时给出 v1 和 v2 两套划分**：

```console
$ python my_hapname.py macro M7b1a H1a1 D4a1
Haplogroup      Macro-Haplogroup-v1     Macro-Haplogroup-v2
M7b1a           M7                      M7
H1a1            H                       H
D4a1            D4*                     D
```


## 重新生成注释表

```bash
python build_macro.py phylotree        # -> phylotree.tsv
python build_macro.py mitotree         # 用同一规则重建 Mitotree 的表，便于核对
python build_macro.py phylotree --check # 只跑自检不写文件
```

自检会强制验证：全部节点都有归类（不漏）、每个 v1 类只映射到一个 v2 类（不打架）、
v2 类别数不多于 v1（确实更简略）。

## 树数据更新后如何重新生成

`my_hapname.py` 由 `_template.py`（人读的库代码）+ 原始数据生成，不要直接手改文件末尾的数据块：

```bash
python build_my_hapname.py                 # 默认从上级目录读原始 JSON/TSV，输出 my_hapname.py
python build_my_hapname.py --src /path/to/data --out /path/to/my_hapname.py
```

原始文件为 `1-PhyloTree-Build-17.2.json`、`2-Mitotree-20260601.json`、`mitotree.tsv`，
外加本项目内由 `build_macro.py` 生成的 `phylotree.tsv`（macro 注释表在数据目录和项目目录中依次查找）。
生成时会校验：每个节点的 parent 必须存在、全树只有唯一根、且除根以外每个节点都有 macro 标注，
不满足即报错退出。
换新版树只需改 `build_my_hapname.py` 顶部的 `SOURCES` 文件名后重跑。

数据存储上只保留 `parent / level / mutations / macro`，`lineage` 由 parent 链实时重建
（已与原始 JSON 的 53 708 + 5 439 条 lineage 逐一比对，完全一致）。
