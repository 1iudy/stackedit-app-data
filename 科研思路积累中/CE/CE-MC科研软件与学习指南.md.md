# 从 DFT 数据库到合金短程有序：CE–MC 科研软件与八周学习指南

以 Wang 等发表于 *Acta Materialia* 309 (2026) 122090 的 Ti–Al–Nb–Zr 研究为例，学习怎样从已有构型和第一性原理能量出发，拟合团簇展开（CE）模型，进行蒙特卡洛（MC）模拟，分析化学短程有序（CSRO）随温度和成分的变化，最后扩展到含 Mo 的五元体系。

**建议先用已有数据复算一张图，再学习生成这张图所需的模型和轨迹。** 第一个练习只需要 NumPy、pandas 和 Matplotlib。已有数据库足够支持前期学习，等到需要补算新构型时，再搭建 VASP 高通量工作流。

这份指南回答“先学什么、怎么练、怎样判断学会了”。查论文图表、数据库字段、脚本行号及历史版本差异，请配合 [科研分析.md](科研分析.md) 和 [关键代码索引](outputs/关键代码索引.csv) 阅读。

**导航**：[软件分工](#tools) · [八周计划](#plan) · [数据分析](#data) · [ASE](#ase) · [icet](#icet) · [模型拟合](#fit) · [MC 模拟](#mc) · [CSRO 与聚类](#csro) · [补充 DFT](#dft) · [源码精读与研究任务](#reading)

<a id="tools"></a>
## 1. 研究流程中各个库负责什么

|核心工具|需要回答的问题|关键对象或函数|
|---|---|---|
|ASE|晶格、元素和原子坐标怎样表示和保存？|`Atoms`、`bulk`、`ase.io`、`ase.db`、`NeighborList`|
|icet|如何把原子占位变成能量模型的输入？|`ClusterSpace`、`StructureContainer`、`ClusterExpansion`|
|trainstation|如何从 DFT 能量拟合参数、估计预测误差？|`CrossValidationEstimator`、`EnsembleOptimizer`|
|mchammer|给定模型、成分和温度，如何采样原子排布？|`ClusterExpansionCalculator`、`CanonicalEnsemble`、`DataContainer`|

```mermaid
flowchart TD
    A[ASE 构建 BCC 母晶格] --> B[icet 枚举构型]
    B --> C[ASE 候选结构库]
    C --> D[挑选待计算结构]
    D --> E[pymatgen / atomate / FireWorks]
    E --> F[VASP 弛豫与静态计算]
    F --> G[MongoDB 任务结果]
    G --> H[icet 映射与筛选]
    C --> H
    H --> I[ASE 训练数据库]
    I --> J[icet 构造特征矩阵]
    J --> K[trainstation 交叉验证与拟合]
    K --> L[CE 能量模型]
    M[icet 生成 SQS 初态] --> N[mchammer 正则系综模拟]
    L --> N
    N --> O[各温度的轨迹与能量]
    O --> P[热力学量与亚点阵占位]
    O --> Q[近邻统计与 WC 参数]
    O --> R[局域成分与 Ward 聚类]
    P --> S[绘图与实验对照]
    Q --> S
    R --> S
```

### 1.1 按需学习的配套工具

|用途|库或软件|优先学习内容|
|---|---|---|
|数组和数值计算|NumPy|数组、索引、形状、向量化、均值、标准差、`gradient`、`argmax`|
|表格和数据库|pandas、SQLite|读表、筛选、分组、合并、去重；ASE 库的底层表结构|
|科研绘图|Matplotlib、mpltern|散点图、曲线、多子图、双纵轴、色标、三元成分切片|
|信号处理和统计|SciPy|Savitzky–Golay 平滑、RBF 插值、距离矩阵、Ward 层次聚类|
|机器学习|scikit-learn、joblib|LASSO、Ridge、逻辑回归、交叉验证、聚类评价、模型保存|
|批量处理|Python 标准库 `pathlib`、`os`、`sys`、`random`|路径、文件遍历、命令行参数、抽样与随机种子|
|晶体结构与配置|pymatgen、monty|结构转换、VASP 输入、YAML 配置加载|
|第一性原理计算|VASP、atomate、FireWorks、MongoDB、Slurm|能量计算、任务依赖、结果查询、队列调度|
|其他 CE 实现|CLEASE|对照项目里的另一套团簇展开方法，非论文四元模型主线|

### 1.2 项目特有的工具

|名称|在现有代码中的用途|
|---|---|
|`spt.plot_params`|统一字体、线宽、图例等绘图参数|
|`pos2dump`|把原子结构转换为 dump 格式|
|`dump2csrov`、`dump2csroc`|计算标为 V 的邻域和指定截断距离下的 CSRO；V 的精确定义需确认|
|`get_smix`|由快照计算混合熵，具体实现和单位需核实|
|`icet_tools`|一组轨迹转换、能量汇总和 CSRO 后处理脚本|

调用关系见 [CSRO 驱动脚本](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/a3-1-get_csro.sh) 和 [矩阵汇总脚本](/home/wangmin/icet_tools/4-canonical_ensemble/a3-1-collect_T_csv_para_T.py)。这些工具可能需要单独寻找源码或可执行文件。

**环境与练习约定：** [模型元数据](work/Wang2026-model-metadata.json) 记录四元模型使用 icet 3.0；原目录中另有 icet 2.1 的参考源码。复现时优先匹配模型环境，记录 Python、ASE、icet、trainstation 和数值库版本。下文为学习示例，未在本次整理时执行。CSV 可从原位置只读加载；数据库和模型练习使用独立副本，避免直接运行带绝对路径、写库、提交或续算操作的原程序。

<a id="plan"></a>
## 2. 八周学习计划

按每天约 3–4 小时安排。若已熟悉 Python，可从对应的验收任务开始；若某一阶段结果对不上，先查清数据和单位再进入下一阶段。

|周次|学习重点|本周交付与验收|
|---|---|---|
|1|NumPy、pandas、Matplotlib|重做构型分布表与图 1b；核对 4,454 个构型、581 种成分、8.44 meV/atom|
|2|ASE、ASE Database|构建 16 原子 BCC 超胞；从五库副本筛出合格构型，解释每个字段|
|3|icet 枚举与团簇空间|从二元扩展到三元、四元，记录截断距离、元素数与特征长度的关系|
|4|trainstation、LASSO|完成四元 CE 联合拟合，分开报告全量拟合误差和十折验证误差|
|5|SQS、mchammer|完成一个成分的小超胞试算，画能量随步数的曲线，再做连续降温|
|6|近邻与 WC|独立计算一帧的第一近邻 WC；按相同口径核查图 3c、d|
|7|SciPy、聚类与特征温度|复核局域成分、树高、轮廓系数和曲率峰，比较平滑前后结果|
|8|四元与五元对比|设计共同测试集、比较模型和成分覆盖，列出需要补算的候选构型|

高通量 DFT 另设进阶阶段。没有生产轨迹权限时，可以先完成已有 CSV 的统计与绘图；不要把从表复画等同于从头复现模拟。

<a id="data"></a>
## 3. 第一周：先复算图 1b

先看 [四元预测表 data.csv](/home/wangmin/work/5-2025/1-BCC/1-CE/data.csv)。每行是一种原子排布。`tag` 是构型标识；`natoms` 是构型原子数；`n_species` 是实际元素种类数；Ti、Al、Nb、Zr 是原子分数；`E_dft` 和 `E_ce` 是以 eV/atom 表示的混合能，`Ed` 是畸变能。

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("/home/wangmin/work/5-2025/1-BCC/1-CE/data.csv")
cols = ["Ti", "Al", "Nb", "Zr"]
print(df.head())
print("构型数、不同标签数：", len(df), df["tag"].nunique())
print("不同成分数：", len(df[cols].drop_duplicates()))
assert np.allclose(df[cols].sum(axis=1), 1)

group = df["natoms"].map(lambda n: "1–5" if n <= 5 else str(n))
counts = pd.crosstab(group, df["n_species"])
print(counts.reindex(["1–5", "6", "7", "8", "16"]))

x, y = df["E_dft"], df["E_ce"]
rmse = np.sqrt(np.mean((y - x)**2)) * 1000
r2 = 1 - ((y - x)**2).sum() / ((x - x.mean())**2).sum()
print(f"RMSE = {rmse:.3f} meV/atom，R² = {r2:.6f}")

fig, ax = plt.subplots(figsize=(5, 5))
points = ax.scatter(x, y, c=df["Ed"], s=6, cmap="viridis")
limits = [min(x.min(), y.min()), max(x.max(), y.max())]
ax.plot(limits, limits, "k--", linewidth=1)
ax.set(xlabel="DFT (eV/atom)", ylabel="CE (eV/atom)", aspect="equal")
fig.colorbar(points, ax=ax, label="Distortion energy (eV/atom)")
plt.show()
```

**怎样判断结果正确？** 应有 4,454 个不同标签，581 种成分，RMSE 约 8.440 meV/atom，R² 约 0.995450。按原子数分组的不同成分数相加为 667，同一成分可在多个尺寸中出现，因此全局要重新去重。对照 [原构型分布表](outputs/论文四元CE计算及拟合构型分布.csv)。

这张表是模型训练后由 [t3-get_data.py](/home/wangmin/work/5-2025/1-BCC/1-CE/t3-get_data.py) 导出的。它可以验证拟合误差，不能还原十折验证的折外预测。可跟读 [pandas 官方入门教程](https://pandas.pydata.org/docs/getting_started/intro_tutorials/index.html)。

<a id="ase"></a>
## 4. 第二周：用 ASE 理解结构与数据库

### 4.1 构建 BCC 超胞

```python
from ase.build import bulk

cell = bulk("Ti", crystalstructure="bcc", a=3.31, cubic=True)
atoms = cell.repeat((2, 2, 2))
atoms.set_chemical_symbols(["Ti"]*8 + ["Al"]*4 + ["Nb"]*2 + ["Zr"]*2)

print(len(atoms), atoms.get_chemical_formula())
print(atoms.cell)
print(atoms.positions[:3])
print(atoms.get_scaled_positions()[:3])
```

BCC 常规胞含 2 个原子，复制后共 16 个原子。上例成分为 Ti₅₀Al₂₅Nb₁₂.₅Zr₁₂.₅。按列表赋值只指定了一种占位，不代表随机固溶体。试着交换 Ti 和 Al 的位置，观察成分和局域环境分别发生什么变化。

### 4.2 从数据库读出理想结构和 DFT 标签

先在练习目录放入 6 原子库副本。使用前检查路径，避免文件名错误时新建空库。

```python
from pathlib import Path
from ase.db import connect

path = Path("TiAlNbMoZr6.db")
assert path.is_file(), path
db = connect(str(path))
print("候选数：", db.count())
row = db.get(id=1)
print(row.tag, row.formula, row.natoms)
print(row.key_value_pairs)
print(row.data.keys())
print("四元范围合格数：", db.count("nowarning=Yes, Mo=0"))

for row in db.select("nowarning=Yes, Mo=0", limit=1):
    structure = row.toatoms()
    print(structure, row.mixing_energy)
```

这一步要理解三个区别：

- `row.toatoms()` 给出数据库保存的参考占位；`row.mixing_energy` 来自 DFT 结果加工，不是要从 `row.energy` 读取的量。
- `Mo=0` 排除含 Mo 的构型，仍保留单质、二元和三元样本。
- `vasp_calc=Yes` 表示已有计算标记，`nowarning=Yes` 表示通过映射筛选。计算完成不保证可以训练。

|数据库副本名称|候选总数（含 Mo）|不含 Mo、已计算|不含 Mo、用于拟合|
|---|---:|---:|---:|
|TiAlNbMoZr5.db（1–5 原子）|2,474|953|428|
|TiAlNbMoZr6.db|14,600|4,037|1,744|
|TiAlNbMoZr7.db|37,350|1,297|723|
|TiAlNbMoZr8.db|370,795|1,320|899|
|BCC_random.db（16 原子）|7,962|764|660|
|合计|433,181|8,371|4,454|

来源：[五库核查快照](work/Wang2026-database-check.json)。下一步学习 `ase.io.read`、`ase.io.write` 和 `ase.neighborlist.NeighborList`。数据库接口见 [ASE 官方数据库文档](https://docs.ase-lib.org/ase/db/db.html)。

<a id="icet"></a>
## 5. 第三周：用 icet 把原子排布变成特征

### 5.1 先理解团簇展开

团簇展开用单点、原子对、三体等团簇的占位关联来表示能量。可以写成：

$$
E(\sigma)=\sum_{\alpha} m_{\alpha}J_{\alpha}
\langle\Phi_{\alpha}(\sigma)\rangle
$$

其中 σ 是原子排布，α 是团簇类型，m 是多重度，J 是有效团簇相互作用（ECI），Φ 是关联函数。写成矩阵形式为 **ŷ = A J**。每行对应一个构型，每列对应一个特征。比较程序中的拟合系数与 ECI 时，要核实多重度是否已经包含在系数中。

### 5.2 先在二元体系中实验

```python
from ase.build import bulk
from icet import ClusterSpace
from icet.tools import enumerate_structures

primitive = bulk("Ti", crystalstructure="bcc", a=3.31)
symbols = ["Ti", "Al"]
cs_binary = ClusterSpace(primitive, cutoffs=[6.0, 4.0], chemical_symbols=symbols)
print(cs_binary)
print("特征数：", len(cs_binary))

for structure in enumerate_structures(primitive, range(1, 4), symbols):
    print(len(structure), structure.get_chemical_formula())

sample = primitive.repeat((4, 4, 4))
sample[0].symbol = "Al"
cv = cs_binary.get_cluster_vector(sample)
print("团簇向量：", cv)
assert len(cv) == len(cs_binary)
```

这里使用单原子 BCC 原胞，`range(1, 4)` 取 1、2、3。与第二周的双原子常规胞区分。下一步可固定两个 Al 原子，改变它们的间距，比较团簇向量。对称等价的占位不应被误判为不同的物理环境。

### 5.3 换成论文四元团簇空间

```python
from ase.build import bulk
from icet import ClusterSpace

primitive = bulk("Mo", crystalstructure="bcc", a=3.31)
cs = ClusterSpace(primitive, cutoffs=[9.8, 7.0, 5.6, 4.8, 4.8],
                  chemical_symbols=["Ti", "Al", "Nb", "Zr"])
print(len(cs))
```

`bulk("Mo", ...)` 指定参考几何，允许的占位元素由 `chemical_symbols` 决定。截断列表从二体开始，限制团簇内最大的原子间距。

|团簇阶数|二体|三体|四体|五体|六体|
|---|---:|---:|---:|---:|---:|
|截断距离（Å）|9.8|7.0|5.6|4.8|4.8|
|论文模型对应参数数|78|343|1,302|306|126|

另有 1 个零体项、3 个单点项，共 2,159 个参数。练习时每次只改变一个变量：元素种类、截断距离或最高阶数，记录特征数与计算耗时。对照 [训练日志](/home/wangmin/work/5-2025/1-BCC/1-CE/46382468.out) 和 [icet 官方入门教程](https://icet.materialsmodeling.org/get_started/index.html)。

<a id="fit"></a>
## 6. 第四周：联合训练四元 CE

### 6.1 五个库只建立一个训练容器

把五个数据库副本放在练习目录的 `db/` 下，沿用上节四元 `cs`。原脚本依次加入 1–5、6、7、8、16 原子构型，全部读完后才拟合。它没有按二元、三元、四元逐级训练。

```python
from pathlib import Path
from ase.db import connect
from icet import StructureContainer, ClusterExpansion
from trainstation import CrossValidationEstimator

names = ["TiAlNbMoZr5.db", "TiAlNbMoZr6.db", "TiAlNbMoZr7.db",
         "TiAlNbMoZr8.db", "BCC_random.db"]
sc = StructureContainer(cluster_space=cs)
for name in names:
    path = Path("db") / name
    assert path.is_file(), path
    db = connect(str(path))
    for row in db.select("nowarning=Yes, Mo=0"):
        sc.add_structure(structure=row.toatoms(),
                         properties={"mixing_energy": row.mixing_energy})
    print(name, len(sc))

A, y = sc.get_fit_data(key="mixing_energy")
print(A.shape, y.shape)
opt = CrossValidationEstimator(fit_data=(A, y), fit_method="lasso",
                               alpha=1e-4, n_splits=10, seed=42)
opt.validate()
opt.train()
print(opt)
ce = ClusterExpansion(cluster_space=cs, parameters=opt.parameters, metadata=opt.summary)
# 如需保存，先确认输出是练习目录中的新文件
# ce.write("practice_quaternary.ce")
```

预期累计行数：428 → 2,172 → 2,895 → 3,794 → 4,454。矩阵 A 为 4,454 × 2,159，y 为每原子混合能。原脚本显式设置 LASSO 和 α，示例另按[归档元数据](work/Wang2026-model-metadata.json)写明折数和种子；还要核对标准化、打乱和样本顺序。

### 6.2 理解 LASSO 和三种误差

先学最小二乘回归，再比较 Ridge 的 L2 惩罚和 LASSO 的 L1 惩罚。LASSO 的目标可以写成：

$$
\min_{\mathbf J}\left[
\frac{1}{2N}\|\mathbf A\mathbf J-\mathbf y\|_2^2
+\lambda\|\mathbf J\|_1\right]
$$

λ 越大，压缩参数的作用通常越强。论文模型的 2,159 个参数中有 1,396 个非零。判断模型好坏应先明确误差在哪组数据上计算。

|归档指标|RMSE（meV/atom）|含义|
|---|---:|---|
|折内训练|8.127|每折拟合所用子集的误差|
|全量训练|8.440|全部样本重训后对原数据的误差，即第一周复算的值|
|十折验证|14.821|对未参与该折训练的样本做预测|

原模型的独立测试项为空。若想评估对未见成分的预测能力，可另做按成分分组的留出验证，让同一成分的不同排布留在同一组。这是后续建议，不是原论文已报告的结果。

### 6.3 分清能量模型和选样模型

|入口|输入与输出|值得学习的地方|
|---|---|---|
|[四元 CE](/home/wangmin/work/5-2025/1-BCC/1-CE/t2-construct_ce.py)|团簇向量 → 混合能|验证和最终训练的区别|
|[集成不确定度](/data2/wangmin/work/2023/4-ce/3-trainCE/18-2023-10-29/get_new_vasp/6-vasp_calc/1-uncertainty/t1-uncertainty.py)|20 个模型，每个用 80% 样本 → 能量均值与标准差|用模型分歧寻找可能值得补算的结构|
|[逻辑回归](/home/wangmin/work/5-2025/5-logistic/1-9.8_7_6_4.8/0-logistic_model/t1-fit_logistic_model.py)|团簇向量 → 弛豫后是否通过映射|区分分类标签和连续能量标签|

后两者可以作为五元样本选择的学习案例。未找到完整入选名单证明论文四元数据逐轮使用了它们。

<a id="mc"></a>
## 7. 第五周：用 mchammer 做有限温度模拟

### 7.1 先理解物理过程

正则系综固定原子数、体积、温度及各元素数目，尝试交换两种原子的占位。按 Metropolis 规则，降能交换可接受；升能交换的接受概率为：

$$
P=\min\left(1,\exp[-\Delta E/(k_{\mathrm B}T)]\right)
$$

这里 ΔE 是交换造成的**超胞总能变化**。本项目 CE 拟合的是每原子能，MC 计算器负责相应缩放。温度改变的是接受概率，同一个 CE 可以在多个温度下使用。掌握正则系综后，再学习如何在半巨正则系综中通过化学势差控制成分。

### 7.2 从一个成分、一个温度开始

1. 先用 `ClusterExpansion.read` 读取可信的模型副本，调用 `ce.predict(atoms)` 检查单个构型。
2. 用 `generate_sqs_from_supercells` 生成特殊准随机结构（SQS），检查元素数是否为整数且符合目标成分。选择与 CE 相容的超胞。
3. 在独立练习目录做单温度短试算，观察能量和交换接受率。下面以已有 `POSCAR` 和四元模型副本为输入。
4. 再做连续降温，把上一个温度的末态作为下一温度初态。每个成分、温度和随机种子保留唯一的轨迹名。

```python
from pathlib import Path
from ase.io import read
from icet import ClusterExpansion
from mchammer import DataContainer
from mchammer.calculators import ClusterExpansionCalculator
from mchammer.ensembles import CanonicalEnsemble

atoms = read("POSCAR")
ce = ClusterExpansion.read("mixing_energy.ce")
print("初态能量（eV/atom）：", ce.predict(atoms))
calc = ClusterExpansionCalculator(atoms, ce)
out = Path("practice_T1000_seed42.dc")
if out.exists():
    raise FileExistsError(out)

mc = CanonicalEnsemble(structure=atoms, calculator=calc, temperature=1000,
                       random_seed=42, dc_filename=str(out),
                       trajectory_write_interval=200)
mc.run(number_of_trial_steps=10 * len(atoms))
dc = DataContainer.read(str(out))
print(dc.data.tail())
```

示例会写入新的 .dc 文件。10N 步和 seed=42 是练习设置，不代表原始 MC 种子或平衡标准。检查环境对应的 API 后再运行。先画 potential 随步数的变化，比较不同时间窗口的均值、波动及自相关。能量观测频率与构型保存频率可能不同。

### 7.3 论文参数和验收条件

|项目|论文基准|
|---|---|
|超胞|10 × 10 × 10 个 BCC 常规胞，2,000 原子|
|温度|3,000 K 降至 300 K，间隔 100 K，共 28 档|
|每温度步数|240,000 次尝试，即 120N|
|末段采样|40,000 次尝试，每 200 步保存，对应 200 帧|

历史脚本采用 100N + 20N 的两阶段设置，与上述算术相符。200 帧不保证相互独立，原始生产模型、初态、随机种子和续算记录仍需确认。对照 [SQS 脚本](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/before/sqs/0-get_SQS.py)、[历史 MC 入口](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/before/tmp-TiZr/2-1-canonical_ensemble.py) 和 [能量统计](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/t1-3-collect_E.py)。

<a id="csro"></a>
## 8. 第六至七周：CSRO、局域成分与特征温度

### 8.1 第六周：用近邻统计理解 Warren–Cowley 参数

$$
\alpha_{ij}^{(n)}=1-\frac{P_{ij}^{(n)}}{c_j}
$$

以 i 为中心，P 是指定邻域内邻居为 j 的条件概率，cⱼ 是 j 的全局原子分数。α 小于零表示比随机情况更常相邻，等于零对应随机基准，大于零表示较少相邻。若元素缺失，相关 WC 应标缺失，不能强行填零。

下面用 ASE 的 `neighbor_list` 对理想 BCC 单帧做一次可检查的练习。这里的标量截断是两原子间距，不能与 `NeighborList` 中每个原子的半径列表混用。

```python
import numpy as np
from ase.io import read
from ase.neighborlist import neighbor_list

atoms = read("POSCAR")
symbols = np.asarray(atoms.get_chemical_symbols())
i, j = neighbor_list("ij", atoms, cutoff=3.0)
mask = symbols[i] == "Al"
c_zr = np.mean(symbols == "Zr")
if mask.any() and c_zr > 0:
    p_zr_given_al = np.mean(symbols[j[mask]] == "Zr")
    print("Al–Zr WC =", 1 - p_zr_given_al / c_zr)
print("每个位点的近邻数及频数：", np.unique(
    np.bincount(i, minlength=len(atoms)), return_counts=True))
```

**验证顺序：**

1. 对晶格常数 3.31 Å 的理想周期 BCC，3.0 Å 半径应覆盖 8 个第一近邻；3.5 Å 覆盖 8+6=14 个近邻。后一种是累计前两层。要单独分析第二壳，需同时指定距离下界和上界。
2. 先对同一帧核对元素顺序、周期边界和邻居数，再按相同帧集合、权重和邻域定义比较多帧结果。
3. 比较原始表和平滑表。Al13 的 300 K 第一近邻 Al–Zr WC，原始矩阵约 −2.315943，绘图表约 −2.308350。单帧练习不必等于多帧统计。

原始证据：[300 K 矩阵](/home/wangmin/work/5-2025/1-BCC/5-Al13/1-BCC/canonical_ensemble/3-csro/300K/ball_0_3/csro.dat)、[平滑脚本](/home/wangmin/work/5-2025/1-BCC/5-Al13/1-BCC/canonical_ensemble/3-csro/a3-1-smooth_data.py)、[绘图表](/home/wangmin/work/5-2025/1-BCC/5-Al13/1-BCC/canonical_ensemble/3-csro/csro.csv)。

### 8.2 第七周：用 Ward 聚类识别局域富集区

WC 回答“谁更愿意相邻”，而局域成分聚类回答“不同位置的化学环境是否相似”。把每个原子周围的 Ti、Al、Nb、Zr 分数排成一行，2,000 个原子形成 2,000 × 4 的矩阵 X。部分历史程序保留全零 Mo 列。这里的行对应一帧中的原子，与训练 CE 时一行代表一种构型不同。

```python
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.metrics import silhouette_score, davies_bouldin_score

# X 由每个中心原子的局域成分向量组成
assert np.allclose(X.sum(axis=1), 1, atol=0.003)
Z = linkage(X, method="ward")
dmax = Z[-1, 2]
d12 = Z[-1, 2] - Z[-2, 2]
labels = fcluster(Z, t=2, criterion="maxclust")
if 1 < len(np.unique(labels)) < len(X):
    print("SC =", silhouette_score(X, labels))
    print("DB =", davies_bouldin_score(X, labels))
print("末次合并高度、末两次高度差：", dmax, d12)
```

原程序用末次合并高度表征局域环境差异（LAED）。先固定邻域、中心是否计入、计数或分数、是否标准化，再比较不同温度。Al13 数据中 300 K 的 200 帧轮廓系数均值约 0.529。聚类标签只表示环境分组，不能替代晶体结构鉴定。

代码：[局域成分](/home/wangmin/work/5-2025/1-BCC/5-Al13/1-BCC/canonical_ensemble/5-AHC/t1-calc_local_conc.py) · [Ward 树高](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/t4-2-calc_dmax_single.py) · [聚类质量](/home/wangmin/work/5-2025/1-BCC/5-Al13/1-BCC/canonical_ensemble/5-AHC/t3-calc_internal_validity.py)。

### 8.3 从曲线提取特征温度

下面对应论文图 11 候选分支中的单个元素对。输入为同一成分、同一邻域、尚未平滑的 WC 序列。先检查温度唯一、等间隔、无缺失，避免把不同成分或多帧直接拼成一条曲线。

```python
import numpy as np
from scipy.signal import savgol_filter

def wc_peak_temperature(T, y):
    T, y = np.asarray(T, dtype=float), np.asarray(y, dtype=float)
    assert T.ndim == 1 and T.shape == y.shape and len(T) >= 5
    assert np.isfinite(T).all() and np.isfinite(y).all()
    order = np.argsort(T)
    T, y = T[order], y[order]
    assert np.all(np.diff(T) > 0) and np.allclose(np.diff(T), T[1] - T[0])
    smooth = savgol_filter(y, 5, 2)
    dy = savgol_filter(np.gradient(smooth, T), 5, 2)
    d2y = np.gradient(dy, T)
    return T[np.argmax(np.abs(d2y))]
```

- **有序化特征温度**：优先分析 Al–Zr、Al–Nb、Nb–Zr 第一近邻 WC。上述函数只给单对候选峰，最终三对汇总还涉及工作簿审核。参见 [WC 求峰脚本](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/3-Tc/11-max_three/6-hand2_length5/t11-1-1-calc_Tc.py)。
- **相分离特征温度**：先对每个温度的 LAED 做帧平均，再平滑和两次求导。根目录版本不额外平滑一阶导，见 [Tps 计算脚本](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/t4-5-calc_Tps.py)。
- **判读**：始终同时画原始曲线、平滑曲线和导数。弱信号、端点峰、多个近似峰须单独标注。Ti₅₀Al₃₀Nb₂₀ 在论文对应版本中约为 1,700 K 和 300 K，后者位于扫描下限，不能断言真实相变恰在 300 K。其他同名表的版本差异见 [科研分析第 2.5 节](科研分析.md#temps)。

<a id="dft"></a>
## 9. 进阶：补充 DFT 训练数据

当现有模型对目标成分预测分歧较大，或低能排布缺少 DFT 参照时，再学习这条路线。

1. **先完成单构型计算。** 学会检查 POSCAR、INCAR、KPOINTS、POTCAR、OUTCAR，辨认电子和离子步是否收敛。先统一纯元素参考能和计算精度。
2. **结构与提交。** 用 pymatgen 的 `AseAtomsAdaptor` 转换 ASE 结构，monty 加载 YAML，atomate 生成任务依赖，FireWorks 管理工作流，Slurm 调度。逐条保存结构标签、任务编号及实际输入。
3. **查询结果。** 用任务标签从 MongoDB 找到同一个构型的体积弛豫和静态任务，排除重复、缺失或失败的记录。
4. **回写和筛选。** 计算每原子混合能与畸变能，用 `map_structure_to_reference` 核查弛豫结构能否映射回理想 BCC。将能量、警告和结构标识写入新版本数据库，保留原始记录。
5. **重新训练。** 在同一固定测试集上比较补算前后误差、低能构型排序和 MC 结果，判断新样本是否有用。

|项目 YAML 中的阶段|ISIF|ENCUT（eV）|reciprocal_density|目的|
|---|---:|---:|---:|---|
|体积弛豫|7|350|80|先调整体积|
|固定体积和形状|2|350|80|放松内部原子坐标|
|完全弛豫|3|520|120|联合优化晶胞和原子位置|
|静态计算|需确认|需确认|需确认|读取最终能量；需查实际任务输入|

参考 [四步 YAML](/home/wangmin/work/icet/sjtu_icet.yaml)、[结构挑选](/home/wangmin/work/5-2025/1-BCC/2-vasp_calc/t1-get_tags.py)、[工作流提交](/home/wangmin/work/5-2025/1-BCC/2-vasp_calc/t3-2-calc_vap.py)、[回写程序](/home/wangmin/db/6/t3-update_db.py)。挑选示例先筛五种元素都出现的构型，再以种子 1 抽取 200 条，不能作为论文四元选样清单。

<a id="reading"></a>
## 10. 源码精读顺序与第八周研究任务

### 10.1 按数据流精读十个入口

每读完一个脚本，试着回答：它读什么？每行数据代表什么？哪些参数会改变物理结论？输出由谁继续使用？

|顺序|入口|要弄清的问题|
|---|---|---|
|1|[六原子枚举](/data2/wangmin/work/2023/4-ce/3-trainCE/18-2023-10-29/get_new_vasp/1-get_db/t1-enumerate_structure.py)|为什么用单原子原胞？标签为什么接在 2,474 之后？|
|2|[DFT 回写](/home/wangmin/db/6/t3-update_db.py)|参考结构、弛豫结构、能量标签和映射警告分别来自哪里？|
|3|[CE 训练](/home/wangmin/work/5-2025/1-BCC/1-CE/t2-construct_ce.py)|五库怎样合并？为什么只建一个容器？|
|4|[预测导出](/home/wangmin/work/5-2025/1-BCC/1-CE/t3-get_data.py)|为什么 data.csv 是训练后的输出？|
|5|[SQS 生成](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/before/sqs/0-get_SQS.py)|成分分数怎样转成超胞内各元素的整数数目？|
|6|[历史 MC 入口](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/before/tmp-TiZr/2-1-canonical_ensemble.py)|如何平衡、采样、续算和传递末态？|
|7|[能量与熵汇总](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/t1-3-collect_E.py)|何时对总能取平均，何时除原子数？|
|8|[图 3 数据与绘图](/home/wangmin/work/5-2025/1-BCC/5-Al13/1-BCC/canonical_ensemble/t1-2-plot_fig3.py)|哪些数据直接来自表格，哪些图中标注是常量？|
|9|[局域环境聚类](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/t4-2-calc_dmax_single.py)|局域成分是否包含中心原子？最后一次合并高度代表什么？|
|10|[特征温度提取](/home/wangmin/work/5-2025/1-BCC/4-Ti_AlNbZr/3-Tc/11-max_three/6-hand2_length5/t11-1-1-calc_Tc.py)|温度排序、窗口、导数和元素对选择如何影响结果？|

### 10.2 把学习成果转化为五元研究方案

- [ ] **四元基准**：保存训练标签、特征矩阵尺寸、折划分、误差、模型摘要和环境信息。能解释 8,371 → 4,454 的筛选过程。
- [ ] **单成分基准**：从 SQS 开始完成一次降温，记录种子、步数、采样间隔、平衡判据与重复试验差异。
- [ ] **独立交叉检查**：同一帧上分别用 ASE 和原工具计算 WC；在同一批帧上核对平均值，再比较平滑和峰温。
- [ ] **公平比较四元与五元**：先在共同的不含 Mo 留出构型上比较两类模型。用独立含 Mo 的 DFT 数据检验五元模型，不能把含 Mo 的构型交给四元 CE 直接预测。
- [ ] **设计补算集**：固定 Mo 取代谁、哪些元素分数保持不变。结合模型分歧、低能构型、目标成分覆盖和映射通过率挑选新样本。对比时保持温度网格、邻域定义和统计口径一致。

建议第一份研究产物是一张可追溯的对照表：每行对应一个成分和温度，至少保留模型标识、原子数、随机种子、有效帧数、各元素对 WC 均值与波动、LAED 及其波动。这样可以区分成分效应、模型变化和采样误差。
<!--stackedit_data:
eyJoaXN0b3J5IjpbNzc2NTQ0MV19
-->