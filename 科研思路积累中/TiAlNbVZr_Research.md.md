# Ti–Al–Nb–V–Zr 多主元合金的化学短程有序、成分起伏与 Laves 相析出

**文献调研与研究方案** · 检索截至 2026 年 12 月 16 日 · 整理于 2026 年 12 月 17 日

## 选题建议

建议以 **Al₀.₅NbTiVZr** 为主样，研究一个可以用实验检验的问题：当体心立方（BCC）母相中出现富 Al–Zr 区域时，局部 V 浓度和近邻配位能否帮助预测该区域将形成 B2 有序畴、C14 Laves 相，还是其他 Zr–Al 金属间化合物？

选择这一成分有两个依据。它在 1200 °C 退火 24 h 后已经含有约 14% 的 C14，随后在 1000 °C 保温 100 h 后增至约 39%，有明确的增量可供解释 [01]。同时，已有研究用五元机器学习势研究短程有序和拉伸响应 [12]。下一步更值得验证的是模型对不同相的能量排序、局部元素分配和界面环境的预测能力。

**推荐的起步顺序**

1. 用 Al–V–Zr 和 Nb–V–Zr 三元体系检验 C14 与 C15 的结构和占位竞争 [38, 40]。
2. 用无 V 的 Ti–Al–Nb–Zr 和无 Al 的 Ti–Nb–V–Zr 分别检验母相有序、成分起伏和分相倾向 [17, 21–24]。
3. 回到五元体系，分别用整体成分、实测基体成分和第二相成分建模，比较计算结果与退火实验 [01, 06, 10]。

> 文中方括号内的数字对应第 7 节的文献编号。第 2 节的相分数和局部成分来自原文，表观分配系数由原文数据计算。第 4–6 节提出待检验的假设与研究方案，尚未执行新计算或实验。

## 1. 合金体系与文献分布

本次覆盖 1 个五元体系、5 个四元组合与 10 个三元组合。以局部有序、成分起伏和相选择为主线，同时考察密度泛函理论（DFT）、团簇展开（CE）和机器学习原子间势（MLIP）的可复用程度。

| 优先任务 | 体系与主归类篇数 | 可直接借鉴的证据 | 最值得补的工作 |
| --- | --- | --- | --- |
| 连接实验和计算 | TiAlNbVZr　16 | Al、Zr 梯度，B2 纳米析出，DFT–MC 及五元 NEP [01, 06, 09–13] | 在实测基体和第二相成分附近比较自由能，并验证晶界与晶内差异。 |
| 母相的成分起伏 | TiAlNbZr　2、TiNbZr　2 | 两套 CE 的取样方式互补 [17, 27] | 用相同统计量对照加入 V 前后，检查同成分有序是否伴随长波涨落。 |
| 无 Al 对照 | TiNbVZr　4 | Ti–Zr 短程有序、双 BCC、C15 及总散射 [21–24] | 测试冷却路径与 V 变化，区分成分分配和结构转变。 |
| 无 Zr 或无 Nb 对照 | TiAlNbV　2、TiAlVZr　2 | 无 Zr 的 B2 有序模型及无 Nb 的 B2 结构参照 [19, 20, 25, 26] | 区分 Al–Ti 子晶格偏好与 Al–Zr 富集，比较去除 Nb 前后。 |
| Laves 多型 | NbVZr　2、AlVZr　1 | Nb 占位与 C14/C15 稳定性、Al/V 置换 [38–40] | 对同成分 C14/C15 比较多个占位，不把富 Zr 颗粒统一指定为 ZrV₂。 |
| 机器学习势训练 | TiAlNb　5、TiAlV　3 | 深度势、NEP、矩张量势（MTP）、基础势微调 [29–36] | 复用选样和测试方法。三元势的元素范围不覆盖五元。 |
| 相图和竞争相 | TiAlZr、TiVZr、TiNbV、AlNbZr、AlNbV 各 1 | HCP 体系的有序动力学、三元等温截面与热力学描述 [37, 41–44] | 为多相自由能计算补齐参照结构，筛查可能遗漏的相。 |
| 待补证据 | AlNbVZr　0 | 本次未核实到足以作为主依据的直接研究 | 可作为无 Ti 的理论桥接体系，先做少量 DFT，避免将检索空缺写成首创。 |

**怎样理解“研究最多”**　样本包含三元 18 篇、四元 10 篇、五元 16 篇。三元合计涵盖 10 种组合，五元只有 1 种，不能只按合计数判断成熟度。排除五元后，28 篇子体系论文的主体系中 Ti 出现 23 次，Nb 20 次，Al 18 次，V 17 次，Zr 16 次。按单个子体系看 TiAlNb 最多。就 C14 机理而言，Al、V、Zr 更关键。

按研究任务定向抽样，每篇只给一个主体系。多体系论文只计本报告选取的主要分支。例如 [21] 同时涉及两个三元，归入四元。篇数反映此文献表的覆盖度，不能当作数据库总发文排名。

## 2. 热处理实验与 C14 相的元素分配

### 2.1 Al 含量和退火温度的影响

Yurchenko 等 [01] 先在 1200 °C 退火 24 h，随后取不同试样分别在 1000 °C 或 800 °C 保温 100 h，空冷。下表整理原文表 1–3 和第 3 节。每列对应一种处理状态，两个中温步骤互相独立。

| AlₓNbTiVZr | 1200 °C / 24 h | 再经 1000 °C / 100 h | 再经 800 °C / 100 h |
| --- | --- | --- | --- |
| x = 0 | 以 BCC 为主 | 富 Zr HCP 35%，C15 19% | 富 Zr HCP 37%，C15 17% |
| x = 0.5 | C14 14 ± 2%，Zr₂Al 型 3% | C14 39 ± 3%（粗 4%，细 35%），Zr₂Al 型 13% | 粗颗粒 13%，另有细颗粒分布在分解基体内。原文在基体内报告 37%，统计范围不同。 |
| x = 1 | C14 21%，Zr₂Al 型 12% | C14 26%，Zr₂Al 型 22% | C14 16%，Zr₂Al 型 30% |
| x = 1.5 | C14 16%，Zr₂Al 型 30% | C14 28%，另有 AlNb₂ 型 σ 相约 20% | C14 29%，另有 AlNb₂ 型相约 7% |

> **主样选 x = 0.5 的理由**　1000 °C 组 C14 增加约 25 个百分点且有细颗粒可观察，等原子比组只增加约 5 个百分点。前者适合研究析出的增量，后者能检验 Zr–Al 竞争相。但终态组织本身无法区分新形核、已有颗粒长大与冷却产物。

### 2.2 Al₀.₅NbTiVZr 的局部成分（at.%）

| 状态与区域 | Ti | Al | Nb | V | Zr |
| --- | --- | --- | --- | --- | --- |
| 整块合金实测 | 21.9 | 11.4 | 21.6 | 22.3 | 22.8 |
| 1200 °C 基体 | 24.7 | 9.5 | 25.8 | 20.8 | 19.2 |
| 1200 °C C14 | 8.6 | 19.5 | 11.6 | 28.3 | 32.0 |
| 1000 °C 基体 | 28.8 | 6.1 | 30.6 | 21.5 | 13.0 |
| 1000 °C C14 | 10.8 | 16.8 | 14.1 | 28.9 | 29.4 |
| 1000 °C 浅色第二相 | 16.6 | 17.7 | 12.4 | 16.1 | 37.2 |

### 2.3 表观分配系数

根据 [01] 表 2 中 1000 °C 退火后的实测值，定义元素 $i$ 的表观分配系数为

$$
K_i = \frac{c_i^{\mathrm{C14}}}{c_i^{\mathrm{BCC}}}
$$

| 元素 | Al | Zr | V | Nb | Ti |
| --- | ---: | ---: | ---: | ---: | ---: |
| $K_i$ | 2.75 | 2.26 | 1.34 | 0.46 | 0.38 |

这些比值反映该热处理状态下的元素分配，尚未证明各相达到平衡。

C14 与浅色颗粒的 Al 含量相近，但 V 分别为 28.9 和 16.1 at.%。由此可以提出一个问题。在局部 Al、Zr 浓度相近时，V 的信息能否提高对结构类型的预测能力？这组数据只能提出假设，尚未控制 Zr、Nb、Ti 的差异。

> **鉴相分歧值得单独处理**　[01] 用 Zr₂Al 型描述浅色颗粒，[02, 03] 在有重叠成分的系列中报告 Zr₅Al₃ 型。两者应列作独立候选结构。不能用 EDS 原子比替代衍射定相，也不可把各文的浅色颗粒直接合并。另需区分 [06] 的铸态面积分数与这里的热处理后体积分数。

### 2.4 从三元多型竞争到五元析出

- **Al–V–Zr**　Zr(V₁₋ₓAlₓ)₂ 的富 V 端倾向立方 MgCu₂ 型 C15，富 Al 端倾向六方 MgZn₂ 型 C14。单晶衍射还能约束 Al 和 V 在不同晶位上的分布 [40]。
- **Nb–V–Zr**　等原子比合金中观察到 C14 和 C15 共存。在所考察的 Zr 位替换路径上，Nb 降低了两相的形成焓 [38]。五元样中 Nb 相对富集在 BCC，与这一结果可以同时成立。前者描述相间分配，后者描述指定结构中的替位效应。
- **Ti–Al–Nb–V–Zr**　透射电子显微镜（TEM）与选区电子衍射（SAED）支持部分铸态样品中存在 ZrAlV 型 C14 [06]。实测颗粒仍含 Ti 和 Nb，计算时需要允许多元素占位。

## 3. 计算方法与可复用资源

### 3.1 三个格点模型与一个五元机器学习势

| 研究 | 样本和方法 | 复现目标与限制 |
| --- | --- | --- |
| Xun 等 [27] | 每个体系 500 个等摩尔 BCC 超胞，每胞 128 原子，DFT + icet。另用 250 原子、600 K 的直接 DFT–MC 作比较。 | 复现 Ti–Zr 近邻偏好和涨落分析。固定配比训练不能保证跨成分化学势准确。 |
| Wang 等 [17] | 最多 16 原子的小胞，8371 个候选中保留 4454 个可映射 BCC 的结构。CE–MC 结合 Warren–Cowley 和成分起伏分析。 | 低 Zr 区可能同成分有序，高 Al、Zr 促进起伏。将脱离 BCC 的弛豫结构另存作新相候选。文中 Ti₅₈Al₁₃Nb₁₄Zr₁₅ 的富集区弛豫指向 α₂。 |
| Körmann 等 [19] | 初始 200 个 250 原子构型，迭代至 547 个训练、60 个验证样本。低秩格点势结合 5488 原子的蒙特卡洛（MC）模拟。 | 无 Zr 的 B2 占位与热容峰是复现目标。约 1700 K 不可移作五元分离温度。 |
| Zhang 等 [12] | SQS、应变、扰动及 AIMD 起步，经 DP-GEN 选样、DFT 标注和 NEP 训练。报告能量与力 RMSE 为 6.6 meV/atom 和 0.1625 eV/Å。 | 已研究四种 Al 浓度的短程有序和拉伸。公开正文未见针对 C14/C15 能差、界面、交换能的独立验证。DP-GEN 承担选样，最终势为 NEP。 |

### 3.2 五元短程有序模型已经覆盖哪些问题

Qiu 等 [04] 比较了有序与无序构型的稳定性和力学性能，发现 Al–Zr 键对所考察的有序构型尤为重要。Chen 等 [09] 在 300 K 下使用 56 或 80 原子的超胞进行 3000 步 DFT–MC 采样，讨论了近邻配对和层错能。小体系结果适合检验局部能量变化，对长波成分起伏的分辨能力有限。

Zhang 等 [12] 的五元势以特殊准随机结构（SQS）为起点，加入体积应变、随机位移和第一性原理分子动力学（AIMD）样本。作者通过主动学习筛选高不确定度构型，最终训练神经进化势（NEP）。

```mermaid
flowchart TD
    A["SQS、应变、扰动与 AIMD"] --> B["初始 DFT 数据"]
    B --> C["训练 NEP"]
    C --> D["DP-GEN 探索与评估"]
    D --> E{"需追加标注吗？"}
    E -->|是| F["高不确定度构型的 DFT 标注"]
    F --> C
    E -->|否| G["混合 MC/MD 模拟"]
    G --> H["短程有序与拉伸响应"]
```

该文报告能量、力和维里量的均方根误差分别为 6.6 meV/atom、0.1625 eV/Å 和 34.9 meV/atom。模拟中 Al–Zr 近邻倾向明显，Al–V 近邻相对受抑。两种元素仍可能在更大的空间尺度共同富集，需分别计算近邻配位和区域成分。

### 3.3 子体系势函数与数据

| 体系 | 代表工作 | 可借鉴的方法 |
| --- | --- | --- |
| TiAlNb | [30–33] | 深度神经网络、NEP、矩张量势与主动学习的跨相验证 |
| TiAlV | [35, 36] | MTP 的混合 MC/MD 模拟、基础势微调与温压覆盖范围测试 |
| TiNbZr、TiNbVZr、TiVZr | [21] | 同一 DFT–MC 方法下比较 Ti–Zr 配对、Nb–Nb 团聚与 Zr–V 配对 |

### 3.4 模型及数据获取途径

- [NIST 势库](https://www.ctcms.nist.gov/potentials/system/V/)中搜索 Nitol 和 Al–Ti–V。[35] 提供 AlTiV.mtp、mlip.ini 及相关链接，可用来跑通混合 MC/MD。它不含 Nb、Zr。

- [TiAlNb 的 NEP 仓库](https://github.com/Ricky-Zhao/NEP-TiAlNb-Potential)写明训练集暂未公开。[12] 的五元数据和代码由通讯作者按请求提供，势文件可得性需另行核实。

- 含 Ta 的六元方法参照，单列且不计入 44 篇。Müller 与 Natarajan 的 [Acta Materialia 论文](https://doi.org/10.1016/j.actamat.2024.119995)讨论反位缺陷稳定有序析出物。[Materials Cloud 数据](https://archive.materialscloud.org/records/3t20t-26564)有六元 BCC 有序构型和转变路径，下载包 246.2 MiB。先核查无 Ta 子集、能量参考和计算参数，再决定能否复用。此处核实到文件说明，未对数据重算。

- 另一个常见误区是把[NbTiVZr 二元子系的 CE 与神经网络](https://doi.org/10.1007/s11669-023-01055-x)当成四元分子动力学势。该工作预测二元混合焓与短程有序的关系，不能直接给出四元原子力。

## 4. 科学问题与可检验假设

### 4.1 有序化、成分起伏和析出能否分开识别？

同成分的 B2 有序化可以只涉及原子在两个子晶格间重新分布。成分分离需要证明不同区域出现稳定的成分差异。C14 析出还需要确认晶体结构。对于这些过程，应分别报告有序转变温度、分相边界和特定时效制度下的析出观测温度。单个热容峰或一个退火温度下的组织不能同时确定三者。

### 4.2 局部化学环境能否预测新相？

下图表示需要检验的几种可能路径。每条虚线都代表假设。应允许不同相独立形核，也应考虑已有颗粒长大和冷却过程对最终组织的影响。

```mermaid
flowchart TD
    A["高温 BCC 母相"] -.-> B["局部化学短程有序"]
    A -.-> C["纳米尺度成分起伏"]
    B -.-> D["B2 有序畴"]
    B -.-> E["富 Al–Zr 区域"]
    C -.-> E
    E -.-> F["不同的 V 浓度与近邻配位"]
    F -.-> G["C14 或 C15 Laves 相"]
    F -.-> H["其他 Zr–Al 金属间相"]
```

| 待检验假设 | 优先比较 | 哪些结果会削弱假设 |
| --- | --- | --- |
| 加入 V 改变有序化与分相的相对次序 | 相同 Al、Zr 含量下的两条 V 替换线 | 两个特征温度的相对变化小于不确定度 |
| Al–Zr 近邻偏好可预测后续 C14 析出 | 相同局部成分下，不同短程有序程度的区域 | 控制局部成分后，近邻信息没有额外预测能力 |
| V 参与选择 C14、C15 或其他 Zr–Al 相 | 同成分多型能差、占位与分时表征 | V 的富集只发生在第二相已经形成之后 |
| 现有五元势可以外推至析出研究 | 未参加训练的 Laves、反位和界面构型 | 相对能量排序错误，或误差与关键能差相当 |

## 5. 建议的科研路线

```mermaid
flowchart TD
    A["DFT 参考构型"] --> B["BCC 格点 CE"]
    A --> C["C14、C15 及竞争相的稳定性"]
    B --> D["MC 温度与成分扫描"]
    D --> E["CSRO、B2 与成分起伏"]
    E --> F["多相机器学习势的选样与验证"]
    C --> F
    F --> G["混合 MC/MD 与界面模拟"]
    G --> H["相选择预测"]
    H --> I["分时退火、衍射与局部成分验证"]
```

**模型边界**　固定 BCC 晶格的 CE 描述该晶格上的化学重排，不能直接模拟从 BCC 到 C14 的完整结构变化。多相热力学比较需要各候选相的独立能量模型。界面重构和原子位移需要进一步使用允许原子离开格点的模型。

### 5.1 成分设计与对照组

- **复现组。** 先做 AlₓNbTiVZr，x = 0、0.5、1，对应名义 Al 含量 0、11.11、20 at.%。如需加密，在 x = 0.25、0.75 补点。为解释 [01]，分别模拟名义整体配比和实测 BCC 基体。原始化学配比决定全局物料平衡，初始基体成分用于局部析出研究。

- **独立替换组。** 以 Ti₂₅Al₁₀Zr₂₀Nb₄₅₋ᵧVᵧ（at.%）为建议计算线，y = 0、10、20、30。y = 20 接近 [01] 高温基体，y = 0 接入无 V 四元。固定 Al 和 Zr，考察 V 替换 Nb 的净效应。再以 Al₁₀Zr₂₀Nb₂₅Ti₄₅₋ᵧVᵧ 做 V 替换 Ti 的对照，y = 20 是共同点。两条线的差别有助于识别 Nb 或 Ti 减少带来的混杂。

- **外部检验组。** [10] 中 Ti₃₆Nb₃₁V₁₇Al₈Zr₈ 与 Ti₃₅Nb₃₀V₁₅Al₁₀Zr₁₀ 的组织不同。先按文中处理条件验证“有无 Laves”，再用衍射确认多型。中间的 Ti₃₅.₅Nb₃₀.₅V₁₆Al₉Zr₉ 可作预测点。不要把 8–10 at.% 解释成普适临界值。

建议计算的 V 替换 Nb 系列如下。各列均为 at.%，除与文献对照的用途外，这些配方的相稳定性尚待计算。

| y | Ti | Al | Nb | V | Zr |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 25 | 10 | 45 | 0 | 20 |
| 10 | 25 | 10 | 35 | 10 | 20 |
| 20 | 25 | 10 | 25 | 20 | 20 |
| 30 | 25 | 10 | 15 | 30 | 20 |

### 5.2 DFT 能量排序与竞争相

用同一套收敛的 DFT 设置计算 BCC 无序 SQS、若干 B2 占位、C14、C15 和富 Al–Zr 相，按成分补充 HCP、α₂、O、σ 和可能的三元化合物。三元从 Zr(V₁₋ᵤAlᵤ)₂ 起步，取 u = 0、0.125、0.25、0.375、0.5。区分 C14 的 4f、2a、6h 位，改变 Al/V 分布，随后引入 Nb、Ti 替代和反位。与 [38, 40] 的实测占位及相对稳定性对照。

同成分时定义 ΔE = E(C14) − E(C15)，单位为每原子能量，负值表示该占位下 C14 在 0 K 更低。每一相都要搜索多种占位并检查弛豫后结构。若能差与数值误差或模型不确定度相当，报告为未分辨。对不同成分的基体与析出物，要以统一参考态求凸包或有限温度多相自由能最小化，满足质量守恒。可用 $g^p(\mathbf c,T)-\sum_i \mu_i^{\mathrm{BCC}} c_i$ 的最小值评估相 p 相对母相切平面的化学驱动力，另计共格弹性和界面成本。

### 5.3 BCC 团簇展开与蒙特卡洛采样

从二体与短程三体开始拟合 BCC–CE，交叉验证按成分族和结构原型分组。初始集合覆盖小胞有序结构、随机或 SQS 大胞和两条扰动线。将严重偏离 BCC 的结构分流复核，保留为离格势样本。用多个拟合模型对 MC 中能量分歧大的局部环境追加 DFT，并保留独立测试集。

对第 $n$ 个近邻壳层，Warren–Cowley 参数定义为

$$
\alpha_{ij}^{(n)} = 1 - \frac{P^{(n)}(j\mid i)}{c_j}
$$

其中 $P^{(n)}(j\mid i)$ 表示以元素 $i$ 为中心，在第 $n$ 个近邻壳层遇到元素 $j$ 的条件概率，$c_j$ 为参考区域中元素 $j$ 的原子分数。

| 要区分的现象 | 计算量 | 需要排除的误判 |
| --- | --- | --- |
| 化学短程有序（CSRO） | 统计前 3 个近邻壳层中所有元素对的 Warren–Cowley 参数。负值代表该对高于随机概率。 | 对照同配比随机置换，在分相区按局部组成或单相区域重算，避免用偏析冒充短程有序。 |
| B2 长程有序 | 两子晶格各元素占位差、B2 超点阵峰和有序畴尺寸。看有序参数随体系尺寸与温度变化。 | 反相畴会抵消全局信号，同时看局部有序度和空间相关。成分均匀时也能有序。 |
| 成分起伏或分离 | 多尺度分箱浓度方差减去随机基线，计算浓度结构因子矩阵 Sᶜᶜ(q) 的最大特征值和本征向量。用最小非零 q 附近及有限 q 峰检查富集模式。 | 固定总成分时 q = 0 被约束。检查尺寸、平衡和多次独立采样。低 q 增强不能独立证明调幅分解或 C14 已形成。 |

首轮可在 800–1800 K 内每 100 K 做筛查，增设 1073、1273、1473 K 文献锚点。遇峰后用更小步长、不同尺寸和相反温度路径复核。先检查固相适用范围，若超出固相线或 BCC 失稳，仅作为受约束模型结果。通过热容、有序参数涨落和尺寸效应识别有序转变，通过相共存和自由能定位分相。MC 步数不能直接换算为时效时间。

### 5.4 多相机器学习势的训练与验证

先用独立的 DFT 测试集检验五元势的 B2 反位能、Al/V/Nb 交换能、C14 和 C15 位点能差、相间能差以及晶界环境。若现有势不适用或不可取得，分别从 BCC/B2、两种 Laves、富 Zr 竞争相、应变与热扰动、界面及过渡构型主动选样。保留整个成分或界面家族作外测，不能只随机拆分相邻 MD 帧。用带晶核和不带晶核的独立模拟研究生长倾向。晶核生长不能证明均匀形核，定量速率还需扩散势垒和稀有事件方法。

### 5.5 分时退火与实验验证

对 x = 0.5 主样先记录高温处理后的基线，按原文复现 1000 °C / 100 h，再补 1 h、10 h 和 800 °C 对照。每个时间点分空冷与快冷样，先从关键点做起。记录晶界和晶内粒子数密度、尺寸、相分数及各自误差。用 TEM 多带轴 SAED 与原子分辨 STEM 验证 C14/C15 堆垛，配合 EDS 或 APT 量化分配。B2 用超点阵反射和暗场成像，短程有序用漫散射或总散射约束，APT 负责纳米成分。同步控制 O、N 含量与凝固偏析。

> **如何检验 V 的预测价值**　比较只用局部 Al、Zr 浓度的基线模型和再加入 V、Nb、近邻有序参数的模型。用不同成分或独立试样外测，预测后续 C14 的出现或增量。若加入 V 后没有增益，或富集仅出现在已存在的界面，应收缩为相间分配或异质形核研究。若无法追踪同一区域的时间演化，只报告统计关联。

**资源有限时的起步方案**　先做 Al–V–Zr 与 Nb–V–Zr 的 DFT 占位扫描，再取 [01] 两组实测 C14 成分做五元盲测。只要能解释三元趋势并给出五元中可检验的占位预测，就能形成独立研究问题。优先保证一个可复现的相稳定性结果，再扩大模型。

## 6. 研究工作拆分与预期成果

**建议题目**　Ti–Al–Nb–V–Zr 多主元合金中化学短程有序、成分起伏与 Laves 相竞争析出的多尺度模拟研究

| 阶段 | 核心问题 | 主要方法 | 应交付的可验证结果 |
| --- | --- | --- | --- |
| 一 | V 如何改变母相有序化与分相倾向？ | DFT、CE、MC | 有序参数、成分结构因子及不同特征温度随成分变化的图谱 |
| 二 | 哪些占位更有利于 C14 或 C15？ | DFT、多相热力学 | 占位能、同成分多型能差与相间元素分配预测 |
| 三 | 局部化学信号能否预测析出？ | 多相势、MC/MD、分时实验 | 独立成分上的预测检验、界面与晶内的差异及机理适用范围 |

## 7. 参考文献与阅读提示

共 44 篇，按主要体系分组。部分论文同时研究多种合金，下列提示只归纳与本课题有关的内容。每条 DOI 均可点击访问。

检索使用多种元素排列、连字符与变比化学式，并结合中文术语及 cluster expansion、interatomic potential、chemical short-range order、composition undulation、phase separation、B2、Laves、C14 和 C15 等关键词。依据题名、DOI 和研究内容去重，核对范围涵盖公开全文、出版商摘要及数据库题录，未逐篇取得付费全文。另列于第 3 节的六元和二元方法参考不计入 44 篇。

### 7.1 五元体系（16 篇）

**[01] TiAlNbVZr · 2016**　实验 / C14 / C15 / 成分分配

Phase Evolution of the AlxNbTiVZr (x = 0; 0.5; 1; 1.5) High Entropy Alloys  
[10.3390/met6120298](https://doi.org/10.3390/met6120298)

Al 系列的定量基准。表 1–3 报告基体、第二相成分和体积分数，图 4 和 6 区分粗细颗粒。

**[02] TiAlNbVZr · 2017**　实验 / B2 / C14

Structure and mechanical properties of B2 ordered refractory AlNbTiVZrx (x = 0–1.5) high-entropy alloys  
[10.1016/j.msea.2017.08.019](https://doi.org/10.1016/j.msea.2017.08.019)

从单相 B2 的 AlNbTiV 出发增加 Zr，报告 Zr₅Al₃ 和 ZrAlV 型 C14，兼顾有序度变化。

**[03] TiAlNbVZr · 2018**　实验 / B2 / C14 / CALPHAD

Effect of Cr and Zr on phase stability of refractory Al-Cr-Nb-Ti-V-Zr high-entropy alloys  
[10.1016/j.jallcom.2018.05.099](https://doi.org/10.1016/j.jallcom.2018.05.099)

仅取无 Cr 的 Zr 梯度。预处理后已有多相，800 或 1000 °C 再退火变化较小。与 2016 年相鉴定和定量对照阅读。

**[04] TiAlNbVZr · 2021**　DFT / B2

Structural stability and mechanical properties of B2 ordered refractory AlNbTiVZr high entropy alloys  
[10.1016/j.jallcom.2021.161289](https://doi.org/10.1016/j.jallcom.2021.161289)

比较预设有序与无序构型，突出 Al–Zr 键。适合重算能量排序，未给出 C14 形核路径。

**[05] TiAlNbVZr · 2022**　实验 / B2 / 析出

High specific yield strength TiZrAlNbV high-entropy alloys via coherent nanoprecipitation strengthening  
[10.1016/j.msea.2022.144346](https://doi.org/10.1016/j.msea.2022.144346)

时效诱导共格 B2 纳米析出，给出一条与 Laves 竞争的强化途径。

**[06] TiAlNbVZr · 2023**　实验 / C14

The Effects of the Al and Zr Contents on the Microstructure Evolution of Light-Weight AlxNbTiVZry High Entropy Alloy  
[10.3390/ma16247581](https://doi.org/10.3390/ma16247581)

铸态 Al、Zr 联合扫描。图 6 以 TEM 和 SAED 鉴定 ZrAlV 型 C14，EBSD 报告的是面积分数。

**[07] TiAlNbVZr · 2023**　实验 / 强化

Effect of Al on microstructure and mechanical properties of lightweight AlxNb0.5TiV2Zr0.5 refractory high entropy alloys  
[10.1016/j.msea.2023.144628](https://doi.org/10.1016/j.msea.2023.144628)

富 V 的 AlₓNb₀.₅TiV₂Zr₀.₅，x 从 0 到 1。用于补充 Al 梯度和第二相强化，基准配比与文献 01 不同。

**[08] TiAlNbVZr · 2024**　实验 / B2 / 析出

Achieving outstanding strength-ductility matching in BCC light-weight high entropy alloys via high content ordered nanoprecipitates  
[10.1016/j.msea.2023.145861](https://doi.org/10.1016/j.msea.2023.145861)

通过热处理获得高含量弥散 B2 共格有序纳米析出物。观察到 B2 不能直接推断存在 Laves。

**[09] TiAlNbVZr · 2025**　DFT / MC / CSRO

Effect of Al Content and Local Chemical Order on the Stacking Fault Energy in Ti–V–Zr–Nb–Al High-Entropy Alloys Based on First Principles  
[10.3390/ma18092053](https://doi.org/10.3390/ma18092053)

300 K，56 或 80 原子，3000 步，分析近邻偏好及层错能。适合小胞交换能测试，温度和尺寸不足以给出析出线。

**[10] TiAlNbVZr · 2025**　实验 / B2 / Laves

Effect of chemical ordering on the strength-ductility matching of lightweight refractory high-entropy alloys: leaping from local chemical order, B2 ordering, to precipitation strengthening  
[10.1016/j.msea.2025.148574](https://doi.org/10.1016/j.msea.2025.148574)

Al₈Zr₈ 有 B2 且未报告 Laves，Al₁₀Zr₁₀ 报告 Laves。多个元素同时变化，公开摘要未定多型。

**[11] TiAlNbVZr · 2025**　实验 / Laves

Synergistic strength-ductility enhancement of AlNbTiVZr lightweight refractory high entropy alloys with regulated Laves distribution morphology: Network-to-dispersion transformation  
[10.1016/j.msea.2025.148001](https://doi.org/10.1016/j.msea.2025.148001)

富 V 系列调 Ti 研究 Laves 从网络状向弥散分布转变。建议将连通性和体积分数分开统计。

**[12] TiAlNbVZr · 2026**　DFT / MLIP / MC / CSRO

Deep-learning potential study of chemical short-range order and mechanical response in Ti-Zr-V-Nb-Al refractory high-entropy alloys  
[10.1016/j.revmat.2026.100326](https://doi.org/10.1016/j.revmat.2026.100326)

Zhang 等已用 DP-GEN 选样和 NEP 训练，研究 4 个 Al 浓度下的 MC/MD 有序及拉伸。数据、代码需联系作者。

**[13] TiAlNbVZr · 2026**　实验 / B2

Superior strength-ductility synergy in Ti2ZrNbVAlx alloys enabled by tuning chemical ordering via Al addition  
[10.1080/21663831.2026.2676636](https://doi.org/10.1080/21663831.2026.2676636)

Ti₂ZrNbVAlₓ，x 为 0 至 1，步长 0.2。随 Al 添加，B2 型有序从晶界向晶内扩展，宜分区取样。

**[14] TiAlNbVZr · 2026**　DFT / 实验 / BCC

Vanadium-mediated lattice distortion engineering for strength–ductility synergy in Al–Nb–Ti–Zr–V refractory multi-principal element alloys  
[10.1016/j.jmrt.2026.01.215](https://doi.org/10.1016/j.jmrt.2026.01.215)

Al₂.₅Nb₁₇.₅Ti₅₀Zr₃₀₋ₓVₓ 系列在文中制备条件下为单相 BCC。可做低 Al 对照，不能据此外推全部时效状态。

**[15] TiAlNbVZr · 2026**　实验 / C14 / C15

Structure and Mechanical Properties of Laves Phase Al0.5Nb0.5TiV2Zrx (x = 0–2) Refractory High-Entropy Alloys  
[10.3390/met16030255](https://doi.org/10.3390/met16030255)

富 V 的 Zr 梯度。作者报告两种 Laves，并提醒弱峰重叠。复核每个相的衍射标定，尤其是 C15。

**[16] TiAlNbVZr · 2026**　实验 / Laves

Enhancing the strength-ductility synergy of laser-directed energy deposited AlNbTiVZr multi-principal element alloys at 873 K via phase regulation  
[10.1016/j.msea.2026.150574](https://doi.org/10.1016/j.msea.2026.150574)

激光定向能量沉积材料出现晶界 Laves 与塑性损失。873 K 是力学测试温度，勿作析出起始点。

### 7.2 四元子体系（10 篇）

**[17] TiAlNbZr · 2026**　DFT / CE / MC / CSRO / 成分起伏

Local chemical inhomogeneities in Al-containing multi-principal element alloys explored by utilizing an ab-initio based approach  
[10.1016/j.actamat.2026.122090](https://doi.org/10.1016/j.actamat.2026.122090)

Wang 等用 8371 个 BCC 候选筛出 4454 个构型拟合。区分 Al–Zr 富集与低 Zr 同成分有序，研究有序温度和分离温度。

**[18] TiAlNbZr · 2018**　实验 / B2

Microstructure and mechanical properties of a novel refractory AlNbTiZr high-entropy alloy  
[10.1080/02670836.2018.1446267](https://doi.org/10.1080/02670836.2018.1446267)

在 B2 基体中研究 Zr₅Al₃ 型第二相，适合作为无 V 情况下的富 Al–Zr 竞争相参照。

**[19] TiAlNbV · 2021**　DFT / 格点势 / MC / B2 / CSRO

B2 ordering in body-centered-cubic AlNbTiV refractory high-entropy alloys  
[10.1103/PhysRevMaterials.5.053803](https://doi.org/10.1103/PhysRevMaterials.5.053803)

格点低秩势 LRP 与 MC。约 1700 K 为模型的 A2–B2 转变，Al 和 Ti 占位偏好强。格点势不能直接驱动离格 MD。

**[20] TiAlNbV · 2025**　DFT / MC / B2 / CSRO

Emergent B2 chemical orderings in the AlTiVNb and AlTiCrMo refractory high-entropy superalloys studied via first-principles theory and atomistic modelling  
[10.1088/2515-7639/adf468](https://doi.org/10.1088/2515-7639/adf468)

用浓度波分析和原子 MC 检查主导有序模。只取 AlTiVNb 分支，为实空间 Warren–Cowley 参数提供倒空间对照。

**[21] TiNbVZr · 2025**　DFT / MC / CSRO

Enhancing the mechanical properties of TiZr-based multi-principal element alloys via leveraging multiple short-range orders: An atomic-scale study  
[10.1016/j.jmst.2024.11.063](https://doi.org/10.1016/j.jmst.2024.11.063)

同文比较 TiZrNb、TiZrVNb 和 TiZrV。前两者有 Ti–Zr 偏好和 Nb–Nb 团聚，TiZrV 另有 Zr–V 偏好。只计一次。

**[22] TiNbVZr · 2024**　实验 / 成分分配 / C15

Influence of multiphase microstructure on the strength and ductility of Nb–Zr–Ti–V refractory high entropy alloys  
[10.1016/j.msea.2024.146954](https://doi.org/10.1016/j.msea.2024.146954)

V 含量与冷速影响双 BCC、亚稳 FCC 和 Laves C15。双 BCC 结果不能单独证明发生了调幅分解。

**[23] TiNbVZr · 2023**　实验 / Laves / 析出

Phase Stability and Aging Strengthening of Ti2ZrNbV High Entropy Alloy  
[10.12442/j.issn.1002-185X.20211025](https://doi.org/10.12442/j.issn.1002-185X.20211025) · [原文 PDF](https://rmme.ijournals.cn/rmme/article/pdf/20211025)

Li 等，稀有金属材料与工程 52(4), 1184–1191。Ti₂ZrNbV 时效析出 V₂Zr，文中温度限于该成分和时效制度，不作为 C14 证据。

**[24] TiNbVZr · 2020**　实验 / CSRO

Local order in high-entropy alloys and associated deuterides - a total scattering and Reverse Monte Carlo study  
[10.1016/j.actamat.2020.08.045](https://doi.org/10.1016/j.actamat.2020.08.045)

总散射和反向 MC 对照 TiVNb、TiVZrNb 等。金属样的原子分布接近均匀，须区分氘化物结果与金属本身。

**[25] TiAlVZr · 2026**　实验 / B2

A New Ordered Transformation-Induced Plasticity Enables Exceptional Strength and Ductility in a B2 Medium-Entropy Alloy  
[10.1002/advs.77739](https://doi.org/10.1002/advs.77739)

无 Nb 的 B2 有序中熵合金，研究变形诱发相变。可作为有序结构稳定性的对照。

**[26] TiAlVZr · 2024**　实验 / 成分分配

Effect of Adding Al on the Phase Structure and Gettering Performance of TiZrV Non-Evaporable Getter Materials  
[10.3390/ma17091969](https://doi.org/10.3390/ma17091969)

吸气材料中的加 Al 扫描，报告 ZrV₂ 减少并形成 Al–Zr 和 Al–Ti 相。制备与应用均异于结构合金。

### 7.3 三元子体系（18 篇）

**[27] TiNbZr · 2023**　DFT / CE / MC / CSRO / 成分起伏

Local chemical inhomogeneities in TiZrNb-based refractory high-entropy alloys  
[10.1016/j.jmst.2022.06.047](https://doi.org/10.1016/j.jmst.2022.06.047)

Xun 等对每个体系用 500 个 128 原子等摩尔超胞，icet 拟合。Ti–Zr 配对偏好突出；含 Hf 的定量结论不可直接转给三元。

**[28] TiNbZr · 2026**　MD / CSRO

The local elemental ordering at grain boundary and its effects on anti-irradiation performance in TiZrNb medium entropy alloy  
[10.1016/j.jnucmat.2026.156883](https://doi.org/10.1016/j.jnucmat.2026.156883)

研究晶界附近局部有序及辐照。可借鉴分区统计方法，不直接代表均匀母相。

**[29] TiAlNb · 1994**　DFT / CVM / B2

First-Principles Study of Intermetallic Phase Stability in the Ternary Ti-Al-Nb Alloy System  
[10.1557/PROC-364-157](https://doi.org/10.1557/PROC-364-157)

Asta 等，MRS 会议论文。18 个二、三元 BCC 超结构取有效团簇相互作用，再做团簇变分法，区别于现代 CE–MC。

**[30] TiAlNb · 2023**　DFT / MLIP

An accurate interatomic potential for the TiAlNb ternary alloy developed by deep neural network learning method  
[10.1063/5.0147720](https://doi.org/10.1063/5.0147720)

Lu 等深度神经网络势。训练集含单质、金属间相、表面薄板和非晶，展示缺陷性质验证。

**[31] TiAlNb · 2024**　DFT / MLIP

General-purpose neural network potential for Ti-Al-Nb alloys towards large-scale molecular dynamics with ab initio accuracy  
[10.1103/PhysRevB.110.184115](https://doi.org/10.1103/PhysRevB.110.184115)

Zhao 等结合 NEP 与主动学习，适合借鉴训练流程。作者仓库说明暂不公开训练集。

**[32] TiAlNb · 2024**　MLIP

Comparative analysis of ternary TiAlNb interatomic potentials: moment tensor vs. deep learning approaches  
[10.3389/fmats.2024.1466793](https://doi.org/10.3389/fmats.2024.1466793)

比较 MTP 和深度学习势。关注相间泛化和物理量测试，勿把 TiAl 基局部精度直接外推到五元 Laves。

**[33] TiAlNb · 2025**　MLIP

TiAlNb alloy interatomic potentials: comparing passive and active machine learning techniques with MTP and DeePMD  
[10.3389/fmats.2025.1591955](https://doi.org/10.3389/fmats.2025.1591955)

比较被动与主动选样。γ 和 α₂ 的测试显示，偏重高温采样可能损害室温预测。

**[34] TiAlV · 2016**　实验 / CSRO / 析出

The formation of ordered clusters in Ti–7Al and Ti–6Al–4V  
[10.1016/j.actamat.2016.03.080](https://doi.org/10.1016/j.actamat.2016.03.080)

TEM 与 APT 互证富 Al 有序团簇。对象是 Ti–7Al 与 Ti–6Al–4V，适合借鉴表征方法。

**[35] TiAlV · 2025**　DFT / MLIP / MC

Moment tensor potential and its application in the Ti-Al-V multicomponent system  
[10.1103/PhysRevMaterials.9.063601](https://doi.org/10.1103/PhysRevMaterials.9.063601)

Nitol 等 MTP，覆盖一至三元数据并检验 MC/MD 相演化。NIST 提供势文件，是可动手验证的起点。

**[36] TiAlV · 2025**　MLIP / DFT

Fine-tuning foundation models of materials interatomic potentials with frozen transfer learning  
[10.1038/s41524-025-01727-x](https://doi.org/10.1038/s41524-025-01727-x)

以 Ti–6Al–4V 为案例微调基础势，涵盖晶体和液体。此处的 6、4 是质量百分数。

**[37] TiAlZr · 2022**　DFT / MC / 析出

Kinetics of Ordering and Decomposition in Ti-Al-X (X = Si, Zr) Alloys: Monte Carlo Modeling  
[10.3390/ma15165722](https://doi.org/10.3390/ma15165722)

Petrik 等在 HCP 钛基合金中研究有序和分解动力学，适合对照两者先后关系。

**[38] NbVZr · 2021**　实验 / DFT / C14 / C15

Microstructure and properties of NbVZr refractory complex concentrated alloys  
[10.1016/j.actamat.2021.116919](https://doi.org/10.1016/j.actamat.2021.116919)

Li 等以 EBSD、原子分辨成像和 DFT 比较 C14 与 C15。在所测试的 Zr 位替换路径上，Nb 可降低两相形成焓。

**[39] NbVZr · 2024**　实验 / CALPHAD

Experimental determination and thermodynamic optimization of the Nb–V–Zr system  
[10.1016/j.jnucmat.2024.155160](https://doi.org/10.1016/j.jnucmat.2024.155160)

1473 K 等温截面和液相面，报告三元 τ 相。不要把整个相图限制为 BCC 与两种 Laves。

**[40] AlVZr · 2025**　实验 / C14 / C15

Systematic Investigations of the Solid Solution Zr(V1–xAlx)2 Adopting the Laves Phase Structures  
[10.1002/chem.202404248](https://doi.org/10.1002/chem.202404248)

Zr(V₁₋ₓAlₓ)₂ 的 V 富端偏 C15，Al 富端偏 C14。单晶结果可约束 2a、6h 位占据。

**[41] TiVZr · 2016**　实验 / CALPHAD

Experimental investigation and thermodynamic modeling of the Ti–V–Zr system  
[10.1016/j.calphad.2016.09.003](https://doi.org/10.1016/j.calphad.2016.09.003)

1073 和 1273 K 等温截面及液相面，对照无 Al、无 Nb 的 V–Zr 相稳定性。

**[42] TiNbV · 2020**　DFT / CALPHAD

The phase equilibria of the Ti–V–M (M = Si, Nb, Ta) ternary systems  
[10.1016/j.intermet.2020.106701](https://doi.org/10.1016/j.intermet.2020.106701)

选取 Ti–V–Nb 热力学描述。该文新制备的八个实验合金为含 Si 分支，不能误作 Ti–V–Nb 实验点。

**[43] AlNbZr · 2026**　DFT / 实验 / CALPHAD

Phase equilibrium and thermodynamic modeling of the Al-Zr-Nb system  
[10.1016/j.jallcom.2026.190801](https://doi.org/10.1016/j.jallcom.2026.190801)

800 与 1000 °C 等温截面和 τ₂ 相，有助于检查去除 V、Ti 后的竞争相。

**[44] AlNbV · 2021**　DFT / CALPHAD

Thermodynamic modeling of the Al–Nb–V system  
[10.1016/j.calphad.2021.102321](https://doi.org/10.1016/j.calphad.2021.102321)

从头算辅助 CALPHAD，给出三套依赖 Al–V 描述的参数，可评估数据库敏感性。
<!--stackedit_data:
eyJoaXN0b3J5IjpbLTIwNjE1MDg5MTddfQ==
-->