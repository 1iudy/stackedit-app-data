# TiNbVMo 等难熔合金的化学短程有序与多尺度成分波动

基于团簇展开（Cluster Expansion，CE）与蒙特卡洛模拟（Monte Carlo，MC）的研究方案

**建议先做 TiNbVMo，以 TiAlNbV 作为有序化对照，再向 TiAlNbVZr 拓展。** 核心问题是，降温过程中增强的近邻化学关联会抑制局域成分波动，还是与更大尺度的元素富集同时出现？通过改变 Nb/Mo 比例，检验这种关系是否随成分改变。

拟定英文题目为 *Chemical short-range order and multiscale compositional fluctuations in TiNbVMo refractory high-entropy alloys from cluster expansion and Monte Carlo simulations*。

## 1. 体系选择与文献依据

| 优先级 | 体系 | 研究用途 | 主要风险 |
|---|---|---|---|
| 主线 | TiNbVMo | 研究 Nb/Mo 替换对化学短程有序（CSRO）和成分波动的影响 | 尚需验证偏离等原子比后的 BCC 稳定性 |
| 对照 | TiAlNbV | 区分 B2 长程有序、局域有序与成分波动 | 已有 B2 转变研究，需突出尺度分析 |
| 拓展 | TiAlNbVZr | 研究 Zr 加入后基体有序与偏聚的竞争 | 出现非 BCC 第二相，单晶格模型适用范围有限 |
| 备选 | TiZrNbMo | 筛查偏聚与相分离倾向 | 需先补充四元相稳定性证据 |
| 方法验证 | NbMoTaW | 检验弛豫处理、构型熵与有序分析 | 与 TiNbV 主线的成分联系较弱 |

### 1.1 TiNbVMo 的研究切入点

实验研究在 $\mathrm{Ti}_x\mathrm{VNbMo}$ 的 $x=0.5,1.0,1.5,2.0$ 样品中报告了无序单相 BCC 结构[2]。这一结果支持从等原子比四元成分起步。衍射中未观察到长程有序，仍可能存在局域化学关联。

已有 CE+MC 研究覆盖 TiVNb 和 TiVMo 等三元合金[1]。可先验证三元模型，再考察 Nb 和 Mo 共存时，主导近邻偏好和长波浓度涨落模式是否改变。四元体系的创新性仍需进一步查重。

### 1.2 TiAlNbV 的对照价值

Körmann 等采用第一性原理、机器学习势和 MC，预测等原子比 AlNbTiV 在约 1700 K 以下出现 B2 有序化，Al 和 Ti 的子晶格偏好强于 Nb 和 V[3]。该温度可作为模型对照。重点考察高温无序 A2 相中的 CSRO、B2 有序畴的出现以及跨越转变时成分波动的尺度依赖性。

### 1.3 TiAlNbVZr 的模型边界

实验中，AlNbTiV 为单相 B2，而 $\mathrm{AlNbTiVZr}_{0.1}$ 和 $\mathrm{AlNbTiVZr}_{0.25}$ 已观察到 B2 与六方 $\mathrm{Zr}_5\mathrm{Al}_3$ 型第二相共存[4]。建议从低 Zr 含量开始，区分合金名义成分和实际基体成分。单一 BCC 母晶格 CE 可研究受限基体内的偏聚倾向。若要预测六方相析出或平衡相分数，需另行比较竞争相自由能。

## 2. 成分设计与待验证假设

固定 Ti 和 V 各占 25 at.%，以 Mo 逐步替代 Nb。下式的下标表示原子百分数。

$$
\mathrm{Ti}_{25}\mathrm{V}_{25}\mathrm{Nb}_{50-x}\mathrm{Mo}_x
$$

| 编号 | Ti (at.%) | V (at.%) | Nb (at.%) | Mo (at.%) |
|---|---:|---:|---:|---:|
| M0 | 25 | 25 | 50 | 0 |
| M1 | 25 | 25 | 37.5 | 12.5 |
| M2 | 25 | 25 | 25 | 25 |
| M3 | 25 | 25 | 12.5 | 37.5 |
| M4 | 25 | 25 | 0 | 50 |

建议先计算 M0、M2、M4，再补 M1、M3。文献[2]改变的是 Ti 含量，与本方案的 Nb/Mo 替换路径仅在 M2 重合。与文献[1]比较时也要核对三元成分，必要时单独计算文献成分。

| 待验证假设 | 近邻信号 | 较大尺度信号 |
|---|---|---|
| 有序化抑制波动 | 特定异种原子对相邻概率升高 | 多个窗口尺度的浓度方差低于随机基准 |
| 偏聚增强波动 | 某些元素对相互回避 | 小波矢强度和窗口浓度方差同步增大 |
| 有序与偏聚并存 | 局域有序增强 | 特定元素组合仍有长波富集 |

## 3. 计算流程与起步参数

1. **筛查母晶格。** 对三个起步成分生成随机、特殊准随机结构（SQS）、有序和偏聚构型。用统一的 DFT 参数弛豫，检查原子能否唯一映射回 BCC 格点，记录异常位移与晶胞畸变。另选竞争结构比较能量。
2. **训练 CE。** 纳入不同成分、超胞和局域环境，适当覆盖成分路径附近区域。按结构族或成分留出测试集，分别检查能量误差、低能构型排序和有序能差。补充模型分歧较大的 MC 构型做 DFT 验证。
3. **进行有限温度采样。** 固定成分进行原子交换，从随机和有序初态分别升降温。监测能量和有序参数，平衡后按自相关时间间隔取样，用独立重复估计误差。
4. **统一分析。** 在同一批平衡快照上计算近邻有序、窗口方差、浓度结构因子和热容，比较温度、成分与体系尺寸的影响。

| 项目 | 建议初值 |
|---|---|
| 软件 | VASP（PBE）、icet、trainstation、mchammer |
| DFT 构型数 | 首批 150–250 个，按验证结果逐步扩充至约 400–800 个 |
| 团簇截断 | 从对和三体团簇开始，按验证表现决定是否加入四体团簇 |
| 初始能量误差目标 | 5–10 meV/atom，同时检验目标有序能差能否分辨 |
| MC 超胞 | $20^3$ 至 $40^3$ 个 BCC 常规晶胞，共 16000–128000 个格点 |
| 温度 | 初扫 300–2000 K，间隔 50–100 K，异常区加密 |
| 系综 | 固定成分正则系综为主，研究相分离时可补充方差约束半巨正则系综（VCSGC） |

以上数值为计算预算和初扫建议。最终规模由收敛性决定。低温需检查采样是否充分，高温需核实固相适用范围。文献[5]表明局域弛豫可改变 NbMoTaW 的相稳定性预测，含 Zr 体系尤其值得单独检查。

## 4. 核心分析指标

### 4.1 Warren–Cowley 短程有序参数

$$
\alpha_{ij}^{(n)}=1-\frac{P_{ij}^{(n)}}{c_j}
$$

$P_{ij}^{(n)}$ 表示以元素 $i$ 为中心时，第 $n$ 近邻壳层中出现元素 $j$ 的条件概率，$c_j$ 为其整体原子分数。对异种原子对，负值表示偏好相邻，正值表示回避，零为理想随机基准。

分析 Ti–V、Ti–Nb、Ti–Mo、V–Nb、V–Mo、Nb–Mo 前四个近邻壳层，制作温度与成分热图。三元端点只统计实际存在的元素。进入 B2 相后，另算子晶格占位与长程有序参数，并用保持子晶格成分的随机对照分离剩余短程关联。

### 4.2 多尺度局域成分波动

对边长为 $L$ 的窗口，设总格点数为 $N_w$，其中元素 $i$ 的原子数为 $N_i$。

$$
c_i^{\mathrm{local}}=\frac{N_i}{N_w},\qquad
\sigma_i^2(L,T)=\left\langle(c_i^{\mathrm{local}}-c_i)^2\right\rangle
$$

固定成分、总格点数为 $N$ 的随机超胞中，固定大小窗口的方差为

$$
\sigma_{i,\mathrm{random}}^2=\frac{c_i(1-c_i)}{N_w}\frac{N-N_w}{N-1}
$$

当窗口远小于超胞时，最后一项趋近于 1。实际建议对同一超胞随机打乱元素标签，重复相同的窗口采样，以获得匹配的随机基准。

$$
F_i(L,T)=\frac{\sigma_i^2(L,T)}{\sigma_{i,\mathrm{random}}^2(L)}
$$

$F_i>1$ 表示波动增强，$F_i<1$ 表示波动受到抑制，$F_i=1$ 表示该尺度的方差与随机基准相同。可试用 0.5、1、2、3、5 nm 的窗口。大窗口应配合更大超胞做尺寸检验。方差相同并不能证明所有空间关联都消失。

### 4.3 浓度结构因子与主导模式

令 $n_i(\mathbf R)$ 为格点 $\mathbf R$ 是否由元素 $i$ 占据的指示变量。

$$
\delta c_i(\mathbf q)=\sum_{\mathbf R}[n_i(\mathbf R)-c_i]e^{-\mathrm{i}\mathbf q\cdot\mathbf R}
$$

$$
S_{ij}(\mathbf q)=\frac{1}{N}\left\langle\delta c_i(\mathbf q)\delta c_j^*(\mathbf q)\right\rangle
$$

- 小而非零的波矢处增强，提示长波成分起伏。固定成分下零波矢涨落为零。
- BCC 布里渊区 H 点增强，提示 B2 型有序倾向。
- 其他非零波矢出现峰值时，结合实空间构型判断对应的浓度调制。

对浓度关联矩阵做特征值分解。四元体系受总占位约束，只有三个独立浓度自由度。比较主特征值及其特征向量，识别同向富集与反向变化的元素组合。检查峰强随超胞尺寸的变化，避免仅凭小波矢增强判定宏观相分离。

### 4.4 热力学与长程有序

同步计算平均构型能、构型热容、子晶格占位差和化学关联长度。需要构型熵时，可用热力学积分并明确高温参考态[6]。结合热容峰、升降温差异和尺寸效应判断转变。平衡 MC 的交换步数不能直接解释为真实析出时间。

## 5. 分阶段成果

| 阶段 | 工作 | 主要成果 |
|---|---|---|
| 1 | 对齐 TiVNb、TiVMo 文献成分，验证 CE+MC | 留出集误差、低能排序、CSRO 对照图 |
| 2 | 完成 TiNbVMo 成分路径 | 原子对热图、各元素的 $F_i(L,T)$、小波矢主导模式 |
| 3 | 对照 TiAlNbV | B2 长程有序参数、H 点与小波矢强度对比 |
| 4 | 引入 Zr | BCC 基体偏聚趋势、模型适用成分范围及竞争相检查 |

**第一阶段的决策点**是确认 M0、M2、M4 能否稳定映射到 BCC，以及模型能否区分有序和偏聚构型。如果能量差与预测误差相当，优先补充有针对性的 DFT 数据，再扩大 MC 扫描范围。

## 6. 参考文献与阅读顺序

优先阅读 [1] 的 CE+MC 方法、[2] 的实验成分范围和 [3] 的 B2 占位分析。

1. [Evolution of ordering in TiV-M (M = Cr, Nb, Mo, Ta) medium entropy alloys: A combinational study of cluster expansion and Monte Carlo simulations](https://doi.org/10.1016/j.msea.2025.148483). *Materials Science and Engineering A*, 939, 148483 (2025).
2. [Effect of Ti on the structure and mechanical properties of TixVNbMo (x=0.5, 1.0, 1.5, 2.0) refractory high-entropy alloys: A combined first principles and experimental study](https://www.sciencedirect.com/science/article/pii/S0966979525001256). *Intermetallics*, 181, 108760 (2025).
3. Körmann et al. [B2 ordering in body-centered-cubic AlNbTiV refractory high-entropy alloys](https://doi.org/10.1103/PhysRevMaterials.5.053803). *Physical Review Materials*, 5, 053803 (2021).
4. [Structure and mechanical properties of B2 ordered refractory AlNbTiVZrx (x = 0–1.5) high-entropy alloys](https://www.sciencedirect.com/science/article/pii/S0921509317310249). *Materials Science and Engineering A* (2017).
5. Kostiuchenko et al. [NbMoTaW 的相稳定性、短程有序与局域弛豫研究](https://doi.org/10.1038/s41524-019-0195-y). *npj Computational Materials* (2019).
6. [Interaction models and configurational entropies of binary MoTa and the MoNbTaW high entropy alloy](https://doi.org/10.1103/PhysRevMaterials.7.063803). *Physical Review Materials*, 7, 063803 (2023).
<!--stackedit_data:
eyJoaXN0b3J5IjpbMTU1ODI5NjA4MV19
-->