# NEP 势函数原理与 GPUMD 实操教程

> 中文初稿｜2026-12-04  
> 面向读者：了解基本分子动力学概念，希望学习 NEP 并实际训练一个模型的材料计算研究者。  
> 版本基线：GPUMD **v5.9.1**，标准能量型 **NEP4**。命令采用 **Linux / Bash + NVIDIA CUDA** 环境；Windows 用户可在具备 CUDA 支持的 WSL2 中执行。本文没有在本机运行 GPU 训练或 MD，文中的计算结果需由实际运行获得。

## 阅读路线与预期收获

建议先读第 1–3 节理解原理，再按第 4–9 节完成一次 PbTe 演示，最后阅读第 10–13 节，把流程迁移到自己的研究体系。文末附有脚本及官方资料链接。

完成教程后，应能回答并实践以下问题：

- NEP 如何把原子坐标变成能量、力和 virial？
- `nep` 与 `gpumd` 分别负责什么？
- `train.xyz`、`test.xyz`、`nep.in` 应如何准备？
- 如何训练、独立评估模型，并用它运行短时 MD？
- 为什么测试误差小，仍然不代表势函数可靠？

本文使用官方仓库中的 PbTe 小数据集演示文件接口。它适合入门练习，不足以单独证明模型能描述 PbTe 的相变、缺陷、热导率或高压性质。版本号依据[官方发布记录](https://github.com/brucefan1983/GPUMD/releases/tag/v5.9.1)，避免将开发版参数直接套用于旧版本。

## 1. NEP 是什么，解决什么问题？

NEP 全称为 **Neuroevolution Potential，神经演化势**，是一类机器学习原子间势。它利用参考计算提供的能量、原子力及可选的 virial，学习原子结构与势能之间的关系，再以较低计算成本为分子动力学提供能量和力。NEP 的早期工作及 GPU 实现见[原始论文](https://arxiv.org/abs/2107.08119)。

可以把训练与使用分开理解：

```text
参考结构与 DFT 标签 ──> nep 训练 ──> nep.txt
                                      │
初始结构 model.xyz + 控制文件 run.in ──┴──> gpumd ──> MD 轨迹与物性
```

| 程序 / 文件 | 作用 | 常见误解 |
| --- | --- | --- |
| `nep` | 训练模型，或对带参考标签的数据做预测评估 | 它不是 MD 主程序 |
| `gpumd` | 读取势函数、初始结构与运行参数，执行 MD 等计算 | 它不会自动为你生成 DFT 训练标签 |
| `nep.in` | NEP 模型和训练参数 | 与 `run.in` 是两个不同文件 |
| `nep.txt` | 训练后可供推断的模型 | 文件存在不等于训练已经收敛 |
| `nep.restart` | 优化状态，用于继续训练 | 不能简单用 `nep.txt` 替代 |

标准 NEP 采用有限截断半径的局域描述。模型适用性取决于训练数据覆盖范围及模型本身的物理表达能力。若研究涉及显著长程静电、带电体系或特殊色散作用，需要进一步评估相应模型扩展；本文先讨论标准 NEP4。[标准 NEP 说明](https://gpumd.org/potentials/nep.html)

## 2. 原理：从局域环境到总势能

### 2.1 原子能之和

对包含 $N$ 个原子的结构，标准局域势将总势能写成：

$$
E(\mathbf R,\mathbf h)=\sum_{i=1}^{N}E_i(\mathbf q_i).
$$

其中，$\mathbf R$ 是原子坐标，$\mathbf h$ 是晶胞，$\mathbf q_i$ 是描述原子 $i$ 周围环境的一组数值。模型学习的是局域环境到原子能的映射，最后求和得到结构总能量。

参考 DFT 通常给出整个结构的总能量，而不提供唯一的原子能分解。训练时通过总能量、力等整体标签约束模型中的原子能。因此，不应直接把模型输出的单个原子能解释为唯一、可观测的原子能量。

### 2.2 描述符：把环境编码成数值

描述符需要反映邻居距离、角度和元素种类，同时保持总能量对整体平移、旋转以及同种原子交换的不变性。

径向分量可示意为：

$$
q_n^i=\sum_{j\ne i}g_n(r_{ij}),\qquad
g_n(r)=\sum_k c_{nk}^{s_i s_j}f_k(r).
$$

这里 $f_k$ 是带截断的径向基函数，$c_{nk}^{s_i s_j}$ 是与元素组合相关的可训练系数。角向分量进一步描述邻居之间的方向关系。三体项不仅知道“附近有什么距离”，还区分“这些邻居如何排列”；部分高阶项进一步增强环境区分能力。NEP 的描述符与相关改进见[GPUMD / NEP 方法论文](https://arxiv.org/abs/2205.10046)。

理解两个参数的区别很有用：`n_max` 控制描述符通道的阶数上限，`basis_size` 控制构建径向函数的基展开阶数上限。二者均采用从 0 开始的编号，不能把输入值直接理解为通道数。[n_max](https://gpumd.org/nep/input_parameters/n_max.html)、[basis_size](https://gpumd.org/nep/input_parameters/basis_size.html)

### 2.3 小型神经网络

标准 NEP 使用单隐藏层前馈神经网络，由描述符预测原子能。可写成：

$$
E_i=\sum_{\mu=1}^{N_{\rm neu}}a_{\mu}^{s_i}
\tanh\left(\sum_{\nu}w_{\mu\nu}^{s_i}q_\nu^i-b_\mu^{s_i}\right)-b_0.
$$

这里的写法用于说明结构，具体参数排列以模型格式和实现为准。NEP4 为不同元素使用各自的网络参数；多元素模型还需同时学习元素组合相关的环境描述。NEP4 的相关工作见 [Song 等，2024](https://doi.org/10.1038/s41467-024-54554-x)。

网络规模较小，是计算效率的重要来源之一；增加神经元数不保证解决数据覆盖不足的问题。本文从 `neuron 30` 开始，它也是当前文档中的默认值。[neuron 参数](https://gpumd.org/nep/input_parameters/neuron.html)

### 2.4 力由能量求导

原子力为：

$$
\mathbf F_i=-\frac{\partial E}{\partial\mathbf r_i}.
$$

在本文采用的约定中，virial 与拉伸为正的构型应力满足：

$$
\mathbf W=-V\boldsymbol\sigma.
$$

力涉及原子位移，virial 涉及晶胞应变。因此，只拟合能量可能无法充分约束局部势能面的斜率；同时拟合力和可靠的 virial 标签，能提供更多约束。注意：这里的应力是参考势能面的构型应力，不包含有限温度 MD 的动能压力项。[训练数据中的符号约定](https://gpumd.org/nep/input_files/train_test_xyz.html)

## 3. 训练：NEP 在优化什么？

### 3.1 损失函数

对普通能量型 NEP，可将主要损失概括为：

$$
\mathcal L=\lambda_e\,\mathrm{RMSE}(E/N)
+\lambda_f\,\mathrm{RMSE}(F)
+\lambda_v\,\mathrm{RMSE}(W/N)
+\lambda_1\mathcal R_1+\lambda_2\mathcal R_2.
$$

这三个误差项分别对应每原子能量、笛卡尔力分量及每原子 virial；$\mathcal R_1$ 和 $\mathcal R_2$ 是参数正则化项。公式是教学简写，完整归一化方式和可选损失见[官方损失函数定义](https://gpumd.org/potentials/nep.html)。

需要同时记住：**输入文件保存结构总能量和结构总 virial；训练误差通常以每原子量报告。** 把总能量预先除以原子数再写入 `energy=`，会造成错误。

`lambda_e`、`lambda_f`、`lambda_v` 不是可以直接相加比较的“准确率比例”。三项量纲和数值尺度不同，调整权重后要分别观察各项误差和目标物性。

### 3.2 为什么叫“神经演化”？

本教程的 `nep` 使用 **SNES：Separable Natural Evolution Strategy，可分离自然演化策略**。每一代采样多组候选参数，评价它们的损失，再更新参数采样分布。`population` 控制每代候选参数组数，`generation` 控制优化代数；它们与数据批量 `batch` 是不同概念。[population](https://gpumd.org/nep/input_parameters/population.html)、[generation](https://gpumd.org/nep/input_parameters/generation.html)

这也是为什么 NEP 的 `generation` 不应直接等同于常见梯度训练中的 epoch。软件另有其他训练方式，本文只采用 `nep` 的这条基础路线。

### 3.3 三种失败需要分开处理

| 表现 | 优先检查 | 下一步 |
| --- | --- | --- |
| 训练和验证误差都较大 | 标签、单位、收敛程度、模型表达能力 | 先排查数据，再调整训练设置 |
| 训练误差下降，验证误差上升 | 过拟合、数据划分与分布差异 | 补充数据，检查正则化，比较保存的模型 |
| 验证误差较小，但 MD 失稳 | 外推、初始结构、步长、短程环境缺失 | 检查失稳前构型，重新标注并补充覆盖 |

这张表是诊断顺序，不是仅凭曲线就能完成的因果判断。

## 4. 准备运行环境

### 4.1 环境与编译

下面采用 Linux、兼容的 NVIDIA 驱动 / CUDA Toolkit、主机 C++ 编译器以及 GNU Make。实际 GPU、CUDA 和编译器版本必须相互兼容，不建议只照搬旧教程中的最低版本号。GPUMD 也提供其他构建路线，本文不展开。[官方安装说明](https://gpumd.org/installation.html)

以下命令在准备放置教程工程的目录执行：

```bash
nvidia-smi
nvcc --version
g++ --version
make --version

git clone --branch v5.9.1 --depth 1 https://github.com/brucefan1983/GPUMD.git
cd GPUMD/src
make -j4
cd ../..

export GPUMD_ROOT="$(pwd)/GPUMD"
test -x "$GPUMD_ROOT/src/nep"
test -x "$GPUMD_ROOT/src/gpumd"
git -C "$GPUMD_ROOT" rev-parse HEAD
```

若报 GPU 架构或编译器不兼容，应对照本版 `src/makefile` 的说明修改编译设置。`nvidia-smi` 显示驱动支持的 CUDA 能力，不能代替 `nvcc --version` 检查已安装的 Toolkit。

### 4.2 Python 环境

数据拆分脚本只需要 Python 标准库。误差分析需要 NumPy；绘图需要 Matplotlib；转换自己的 VASP 数据时才需要 ASE。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib ase

mkdir -p nep_tutorial/data nep_tutorial/train nep_tutorial/evaluate nep_tutorial/md
cd nep_tutorial
```

后文命令均从此 `nep_tutorial/` 根目录执行；运行 `nep` 或 `gpumd` 时用子 shell 进入对应子目录，结束后自动回到根目录。重新打开终端后，需要重新设置 `GPUMD_ROOT` 并激活 Python 环境。

集群上应先通过调度器申请 GPU。沿用调度器设置的 GPU 可见性，不要擅自覆盖。个人工作站希望只使用第 0 张 GPU 时，可执行 `export CUDA_VISIBLE_DEVICES=0`。[GPU 选择说明](https://gpumd.org/installation.html)

## 5. 准备数据：先看懂文件，再运行

### 5.1 取得官方演示数据

```bash
cp "$GPUMD_ROOT/examples/nep_train/train.xyz" data/pbte_demo.xyz
```

数据来自固定版本的[官方 PbTe 训练示例](https://github.com/brucefan1983/GPUMD/blob/v5.9.1/examples/nep_train/train.xyz)。该文件包含 25 个结构、每个结构 250 个原子；本文将前 20 个用于训练，后 5 个用于演示验证。示例没有提供足够信息证明这些帧统计独立，因此该划分不能作为严格泛化性能的证据。

这里将验证集命名为 `test.xyz`，是因为 `nep` 使用这个固定文件名。在科研工作中，还应保留一个不参与调参和挑选模型的最终测试集。

### 5.2 扩展 XYZ 格式

每帧由原子数、头信息和逐原子数据组成。下面只演示格式，数字是人为构造的占位值，**不要拿它训练或检验物性**。

```text
2
Lattice="6 0 0 0 6 0 0 0 6" energy=-10.0 Properties=species:S:1:pos:R:3:force:R:3 pbc="T T T"
Te 0.0 0.0 0.0  0.1 0.0 0.0
Pb 3.0 3.0 3.0 -0.1 0.0 0.0
```

| 字段 | 含义 | 单位 / 注意事项 |
| --- | --- | --- |
| 第一行 | 原子数 $N$ | 整数 |
| `Lattice` | 三个晶胞矢量按 `ax ay az bx by bz cx cy cz` 排列 | Å |
| `energy` | 整个结构的参考总能量 | eV，不能提前除以 $N$ |
| `species:S:1` | 元素符号 | 例如 `Te`、`Pb`，区分元素大小写 |
| `pos:R:3` | 三个笛卡尔坐标 | Å，不是分数坐标 |
| `force:R:3` | 三个参考力分量 | eV/Å |
| `virial`，可选 | 整个结构的九分量 virial | eV，不能提前除以 $N$ |

这里采用周期性体相示例。不要假定 MD 的边界设置与所有版本的训练数据读取逻辑完全相同；处理孤立分子、薄层或带真空结构时，要额外核实训练侧的周期镜像影响。[训练文件格式](https://gpumd.org/nep/input_files/train_test_xyz.html)

### 5.3 应力 / virial 最容易出错的地方

按本文约定，拉伸为正的应力 $\sigma$ 与压缩为正的 virial $W$ 满足 $W=-V\sigma$。如果原始数据以 GPa 给出，先换成 eV/Å³，再乘晶胞体积：

$$
1\ \mathrm{eV/\AA^3}\approx160.21766208\ \mathrm{GPa}.
$$

例如，$V=100\ \mathrm{\AA^3}$、$\sigma_{xx}=+1\ \mathrm{GPa}$，则 $W_{xx}\approx-0.62415\ \mathrm{eV}$。这只是单位换算示例。

训练文件中九分量排列为：

```text
xx xy xz yx yy yz zx zy zz
```

而 `virial_*.out` 采用六分量顺序，见第 7 节。不要把某个软件的六分量 Voigt 数组直接粘贴到九分量字段。若同时提供 `virial` 与 `stress`，GPUMD 优先采用 `virial`；建议只保留一种经过核验的标签。[应力与 virial 输入约定](https://gpumd.org/nep/input_files/train_test_xyz.html)

### 5.4 拆分演示数据

把附录 A 保存为教程根目录下的 `split_xyz.py`，然后运行：

```bash
python split_xyz.py data/pbte_demo.xyz train
```

预期得到：

```text
train/train.xyz       # 20 帧
train/test.xyz        # 5 帧，在此作为验证集
train/split.csv       # 原始帧索引与集合归属
```

脚本保留原始帧内容，并对本例的七列原子数据、能量、晶胞及数值有限性做基础检查。它不检查 DFT 电子收敛、近重复构型、几何合理性或标签物理一致性。

实际研究应按独立轨迹、温度 / 应变分组或结构族划分，避免相邻 AIMD 帧跨集合造成信息泄漏。80% / 20% 只是此处的教学划分，比例本身不能保证独立性。

## 6. 训练 NEP4 模型

### 6.1 编写 `train/nep.in`

把下面内容保存到 `train/nep.in`：

```text
version         4
type            2 Te Pb

cutoff          8 4
n_max           6 6
basis_size      6 6
l_max           4 1
neuron          30

lambda_e        1.0
lambda_f        1.0
lambda_v        0.0

batch           1000
population      50
seed            20261204
generation      20000
output_interval 100
save_potential  1000 0 1
```

这是针对入门流程的起点，不是通过搜索得到的 PbTe 最优参数。官方本版 PbTe 示例也采用 `type 2 Te Pb` 和 20000 代训练，其余由默认值补齐；本文把主要设置显式写出，并关闭没有参考标签的 virial 项。[官方示例输入](https://github.com/brucefan1983/GPUMD/blob/v5.9.1/examples/nep_train/nep.in)

| 参数 | 本例如何理解 |
| --- | --- |
| `type 2 Te Pb` | 两种元素，顺序为 Te、Pb；预测和续训时保持与模型一致 |
| `cutoff 8 4` | 径向截断 8 Å，角向截断 4 Å |
| `n_max 6 6` | 径向、角向通道的阶数上限均为 6 |
| `basis_size 6 6` | 构建径向函数的两个基展开阶数上限均为 6 |
| `l_max 4 1` | 三体角向阶数上限为 4，启用 `q_222` 四体项 |
| `neuron 30` | 单隐藏层中有 30 个神经元 |
| `lambda_v 0` | 本例不训练 virial；不能因此宣称模型压力已验证 |
| `batch 1000` | 单位为结构数；大于本例 20 帧时采用全批量 |
| `population 50` | 每代采样 50 组候选参数 |
| `generation 20000` | 进行 20000 代优化，不是 20000 个 MD 步 |
| `output_interval 100` | 每 100 代记录常规状态与输出 |
| `save_potential 1000 0 1` | 每 1000 代另存模型及对应的训练重启状态 |

参数定义见 [cutoff](https://gpumd.org/nep/input_parameters/cutoff.html)、[l_max](https://gpumd.org/nep/input_parameters/l_max.html)、[batch](https://gpumd.org/nep/input_parameters/batch.html)、[output_interval](https://gpumd.org/nep/input_parameters/output_interval.html)、[save_potential](https://gpumd.org/nep/input_parameters/save_potential.html)。

本版 `l_max` 的第二个数是特定四体不变量开关，不能把 `4 1` 理解成“最大四体角动量为 1”。不要机械复制旧教程里的 `l_max 4 2 1`。本版默认不启用五体项，官方也不鼓励使用该五体描述符。[l_max 版本说明](https://gpumd.org/nep/input_parameters/l_max.html)

`lambda_1`、`lambda_2` 在本例中留给程序默认处理；研究级训练应记录程序打印的完整实际设置。固定 `seed` 便于比较，但 GPU 求和顺序等因素仍可能让长时间训练结果产生差异，不能保证逐位一致。[seed 参数](https://gpumd.org/nep/input_parameters/seed.html)

### 6.2 启动训练

```bash
(cd train && "$GPUMD_ROOT/src/nep" > nep.log 2>&1)
```

这是前台运行，完成前终端会被占用。需要监控时，另开终端查看同一目录下的文件：

```bash
tail -f train/nep.log
tail train/loss.out
```

首次练习可先将 `generation` 改成 `1000`，检查接口与输出；正式执行本节的 20000 代练习时，使用新目录放置相同数据和修改后的 `nep.in`，以免无意间继续旧训练。

### 6.3 续训与保存

训练过程中一般会产生 `loss.out`、`nep.txt`、`nep.restart` 及预测对照文件。`nep.txt` 用于推断，`nep.restart` 用于恢复优化；存在后者时，再次启动训练会读入保存的优化状态。修改描述符、元素顺序或网络结构后，不能沿用形状不匹配的重启文件。[nep.restart](https://gpumd.org/nep/output_files/nep_restart.html)

换超参数时建议新建运行目录，保留旧实验。挑选模型时比较保存的候选模型在验证集上的表现，不能假设最后写出的 `nep.txt` 自动就是验证误差最小的模型。[输入与模型一致性检查](https://gpumd.org/nep/input_files/nep_in.html)

## 7. 看懂训练结果

### 7.1 `loss.out`

当前普通能量型模型的基本输出列为：

```text
generation total L1 L2
rmse_energy_train rmse_force_train rmse_virial_train
rmse_energy_test  rmse_force_test  rmse_virial_test
```

实际每代数据在同一行，上面换行只为排版。v5.9.1 提供 `# columns` 头信息，优先按列名解析，避免把其他模型类型或额外损失项的列号套到这里。能量与 virial 误差单位是 eV/atom，力误差是 eV/Å。[loss.out 格式](https://gpumd.org/nep/output_files/loss_out.html)

观察时重点看：验证误差是否随训练改善；是否持续停滞；训练误差下降时验证误差是否反而升高；是否出现异常值。mini-batch 下的训练误差会受当前批次影响，最终应在完整数据集上重新评估。

### 7.2 预测与参考对照文件

| 文件 | 每行对应 | 前半列 | 后半列 | 单位 |
| --- | --- | --- | --- | --- |
| `energy_train.out` / `energy_test.out` | 一个结构 | 第 1 列：NEP 能量 | 第 2 列：参考能量 | eV/atom |
| `force_train.out` / `force_test.out` | 一个原子 | 第 1–3 列：预测 Fx、Fy、Fz | 第 4–6 列：参考 Fx、Fy、Fz | eV/Å |
| `virial_train.out` / `virial_test.out` | 一个结构 | 第 1–6 列：预测 virial | 第 7–12 列：参考 virial | eV/atom |

virial 六分量顺序为 `xx yy zz xy yz zx`。缺少对应参考标签时，输出可能以 `-1e6` 作为提示值；统计前必须屏蔽，不能当作真实标签。[energy 输出](https://gpumd.org/nep/output_files/energy_out.html)、[force 输出](https://gpumd.org/nep/output_files/force_out.html)、[virial 输出](https://gpumd.org/nep/output_files/virial_out.html)

### 7.3 误差指标如何解释？

对预测与参考之差 $\Delta y$：

$$
\mathrm{RMSE}=\sqrt{\frac{1}{M}\sum_m(\Delta y_m)^2},\qquad
\mathrm{MAE}=\frac{1}{M}\sum_m|\Delta y_m|.
$$

RMSE 更容易受到大误差影响；MAE 补充反映一般偏差。力的“分量 RMSE”对全部 $3N$ 个分量求平均，不等于每个原子力误差向量模长的 RMSE，报告时需写清定义。

不要单靠一个总 RMSE 判断质量。还应检查异常结构，并按温度、相、元素、缺陷或应变区间分别统计。是否“够好”由目标物性决定：例如声子、相间能量差与高温液体轨迹，对误差的敏感性不同。

把附录 B 保存为 `analyze_nep.py` 后运行：

```bash
python analyze_nep.py train test
```

脚本输出误差统计、`train/metrics_test.csv`、预测对照图，并在找到 `loss.out` 时绘制能量与力的训练曲线。这里分析的是演示验证集。

## 8. 用 prediction 模式重新评估

训练输出便于监控；模型选定后，再对完整训练集、验证集或真正的最终测试集分别预测，便于统一统计。

**`prediction 1` 读取的是当前目录下的 `train.xyz`。** 因此，要评估验证集，需把那份数据复制为评估目录里的 `train.xyz`。只复制到 `test.xyz` 会评估错对象。[prediction 官方说明](https://gpumd.org/nep/input_parameters/prediction.html)

```bash
cp train/nep.txt evaluate/nep.txt
cp train/nep.in evaluate/nep.in
cp train/test.xyz evaluate/train.xyz
printf '\nprediction 1\n' >> evaluate/nep.in

(cd evaluate && "$GPUMD_ROOT/src/nep" > prediction.log 2>&1)
python analyze_nep.py evaluate train
```

本段假设 `train/nep.in` 只有训练设置，尚未写入 `prediction`。评估目录不需要 `nep.restart`。结果文件名会是 `energy_train.out`、`force_train.out` 等，这只是程序文件命名；它们实际对应被复制进来的验证数据。

上面默认评估最后的 `train/nep.txt`。若已通过验证选择某个 `nep_gen*.txt`，应将选中的文件复制为 `evaluate/nep.txt`，并在第 9 节使用同一个模型。推断输入中的元素顺序、截断、描述符和网络形状必须与该模型匹配。

**真正的最终测试集应在模型选择和调参完成后再评估。** 若反复依据某个集合调整模型，它承担的就是验证集角色。

## 9. 把训练好的模型用于 GPUMD

### 9.1 准备 MD 结构和势文件

```bash
cp train/nep.txt md/nep.txt
cp "$GPUMD_ROOT/examples/gpumd_dynamic/model.xyz" md/model.xyz
```

这里使用同一固定版本的[官方 PbTe 动力学初始结构](https://github.com/brucefan1983/GPUMD/blob/v5.9.1/examples/gpumd_dynamic/model.xyz)，以免引入建模步骤。MD 的 `model.xyz` 至少要包含元素、位置和晶胞；其默认边界为三维周期，必要时显式设置 `pbc="T T T"`。训练文件中的力列不会成为额外施加的外力。[model.xyz 格式](https://gpumd.org/gpumd/input_files/model_xyz.html)

### 9.2 编写 `md/run.in`

下面先进行 10 ps 的 300 K NVT 预平衡，再进行 10 ps NVE 观察能量守恒。保存为 `md/run.in`：

```text
potential nep.txt
velocity 300
time_step 1

ensemble nvt_nhc 300 300 100
dump_thermo 100
run 10000

ensemble nve
dump_thermo 100
run 10000
```

`potential` 指定模型，`velocity 300` 初始化速度。`time_step 1` 表示 1 fs；10000 步因此对应 10 ps。`nvt_nhc` 采用 Nose–Hoover chain 恒温方法，温控参数 `100` 表示 $\tau_T/\Delta t=100$，在这里对应 100 fs。每段 `run` 前重新给出所需系综和输出设置。[potential](https://gpumd.org/gpumd/input_parameters/potential.html)、[标准系综](https://www.gpumd.org/gpumd/input_parameters/ensemble_standard.html)、[耦合参数单位](https://gpumd.org/gpumd/input_parameters/ensemble.html)、[时间步长](https://gpumd.org/gpumd/input_parameters/time_step.html)

本例的时长和步长用于初步检查，不能视为针对所有材料的收敛设置。轻元素、高频振动、强碰撞或极端条件往往需要进一步减小步长并验证。

### 9.3 运行与检查

```bash
(cd md && "$GPUMD_ROOT/src/gpumd" > gpumd.log 2>&1)
```

`thermo.out` 的前九列依次为：

```text
T K U Pxx Pyy Pzz Pyz Pxz Pxy
```

其中温度单位为 K，动能和势能是**整个体系的 eV**，压力单位为 GPa；后九列是晶胞矢量。这里的 `K` 表示动能，容易与温度单位 Kelvin 混淆。[thermo.out 格式](https://gpumd.org/gpumd/output_files/thermo_out.html)

至少检查以下项目：

1. NVT 阶段温度围绕目标值涨落，能量与压力没有非物理的突然发散。
2. NVE 阶段检查 $K+U$，而不只检查势能 $U$。可比较更小步长下单位原子总能量的漂移率。
3. 体系是否出现异常结构变化。若需观察轨迹，应按本版手册配置位置输出，并结合结构可视化工具检查。
4. 若计算压力相关性质，需另外验证参考 virial / 应力。本教程训练时关闭了 virial 损失。

能量守恒检查约束积分与数值行为，不能单独证明参考势能面准确。短时 MD 稳定，也不能替代目标物性验证。

## 10. 换成自己的 DFT 数据

### 10.1 从研究目标倒推数据覆盖

先写清楚计划研究的元素、成分、结构相、温压范围与现象，再决定需要哪些结构。

| 目标 | 应考虑的数据环境 | 还需验证什么 |
| --- | --- | --- |
| 晶体振动、热膨胀 | 平衡结构、小位移、不同体积、目标温区热扰动 | 晶格常数、EOS、声子、温度下体积 |
| 液体、高温行为 | 多温度、多密度液体及相关过渡环境 | RDF、扩散、稳定性、状态方程 |
| 缺陷与扩散 | 空位、间隙、局域畸变、迁移路径附近构型 | 缺陷形成能、迁移势垒 |
| 表面或界面 | 相应低配位与界面环境，充分真空处理 | 表面能、界面结构和稳定性 |
| 合金、多成分 | 不同组分与局域配位，相关竞争相 | 混合 / 形成能与相稳定性 |

这是数据设计建议，不代表每项任务都需要全部结构。多元素模型只见过各元素的纯相，并不等于已学会所有异种原子的相互作用。

### 10.2 参考计算的一致性

应统一或明确记录泛函、赝势、平面波截断、k 点精度、电子收敛标准、展宽与磁性设定等。若混用不同能量零点或计算精度，模型可能主要在拟合数据之间的系统差异。

对每帧至少保存结构、总能量和原子力；研究压力、弹性、NPT 或 EOS 时，尽量提供经过检查的构型应力 / virial。只保留电子计算收敛且标签可信的帧。能读取 XML 文件不等于电子计算已经收敛。

### 10.3 VASP 转换示例

附录 C 给出使用 ASE 读取 `vasprun.xml` 并显式写出 GPUMD 格式的脚本。使用前确认能量约定：脚本选用 `force_consistent=True` 对应的能量，并读取未施加约束修正的参考力。对有限电子温度计算，要检查自由能、外推能与目标物理量的关系，保持所有数据标签约定一致。[ASE VASP 读取实现](https://docs.ase-lib.org/_modules/ase/io/vasp.html)、[ASE Atoms 接口](https://docs.ase-lib.org/_modules/ase/atoms.html)

把脚本保存为 `vasp_to_nep.py` 后：

```bash
python vasp_to_nep.py /path/to/vasprun.xml data/my_reference.xyz
```

脚本保留每个离子步。对独立静态标注，通常每个文件只对应一个结构；对 AIMD，应先抽帧去相关，再按来源分组划分数据。批量转换不同任务时，额外保存原始文件、帧索引及计算设置清单。

脚本要求能量、力和应力均可读取。若没有应力，不应填零假装存在标签；可以按实际需求修改写出逻辑，并关闭相应损失项。其他 DFT 软件的数据也可转换，但需要重新核对符号、单位和元素顺序。

### 10.4 迁移训练配置

更换体系时至少修改 `type`，并重新评估截断范围与数据标签。若有可靠 virial，可从 `lambda_v 0.1` 作为初始尝试，再根据验证结果调整；这是当前参数默认值，不是所有体系的最优权重。[lambda_v](https://gpumd.org/nep/input_parameters/lambda_v.html)

不要只替换 XYZ 文件而沿用 PbTe 的模型和重启状态。新训练目录应保存本次的数据、实际参数、代码版本和运行记录。

## 11. 如何逐步改进模型？

建议按下面的顺序处理，而不是一次修改所有超参数：

1. **检查标签。** 确认总量 / 每原子量、力和应力单位、晶胞排列及电子收敛。
2. **检查覆盖和划分。** 验证集中是否存在训练集完全没有见过的结构环境？训练集是否被某一类大量相似帧占据？
3. **检查优化。** 若训练尚未趋于稳定，比较延长训练后的完整数据误差。小批量造成持续波动时，可评估增大 `batch`，同时观察显存消耗。[batch 指南](https://gpumd.org/nep/input_parameters/batch.html)
4. **调损失权重。** 一次改一个主要权重，同时报告能量、力和 virial 的变化，避免只挑其中最好的数字。
5. **再调模型容量和截断。** 比较 `neuron`、`n_max`、`basis_size`、截断范围对误差与推断速度的影响。
6. **验证目标物性。** 对目标量做结构、尺寸、步长和采样长度等必要的收敛检查。

若多个模型在候选构型上预测分歧较大，可以优先挑出这些构型重新做参考标注。分歧只是选点信号，不是严格误差上界；模型可能共同犯错。潜在空间选点等策略见[NEP 工作流论文](https://arxiv.org/abs/2205.10046)。

## 12. 常见问题排查

| 问题 | 常见原因 | 建议动作 |
| --- | --- | --- |
| 程序找不到数据或输入 | 当前工作目录错误、文件名错误 | 在含 `nep.in` 和数据的目录运行 `nep` |
| 初始化时模型不一致报错 | 旧重启文件；元素顺序、描述符或网络不匹配 | 核对输入和模型；新实验使用新目录 |
| 能量偏差异常大 | 总能量误写为每原子量、零点混乱、参考计算不一致 | 逐帧对照原始输出，不先靠调权重补救 |
| 力偏差约差一个固定倍数 | 单位转换错误 | 检查 eV/Å、Hartree/Bohr 等换算 |
| virial 正负或大小明显不对 | 应力符号、体积因子、GPa 单位或张量顺序错误 | 手算一个已知应变结构并核对 |
| 训练很好、验证很差 | 过拟合或分布差异 | 按结构族分析；补充数据；比较保存模型 |
| 验证误差异常漂亮 | 相邻帧、重复构型跨集合 | 按独立轨迹 / 来源重新划分 |
| 显存不足 | 批量、结构原子数或截断导致内存需求过高 | 优先评估减小批量；大测试集可分块预测 |
| MD 突然发散 | 结构重叠、步长过大、外推、势能面缺陷 | 检查发散前构型，减小步长并补充参考环境 |
| NVT 温度稳定但结果不可信 | 恒温器控制温度，不能证明势能面准确 | 补做 NVE 数值检查及目标物性对照 |
| prediction 没评估到指定数据 | 数据只放在 `test.xyz` | 将待评估数据复制为评估目录的 `train.xyz` |

## 13. 完成检查与实验记录

第一次练习结束时，应能在文件层面确认：

- [ ] 两个可执行程序编译完成，记录了固定版本与提交号。
- [ ] 数据拆分清单、训练输入与日志已保存。
- [ ] 已得到模型和重启文件，能解释训练 / 验证曲线。
- [ ] 对固定模型重新预测，报告误差定义、单位和集合来源。
- [ ] 用同一模型完成短时 NVT / NVE，检查了数值和结构行为。
- [ ] 明确当前数据覆盖范围，以及尚未验证的研究条件。

建议为每次研究训练保存：代码提交号、GPU 与 CUDA 信息、Python 依赖版本、数据来源和校验值、划分方式、完整输入、日志、选定模型及选择理由。最终论文或报告还应说明参考计算设置、测试集独立性和目标物性的验证结果。

## 附录 A：`split_xyz.py`

这个脚本专用于本文示例以及同样采用 `species + pos + force` 七列排列的文件。它不是覆盖全部扩展 XYZ 语法的通用解析器。任意附加列或不同列顺序应先适配解析逻辑。

```python
import csv
import math
import re
import sys
from pathlib import Path


def field(header, key):
    pattern = rf'\b{key}\s*=\s*(?:"([^"]*)"|(\S+))'
    match = re.search(pattern, header, re.IGNORECASE)
    if match is None:
        raise ValueError(f"Missing field: {key}")
    return match.group(1) if match.group(1) is not None else match.group(2)


def read_frames(path):
    lines = Path(path).read_text(encoding="utf-8-sig").splitlines()
    frames, sizes, species = [], [], set()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].strip())
        if n <= 0 or i + n + 2 > len(lines):
            raise ValueError(f"Invalid/truncated frame at line {i + 1}")
        header = lines[i + 1]
        props = field(header, "properties").lower()
        if props not in (
            "species:s:1:pos:r:3:force:r:3",
            "species:s:1:pos:r:3:forces:r:3",
        ):
            raise ValueError("This script requires exactly species, pos, force")
        energy = float(field(header, "energy"))
        cell = [float(v) for v in field(header, "lattice").split()]
        if len(cell) != 9 or not all(math.isfinite(v) for v in [energy] + cell):
            raise ValueError("Invalid energy or lattice")
        for row in lines[i + 2:i + n + 2]:
            values = row.split()
            if len(values) != 7:
                raise ValueError("Expected seven atom columns")
            if not all(math.isfinite(float(v)) for v in values[1:]):
                raise ValueError("Non-finite position or force")
            species.add(values[0])
        frames.append("\n".join(lines[i:i + n + 2]) + "\n")
        sizes.append(n)
        i += n + 2
    return frames, sizes, species


def main():
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python split_xyz.py input.xyz output_dir")
    frames, sizes, species = read_frames(sys.argv[1])
    if len(frames) < 2:
        raise ValueError("Need at least two frames")
    cut = max(1, min(len(frames) - 1, int(0.8 * len(frames))))
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    targets = [out / name for name in ("train.xyz", "test.xyz", "split.csv")]
    if any(p.exists() for p in targets):
        raise FileExistsError("Split outputs exist; choose a fresh directory")
    targets[0].write_text("".join(frames[:cut]), encoding="utf-8")
    targets[1].write_text("".join(frames[cut:]), encoding="utf-8")
    with targets[2].open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["source_frame_0based", "set", "natoms"])
        for index, n in enumerate(sizes):
            writer.writerow([index, "train" if index < cut else "validation", n])
    print(f"frames={len(frames)}, train={cut}, validation={len(frames) - cut}")
    print(f"species={sorted(species)}, atoms/frame={min(sizes)}..{max(sizes)}")


if __name__ == "__main__":
    main()
```

## 附录 B：`analyze_nep.py`

脚本针对标准能量型 NEP。这里力的 P95 和最大误差均按**力分量绝对误差**统计；如需逐结构或逐元素统计，应结合原始 XYZ 中的原子数与元素信息扩展。

```python
import csv
import sys
from pathlib import Path

import numpy as np


def main():
    if len(sys.argv) != 3 or sys.argv[2] not in ("train", "test"):
        raise SystemExit("Usage: python analyze_nep.py directory train|test")
    root, subset = Path(sys.argv[1]), sys.argv[2]
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        plt = None
        print("Matplotlib unavailable: metrics only, skipping plots")

    specs = [
        ("energy", 1, "eV/atom"),
        ("force", 3, "eV/Angstrom"),
        ("virial", 6, "eV/atom"),
    ]
    records = []
    for name, width, unit in specs:
        path = root / f"{name}_{subset}.out"
        if not path.exists():
            if name != "virial":
                raise FileNotFoundError(path)
            continue
        data = np.loadtxt(path, ndmin=2)
        if data.shape[1] != 2 * width:
            raise ValueError(f"Unexpected column count in {path}")
        pred, ref = data[:, :width], data[:, width:]
        mask = np.isfinite(pred) & np.isfinite(ref)
        if name == "virial":
            mask &= ref != -1e6
        if not mask.any():
            print(f"{name}: no valid reference labels, skipped")
            continue
        if name != "virial" and not mask.all():
            raise ValueError(f"Non-finite values in {path}")
        error = (pred - ref)[mask]
        rmse = float(np.sqrt(np.mean(error ** 2)))
        mae = float(np.mean(np.abs(error)))
        p95 = float(np.percentile(np.abs(error), 95))
        maxabs = float(np.max(np.abs(error)))
        records.append([name, unit, error.size, rmse, mae, p95, maxabs])
        print(f"{name}: RMSE={rmse:.6g}, MAE={mae:.6g}, "
              f"P95={p95:.6g}, MAX={maxabs:.6g} [{unit}]")
        if plt is not None:
            x, y = ref[mask], pred[mask]
            lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
            if lo == hi:
                lo, hi = lo - 0.5, hi + 0.5
            fig, ax = plt.subplots(figsize=(5, 5))
            ax.scatter(x, y, s=5, alpha=0.3, rasterized=True)
            ax.plot([lo, hi], [lo, hi], "k--", linewidth=1)
            ax.set(xlabel=f"Reference ({unit})", ylabel=f"NEP ({unit})",
                   title=f"{name}: RMSE={rmse:.4g}", xlim=(lo, hi), ylim=(lo, hi))
            ax.set_aspect("equal", adjustable="box")
            fig.tight_layout()
            fig.savefig(root / f"parity_{name}_{subset}.png", dpi=180)
            plt.close(fig)

    with (root / f"metrics_{subset}.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(["quantity", "unit", "n_components", "rmse",
                         "mae", "p95_abs", "max_abs"])
        writer.writerows(records)

    loss_path = root / "loss.out"
    if plt is None or not loss_path.exists():
        return
    text = loss_path.read_text(encoding="utf-8")
    headers = [line.split()[2:] for line in text.splitlines()
               if line.startswith("# columns ")]
    if not headers:
        print("No named loss header: skipping curve; check your GPUMD version")
        return
    if any(names != headers[0] for names in headers):
        raise ValueError("Different loss column layouts found in one file")
    names = headers[0]
    loss = np.loadtxt(loss_path, ndmin=2)
    if loss.shape[1] != len(names):
        raise ValueError("loss.out header/data mismatch")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for ax, quantity, unit in zip(
        axes, ("energy", "force"), ("eV/atom", "eV/Angstrom")
    ):
        for label in ("train", "test"):
            key = f"rmse_{quantity}_{label}"
            if key in names:
                ax.plot(loss[:, names.index("generation")],
                        loss[:, names.index(key)], label=label)
        ax.set(xlabel="Generation", ylabel=f"RMSE ({unit})", title=quantity)
        ax.legend()
    fig.tight_layout()
    fig.savefig(root / "loss_energy_force.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
```

## 附录 C：`vasp_to_nep.py`

脚本使用 ASE 的 `vasp-xml` 读取器；通过 `voigt=False` 直接取得 3×3 应力，避免混淆六分量顺序。应力转换为总 virial 后按行展开。它假定输入为已核实收敛的三维周期性计算，不自动检查电子收敛。[ASE 读取接口](https://docs.ase-lib.org/_modules/ase/io/formats.html)、[应力接口](https://docs.ase-lib.org/_modules/ase/atoms.html)

```python
import sys
from pathlib import Path

import numpy as np
from ase.io import iread


def numbers(values):
    return " ".join(f"{float(v):.16g}" for v in np.asarray(values).ravel())


def main():
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python vasp_to_nep.py vasprun.xml output.xyz")
    source, output = sys.argv[1], Path(sys.argv[2])
    output.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    # Exclusive creation prevents accidental replacement of existing labels.
    with output.open("x", encoding="utf-8") as handle:
        for atoms in iread(source, index=":", format="vasp-xml"):
            if not atoms.pbc.all() or atoms.get_volume() <= 0:
                raise ValueError("Expected a 3D periodic cell with positive volume")
            energy = atoms.get_potential_energy(force_consistent=True)
            forces = atoms.get_forces(apply_constraint=False)
            stress = atoms.get_stress(voigt=False, apply_constraint=False,
                                      include_ideal_gas=False)
            virial = -atoms.get_volume() * stress
            arrays = [atoms.cell.array, atoms.positions, forces, virial,
                      np.asarray([energy])]
            if not all(np.isfinite(a).all() for a in arrays):
                raise ValueError(f"Non-finite label at frame {count}")
            header = (
                f'Lattice="{numbers(atoms.cell.array)}" '
                f'energy={energy:.16g} virial="{numbers(virial)}" '
                'Properties=species:S:1:pos:R:3:force:R:3 pbc="T T T"'
            )
            handle.write(f"{len(atoms)}\n{header}\n")
            for symbol, position, force in zip(
                atoms.get_chemical_symbols(), atoms.positions, forces
            ):
                handle.write(f"{symbol} {numbers(position)} {numbers(force)}\n")
            count += 1
    if count == 0:
        raise ValueError("No ionic frames found")
    print(f"Wrote {count} frames to {output}")


if __name__ == "__main__":
    main()
```

若转换途中发生错误，输出可能只包含前面已经写出的帧；不要把它直接当作完整数据集。检查原始任务、修复问题后，使用新文件名重新转换。

## 官方资料与建议阅读

1. [GPUMD v5.9.1 发布页](https://github.com/brucefan1983/GPUMD/releases/tag/v5.9.1)：本文固定的软件版本。
2. [GPUMD 发布版手册](https://gpumd.org/)：安装、输入文件、参数与输出格式；使用其他版本时应核对对应文档。
3. [固定版本的示例目录](https://github.com/brucefan1983/GPUMD/tree/v5.9.1/examples)：本文 PbTe 数据及 MD 初始结构来源。
4. [GPUMD-Tutorials](https://github.com/brucefan1983/GPUMD-Tutorials)：进一步学习应用流程。
5. [Fan 等，Physical Review B 104, 104309（2021）](https://arxiv.org/abs/2107.08119)：NEP 的最初方法。
6. [Fan 等，Journal of Chemical Physics 157, 114801（2022）](https://arxiv.org/abs/2205.10046)：NEP 描述符、实现及工作流。
7. [Song 等，Nature Communications 15, 10208（2024）](https://doi.org/10.1038/s41467-024-54554-x)：NEP4 与多元素模型相关工作。

> 初稿核验说明：已对照官方 v5.9.1 手册及固定版本示例核查核心参数、文件命名、预测入口、单位与输出列。三段 Python 脚本均通过语法检查；拆分脚本已用人工构造的 25 帧输入验证 20/5 划分，误差统计已用已知数值验证，并检查了缺失 virial 标签的屏蔽。绘图与真实 VASP 文件转换未执行；GPU 训练耗时、收敛误差、MD 稳定性和科研物性尚需在实际运行环境中验证。
<!--stackedit_data:
eyJoaXN0b3J5IjpbMTgzMzAxMzc0OV19
-->