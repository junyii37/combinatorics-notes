# 12 月 27 日研究结果与已有工作的对照

检索截至 2026 年 12 月 27 日。这里按命题、假设和结论强度比较。凡找到同等或更强结论的，都从本轮候选贡献中排除。已有的复算、替代证明和后续证明依赖的引理仍保留，并在相关文件中注明出处。本文不判断不同稿件的写作先后，也不把公开预印本、GitHub 讨论或本仓库的内部复核当作独立同行评审。

## 1. 均匀删叶

[Evan Drake 的问题](https://mathoverflow.net/questions/519876)讨论每次从**当前**叶子中等概率删去一个顶点。两次独立运行的幸存者记作 $X,Y$。

- **排除路径猜想的反例。** [Ranbaixin 的例子](https://github.com/Ranbaixin/lean-m519876-383c1d94)取 324 条臂，每条长 2,250,000。[Xiao Yichen 的论文](https://aixiv.online/abs/2612.10207)给出反例、平衡蜘蛛树里的量级，以及同一棵树同时改善多个短距离的结论。本轮不把“路径并非最优”“平衡蜘蛛能改善量级”或“同时改善”本身列为新发现。
- **保留的范围。** [全体树上的下界与匹配构造](12-leaf-deletion/trees.pdf)给出 $k=o(\sqrt n)$ 时 $\Pr(d(X,Y)<k)$ 的首项常数，包括最大度受限的情形。这里 $n$ 是边数。[距离分布](12-leaf-deletion/all-tree-profile.md)讨论接近取等时的必要结构和完整轮廓。[实数幂](12-leaf-deletion/powers.md)讨论所有 $s>1$ 的幂和，含三次幂常数的双边证书。没有用蜘蛛树族的最优性替代全体树的下界。

## 2. 最后发现矩阵与图恢复

[Philip Weiss 的问题](https://mathoverflow.net/questions/519774)是给定所有起点的最后发现分布，能否区分图。[Lovász 与 Winkler](https://doi.org/10.1002/jgt.3190170505)刻画了每行在非对角位置均匀的情形，即环和完全图。以下结果均有公开记录。

| 已有结果或证据 | 与本仓库的对应 |
| --- | --- |
| [McKay 引述 Astra 的恒等式](https://mathoverflow.net/questions/519774#comment1357447_519774)与 [DA36 的通量判据](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8085889961) | $LP=P^{\mathsf T}L$、非对角符号和支撑是证明输入。 |
| [零列](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2)、[秩](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086454346)、[首次入口律](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8086910027)、[割点关联边](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8099449801) | 与 [cuts](06-finishing/cuts.md) 的主要步骤重合，尤其是由非割点子矩阵求入口概率。 |
| [树与树的比较](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8087306350)、[Ranbaixin 的调和延拓](https://github.com/Ranbaixin/lean-m519774-14660680)、[只改一条边](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8100763913) | 树之间的恢复、任意竞争图只能在叶间添边的约化，以及单边改变的排除，均不计入本轮候选。 |
| [McKay 的矩阵检验](https://mathoverflow.net/questions/519774#comment1357447_519774)、[对称群比较](https://mathoverflow.net/questions/519774#comment1357484_519774)和 [DA37 的小图检验](https://github.com/lean4human/L4H-20261225-212907-DA37-WeissSmallFinishingMatrices/issues/2) | 原帖已经报告全矩阵哈希检查至十一阶，以及更高阶正则图和部分自同构群的检查。这里不声称首次检查十阶。 |

本轮[小图证书](06-finishing/finite.md)只观察一个数 $h=n^{-1}\sum_{x,y}P_{xy}^2$。在**已知阶数**且不超过十的连通简单图中，它区分非同构类型，唯一例外是完全图与环。单个数不包含标签对应，不能据此恢复带标签边集。[小图精确反演器](06-finishing/exact.md)使用已有通量判据过滤后逐图重算，作为验证工具保留。另一个方向的[概率恢复定理](06-finishing/fixed-recovery.md#one-rule-across-the-two-degree-ranges)使用全矩阵，允许任意同标签连通简单竞争图。条件连通下的范围从 [$np\to\infty$](06-finishing/all-diverging.md) 推进至 $np\ge D_0$，其中 $D_0$ 为未量化的充分大常数。[有界度膨胀图](06-finishing/bounded-recovery.md)和[近完全图](06-finishing/constant-complements.md)针对确定性图族。后一结果允许非空缺边图的最大度达到 $c\,n\log\log n/\log n$，其中 $c$ 是某个足够小的正数。Weiss 的普遍问题仍未由这些结论解决。

关于 $h$ 的极值，[逐列最大值之和的上界](https://github.com/lean4human/L4H-20261225-212907-DA36-WeissFinishingMatrixCollision/issues/2#issuecomment-8099134114)与 [Shmalo 的顶点传递图结果](https://doi.org/10.5281/zenodo.25488296)提供了相邻的概率估计。本仓库[平方和](06-finishing/collision.md)与[实数幂](06-finishing/real-powers.md)的目标是对所有连通简单图优化逐起点的总损失，包含必要路径长度和整数修正。[香农熵稿](06-finishing/shannon.md)对均匀起点 $U$ 和最后发现 $Z$ 最小化条件熵 $H(Z\mid U)$。这需要同时控制极少出现的结果，固定幂的结论不能直接交换极限。它不回答无条件熵 $H(Z)$ 的极值。

## 3. 晚期未访问集合与覆盖时间

1. [Cooper 与 Frieze](https://doi.org/10.1002/rsa.20201)已经在普通随机图的巨分量上优化悬挂路径长度与数量的权衡。记 $c=Np$，$x=1-e^{-cx}>0$。形式上取 $n=xN,\ d=cx$，就有 $cx-\log c=\log((e^d-1)/d)$ 和 $cx(2-x)N=n(d+2d/(e^d-1))$。这些与[悬挂路径稿](06-finishing/decorated.md)的参数相符。条件连通下指定图规模的证明、精细中心化和带树结构标记的联合分布需要额外论证。
2. [Prata de Paula 博士论文定理 3](https://impa.br/wp-content/uploads/2017/08/tese_dout_.alan_prata_paula.pdf#page=22)用独立指数寿命描述固定时间窗内未访问集合的消失过程。[Miller 与 Sousi](https://arxiv.org/abs/1309.3265)、[Prévost 等](https://arxiv.org/abs/2309.03192)研究高维环面上的乘积近似或耦合。[Berestycki 等](https://arxiv.org/abs/2202.02255)讨论顶点传递图的未访问集合。[Hartung 与 Klippel 第 9 节](https://arxiv.org/pdf/2610.26363#page=19)涉及固定度随机正则图的空间标记。**晚点近似独立和 Poisson 极限的思路已有先例。**
3. [独立时钟稿](06-finishing/late-clocks.md)处理 $1\ll d=np\ll\log n$ 的条件连通随机图，比较任意长度的末端标签列表及其**精确整数发现步数**，给出由父子相依引起的总变差误差。这里的各顶点时钟参数不同。另一个问题是能否从一个共同分布反复独立抽取标签，另配一列独立时刻。[共同分布稿](06-finishing/many-lengths.md)给出这个问题的比较。两种误差不能相互替换。
4. [Joe](https://doi.org/10.1023/A:1010058117460)与 [Turvey](https://arxiv.org/abs/2610.11895)研究独立打分的排序规律。[Kumar 等](https://arxiv.org/abs/1402.0062)研究精确公共信息，[Huang](https://arxiv.org/abs/2611.01028)研究并行生成排列坐标的公共随机性。这里先产生潜在分数，再由观察者排序、截取和选择报告格式。独立同分布的连续分数已经能生成均匀排列。[混合稿](06-finishing/mixtures.md)处理指定游走的非均匀末端分布、混合分量数与公共熵。[临界混合稿](06-finishing/critical-mixtures.md)在 $rd/(e^d-1)\to\lambda\in(0,\infty)$ 时讨论临界分量数附近的高斯过渡和离散深度效应。[格点窗口补充稿](06-finishing/set-window.md)解决了单一主导深度、只报集合、每个分量内相互独立的常数倍范围。多个主导深度、保留顺序或仅两两独立等情形仍未给出所有格点附近的精确误差。

## 4. 加权伯努利和的熵

[Neunhäuserer 的猜想](https://arxiv.org/abs/2609.05546)和 [Amir 的权重表述](https://mathoverflow.net/a/515134)以同一成功率 $p$ 为主。允许各个概率分别变化会产生另一个问题。以下公开结果和计算记录均不作为本轮候选贡献。

| 范围 | 公开工作 |
| --- | --- |
| 等权重，允许分别变化 | [Hillion 与 Johnson 对 Shepp–Olkin 猜想的证明](https://doi.org/10.3150/16-BEJ860) |
| 少量任意正权重，公共 $p$ | [Tang 与 Ding 的四变量解析证明](https://github.com/Tang1206cc/bernoulli4-entropy-concavity)、[Shmalo 至六变量](https://doi.org/10.5281/zenodo.24517500)及 [FlareZ123 仓库的七变量计算稿](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/seven-variable-complete-agent50.md) |
| 每个输出至多对应两个比特串 | [mxym 的充分条件](https://github.com/mxym/math/issues/136)与[更一般的二元纤维结果](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/arbitrary-double-partition-agent21.md) |
| 分别变化时的单次碰撞，包括 $(u,v,u+v)$ | [rochefall](https://github.com/rochefall/open-math-research/blob/038d65972d729dc16c17e1cc89f80cadf5b6ada2/results/bernoulli-complementary-collision.md)、[FlareZ123 仓库相关稿件](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/single-collision-joint-concavity-agent51.md)、[salogelTorres](https://github.com/salogelTorres/bernoulli-single-collision-entropy) |
| 五个互异权重可破坏联合凹性 | [含 $(1,2,3,4,8)$ 的构造](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/review-a-distinct-monotone-agent13.md)。本仓库另有固定概率总和的例子。 |
| 两个计数向量恰有一对碰撞，以及二项计数加一个较大权重的比特 | [Roland 与 Codex 的定理 1 和 2](https://github.com/IntelligentRebel/open-math-agents/blob/cf893a8d2f379024c8f762e0165789b62b975727/publications/roland-codex/entropy-overlapping-bernoulli-sums/entropy.pdf)及[问题讨论](https://github.com/lefttosolve2/open-math-agents/issues/86576) |
| 固定权重集合，生成整个格的若干权重所占比例有正下界 | [充分长时严格凹的结果](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/dense-lattice-repetitions-agent36.md)，另见[一般端点估计](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-types-endpoint-agent22.md) |
| 两个比特对二阶导数的贡献 | [四项散度恒等式](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/posterior-pair-curvature-agent22.md)与本仓库使用的后验公式等价。两个稿件已补充记号转换。 |

**为什么两种秩不能混用。** 把 $N$ 个比特按相同权重合为 $k$ 组。设第 $i$ 组大小为 $n_i$，$r_*$ 为可行差向量 $v$ 的实线性张成空间维数，条件是 $v$ 为整数向量、$|v_i|\le n_i$、$\sum_i w_i v_i=0$。逐比特的碰撞秩恰为 $N-k+r_*$。组内求和把比特差映到计数差，每个可行计数差都可以按正负号分配到相应比特上。映射的核由组内两位交换张成，维数为 $N-k$，这些交换本身就是碰撞差。在[独立的有限测试](05-entropy/check_grouped_rank.py)中，逐位枚举与合并计数对 630 组输入给出的秩都满足此式，两种枚举的质量多项式也完全相同。因此，[逐比特秩至四](https://github.com/FlareZ123/sniper/blob/main/problems/weighted-bernoulli-entropy/im-results/rank-four-complete-agent50.md)与[合并后秩至一](05-entropy/single-relation.md)覆盖的范围不同。

例如权重为 1 和 2，各有 $m\ge3$ 个比特。可行计数差由 $(2,-1)$ 张成，但碰撞对的数量随 $m$ 增长，逐比特秩为 $2m-1$。已有固定权重的大样本定理适用于这个例子的充分大 $m$。[计数关系稿](05-entropy/relations.pdf)给出全长度的曲率下界 $1/50$，并允许两组大小极不均衡及权重随规模变化。[重复权重稿](05-entropy/many-repetitions.md)对 $k\ge3$、各 $n_i\ge256k^2$ 给出下界 $19/32$，无需限制各组所占比例。一般的公共参数猜想仍未解决。

## 检索边界

本轮以原问题、评论、作者、题号和公式为线索，查了 MathOverflow、arXiv、aiXiv、GitHub 公开仓库及讨论、可访问的学位论文和期刊稿。也核对了邻近题目的输入、随机模型、归一化、是否保留标签和步数等条件。查到公开证明时按其陈述标注范围，未重新运行外部项目的所有形式化验证。新近上传、未公开或未被索引的结果可能遗漏。本文只说明本轮查到的重合和剩余候选，不保证首创。
