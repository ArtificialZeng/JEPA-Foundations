# JEPA 数学基础

面向联合嵌入预测架构（JEPA）与预测世界模型的理论研究：可辨识性、坐标歧义、最优解结构、决策充分性及实际训练目标的数学能力边界。

[English](README.md)

> **研究状态：** AI 辅助研究初稿；在明确假设下给出解析证明与可复现的合成数值核验。尚未经过独立同行评审，优先权仍待全面核验，不主张证明所有 JEPA 架构可行或不可行。

## 按问题选读

从你关心的问题开始。第一、二篇链接到英文论文，第三至十篇链接到中文结论。下表之后的完整目录列出论文、证明审查资料和复现代码。

| 研究问题 | 论文 |
| --- | --- |
| 预测准确时，学到的坐标是否唯一？哪些信息可以用有限维线性模型读出？ | [I · 坐标歧义](studies/JEPAPhase/manuscript.pdf) · [II · 有限维读出](studies/JEPAPhase2/extension.pdf) |
| 预测目标是否保留了决策需要的信息？训练时允许使用整个批次会改变什么？ | [III · 决策充分性](studies/JEPALimitsV3/研究结论.md) · [IV · 批次耦合](studies/JEPABatchBoundary/研究结论.md) |
| 在有噪声的环境中，保留决策信息要增加多少预测损失？ | [V · 决策信息的代价](studies/JEPARateDistortion/研究结论.md) · [VI · 信息容量](studies/JEPACapacity/研究结论.md) |
| 相同的预测损失能否对应不同的信息容量？观测范围和外部参照能否消除歧义？ | [VII · 相同损失景观](studies/JEPAUniversality/研究结论.md) · [VIII · 观测阶数](studies/JEPAPredictiveOrder/研究结论.md) · [IX · 内生目标](studies/JEPAEndogenousLimits/研究结论.md) |
| 即使对未来状态的均值预测准确，按预测距离选择行动也可能错失目标吗？ | [X · 目标规划](studies/JEPAGoalGeometry/研究结论.md) |

## 研究论文（按成果重要性及暂定级别排序）

按暂定学术成果重要性及级别由高到低排列；同一级别优先列出基础性更强的成果，阶段编号仍保留原研究时间顺序。第 IX 篇排在首位，因为它给出独立于特定损失的全潜变量律障碍和修复条件；VIII 研究原始信息访问边界，VII 研究依赖几何结构的容量分离。第 X 篇位列 A+ 候选之首，因为它直接对应 LeWorldModel 的部署规划规则并给出尖锐几何遗憾定律。

| 研究 | 论文与相关资料 | 主要研究问题及结论 | 暂定级别 |
| --- | --- | --- | --- |
| **IX. 内生目标的识别障碍** | [PDF](studies/JEPAEndogenousLimits/manuscript.pdf) · [LaTeX](studies/JEPAEndogenousLimits/manuscript.tex) · [复现说明](studies/JEPAEndogenousLimits/README.md) · [创新性审计](studies/JEPAEndogenousLimits/novelty_audit.md) · [证明审计](studies/JEPAEndogenousLimits/proof_audit.md) · [中文研究结论](studies/JEPAEndogenousLimits/研究结论.md) | 完整潜变量干预轨迹能否识别决策信息？在延迟封闭受控模型中证明内生目标的全轨迹等价，给出有限及连续瓶颈变体、外部均值锚的必要充分秩条件、固定随机锚统一控制证书及尖锐任务比较校准。 | **A+ / 冲击 S 级候选** |
| **VIII. 预测学习的阶数边界** | [PDF](studies/JEPAPredictiveOrder/manuscript.pdf) · [LaTeX](studies/JEPAPredictiveOrder/manuscript.tex) · [复现说明](studies/JEPAPredictiveOrder/README.md) · [创新性审计](studies/JEPAPredictiveOrder/novelty_audit.md) · [证明审计](studies/JEPAPredictiveOrder/proof_audit.md) · [中文研究结论](studies/JEPAPredictiveOrder/研究结论.md) | 原始观测访问限制何时妨碍控制？有限因果系统回报与 minimax 遗憾判据、低阶观测不可辨识世界、精确有噪掩码曝光代价，以及明确访问条件下的外部锚定和递归修复。 | **A+ / 冲击 S 级候选** |
| **VII. 相同预测损失景观，不同信息容量** | [PDF](studies/JEPAUniversality/manuscript.pdf) · [LaTeX](studies/JEPAUniversality/manuscript.tex) · [复现说明](studies/JEPAUniversality/README.md) · [创新性审计](studies/JEPAUniversality/novelty_audit.md) · [证明审计](studies/JEPAUniversality/proof_audit.md) · [中文研究结论](studies/JEPAUniversality/研究结论.md) | 完整仿射预测损失景观能否决定鲁棒任务信息？构造全谱等价的 Gaussian 与 Poisson 世界，证明白化仿射损失景观完全对应、精确有噪信息容量不同；推广至强对数凹连续背景，给出格点背景的线性可达性、非扩张编码器分离及读出器的尖锐分辨率指数。 | **A+ / 冲击 S 级候选** |
| **VI. 联合嵌入预测架构的信息容量定理** | [PDF](studies/JEPACapacity/manuscript.pdf) · [LaTeX](studies/JEPACapacity/manuscript.tex) · [复现说明](studies/JEPACapacity/README.md) · [创新性审计](studies/JEPACapacity/novelty_audit.md) · [证明审计](studies/JEPACapacity/proof_audit.md) · [中文研究结论](studies/JEPACapacity/研究结论.md) | 近最优 JEPA 的任务信息容量究竟是多少？在限定平稳乘积模型中，对非可逆开放动作串、多预测目标与四类预测头建立精确容量定律；给出任务比例代价、匹配噪声训练边界及非扩张白化高斯编码刚性定理。 | **A+ / 冲击 S 级候选** |
| **X. 目标规划的几何极限** | [PDF](studies/JEPAGoalGeometry/manuscript.pdf) · [LaTeX](studies/JEPAGoalGeometry/manuscript.tex) · [复现说明](studies/JEPAGoalGeometry/README.md) · [核验日志](studies/JEPAGoalGeometry/verification.txt) · [中文研究结论](studies/JEPAGoalGeometry/研究结论.md) | 即使无损编码、精确条件均值和全局最优动作搜索，潜空间距离规划能否保证最大目标成功概率？给出任意不同范数编码的精确最坏遗憾、欧氏正则单纯形 minimax 常数、固定维度尖锐渐近指数，以及范数和方差修复；固定有限上下文菜单世界统一逼近所有编码的下界。 | **A+ 候选** |
| **V. 联合嵌入预测架构的决策信息代价** | [PDF](studies/JEPARateDistortion/manuscript.pdf) · [LaTeX](studies/JEPARateDistortion/manuscript.tex) · [复现说明](studies/JEPARateDistortion/README.md) · [创新性审计](studies/JEPARateDistortion/novelty_audit.md) · [证明审计](studies/JEPARateDistortion/proof_audit.md) · [中文研究结论](studies/JEPARateDistortion/研究结论.md) | 有噪声部署下保留规定决策性能的预测代价究竟是多少？给出 Chen 的公开 OP2（JointPrice）猜想的候选完整解析证明、精确联合极限常数与率失真推广，刻画仿射与无限精度非线性训练头的两倍差异及匹配可达构造。 | **A+ 候选** |
| **IV. 联合嵌入预测架构的数学能力边界 IV：批次耦合** | [PDF](studies/JEPABatchBoundary/manuscript.pdf) · [LaTeX](studies/JEPABatchBoundary/manuscript.tex) · [复现说明](studies/JEPABatchBoundary/README.md) · [创新性审计](studies/JEPABatchBoundary/novelty_audit.md) · [证明审计](studies/JEPABatchBoundary/proof_audit.md) · [中文研究结论](studies/JEPABatchBoundary/研究结论.md) | 训练投影层依赖整批样本时，JEPA 目标发生什么根本变化？有限代码本的全部最优解与决策判据、逐样本和批次耦合 Gaussian 正则极限分离、双 BN 架构的秩编码构造及独立伴随批次诊断。 | **A− / A 候选** |
| **III. 联合嵌入预测架构的数学能力边界** | [PDF](studies/JEPALimitsV3/manuscript.pdf) · [LaTeX](studies/JEPALimitsV3/manuscript.tex) · [复现说明](studies/JEPALimitsV3/README.md) · [创新性审计](studies/JEPALimitsV3/novelty_audit.md) · [证明审计](studies/JEPALimitsV3/proof_audit.md) · [中文研究结论](studies/JEPALimitsV3/研究结论.md) | 学习目标 JEPA 能否保证任务及决策充分性？在限定模型下刻画最优分区、真实碰撞与近碰撞的尖锐阈值、全部近最优解的决策校准、有限群预测头容量及噪声控制边界。 | **A− / A 候选** |
| **II. 预测世界模型的紧性边界** | [PDF](studies/JEPAPhase2/extension.pdf) · [LaTeX](studies/JEPAPhase2/extension.tex) · [复现说明](studies/JEPAPhase2/README.md) · [第二轮审查](studies/JEPAPhase2/review_audit.md) | 何时存在统一有限维线性读出字典？给出本质谱与紧性边界、跨动作恢复证书、光滑坐标歧义及特定规范类的精确 minimax 锚点风险。 | **B+** |
| **I. 联合嵌入预测世界模型的可辨识性与无限坐标歧义** | [PDF](studies/JEPAPhase/manuscript.pdf) · [LaTeX](studies/JEPAPhase/manuscript.tex) · [复现说明](studies/JEPAPhase/README.md) · [初步优先权审计](studies/JEPAPhase/novelty_audit.md) | 线性编码器何时全局最优？预测能否确定物理坐标？在特定高斯持续性模型中给出精确条件，并构造无限多个具有相同观测律、两两线性正交的高斯坐标系。 | **B+** |

**级别约定：** 暂定级别是内部学术评估，并非同行评审结果、发表级别或已实现的历史影响力。B+ 表示有价值但适用范围较窄、创新性尚待进一步核验的理论贡献；A− / A 候选表示有较广基础性问题与实质解析证明支撑、仍需独立证明审查、完整优先权核查及经验验证的候选成果。A+ 候选表示针对实质性公开数学问题的候选解决或更加广泛的尖锐定理；A+ / 冲击 S 级候选标识最有潜力的基础性研究方向，并非已获 S 级认定。十项均未被认定为 S 级历史性突破。

## 复现及后续问题

十项研究均附带 Python 代码、核验输出、依赖及 SHA-256 校验清单，部分附有 CSV 和图表，无需外部数据或 GPU。在对应研究目录下先运行 `sha256sum -c SHA256SUMS`，再依照各研究 README 运行核验脚本。数值检验及部分精确有理数证书并不等于通用定理的机器形式化证明。

第三至第九稿明确区分与 Chen 等已有工作的重合和候选增量。第五稿的 OP2 候选证明为解析结果，尚未完整 Lean 形式化；第六稿的容量定理及第七稿的等谱景观分离、连续背景熵估计与架构边界均待独立证明审查；混合与奇异背景及离散匹配噪声非线性头仍是开放问题。第八、九稿仍须独立审查，特别是连续 Brouwer 度稳定性、可容许编码器类以及真实上下文/目标视图和目标条件规划的适用性；低阶观测限制不等同于 token 掩码比例。第十稿给出随机终点目标成功概率的最坏情形定理，仍须独立审查凸几何 minimax 与球面打包论证及优先权，并验证连续目标邻域与实际训练规划器，不代表真实机器人失败率。后续需要独立审稿、完整优先权核查及真实固定容量神经网络验证。第四稿针对训练投影层的明确模型，不等同于证明官方 LeJEPA 冻结骨干网络失效。
