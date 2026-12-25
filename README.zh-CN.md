# JEPA 数学基础

面向联合嵌入预测架构（JEPA）与预测世界模型的理论研究，重点探讨可辨识性、坐标歧义及恢复条件。

[English](README.md)

> **研究状态：** AI 辅助研究初稿；在明确假设下给出解析证明与可复现的合成数值核验。尚未经过独立同行评审，优先权仍待全面核验，不主张证明所有 JEPA 架构可行或不可行。

| 研究 | 论文与复现资料 |
| --- | --- |
| **联合嵌入预测世界模型的可辨识性与无限坐标歧义** | [PDF](studies/JEPAPhase/manuscript.pdf) · [LaTeX](studies/JEPAPhase/manuscript.tex) · [复现说明](studies/JEPAPhase/README.md) · [初步优先权审计](studies/JEPAPhase/novelty_audit.md) |
| **预测世界模型的紧性边界** | [PDF](studies/JEPAPhase2/extension.pdf) · [LaTeX](studies/JEPAPhase2/extension.tex) · [复现说明](studies/JEPAPhase2/README.md) · [第二轮审查](studies/JEPAPhase2/review_audit.md) |

## 主要结果

- 在特定的高斯随机持续性模型中，精确刻画线性编码器成为总体全局最优解的充要条件。
- 构造控制重置模型下无限多个具有相同观测律、两两线性正交的高斯坐标系。
- 给出白化预测框架的统一有限维线性读出空间的本质谱边界，以及紧算子的容量界限。
- 在校准条件均值矩阵和紧算子假设下给出跨动作的共同字典恢复证书；同时构造光滑动作依赖模型的精确坐标歧义，并证明特定平面规范类下有限监督锚点的 minimax 重建误差公式。

两项研究均附带 Python 代码、CSV 输出、核验日志、图表与 SHA-256 校验清单，无需外部数据或 GPU。复现数值检验并不等于形式化机器证明。最接近的近期投稿的完整正文仍需比较，研究成果尚需独立审稿与真实任务验证。
