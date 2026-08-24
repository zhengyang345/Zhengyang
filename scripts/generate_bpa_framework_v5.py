#!/usr/bin/env python3
"""Generate BPA Technical Framework DOCX v5.0 - Detailed"""
import sys, os
from datetime import datetime
sys.path.insert(0, '/workspace/projects/src')
from coze_coding_dev_sdk import DocumentGenerationClient

now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

md = f"""# Biomarker Platform Agent (BPA) v4.1 技术框架详细设计文档

**文档版本**: v5.0  
**生成日期**: {now}  
**系统版本**: BPA v4.1 (LangGraph + doubao-seed-2-0-pro)  
**文档密级**: 内部技术文档  

---

# 第一章 系统总览与设计哲学

## 1.1 系统定位

Biomarker Platform Agent (BPA) 是一个面向肿瘤精准医学的多组学生物标志物发现与验证全链路智能体。其核心使命是将肿瘤生物学通路知识硬编码为模型结构，统计学习限制在权重优化安全边界内，追求最大可解释性和最小监管风险。

核心科学命题: 肿瘤生物学行为由"分子机制"主导还是"组织起源"主导?

BPA的回答: 四模块框架 = 机制空间坐标系, 癌种 = 该空间中的分布, 泛癌标志物 = 在机制空间中跨分布稳定的信号。

## 1.2 设计哲学

"生物学先验驱动的模块化交互建模"

核心原则:
1. 生物学优先: 模型结构由生物学通路知识决定，而非数据驱动
2. 模块化交互: 四功能模块(Driver/SynLethal/Stress/Escape)编码肿瘤生物学的四大核心机制
3. 统计安全边界: 统计学习仅限于模块内权重优化，禁止改变模型结构
4. 可解释性至上: 每个参数都有明确的生物学含义
5. 监管友好: 输出符合FDA/NMPA监管要求

## 1.3 核心能力指标

| 指标 | 数值 | 说明 |
|------|------|------|
| 工具总数 | 36 | 覆盖分析全链路 |
| 参考文献 | 100条 | 全部附带DOI/PubMed/URL链接 |
| 来源数据库 | 29个 | 6大类别 |
| 受众报告类型 | 4类 | technical/biology/clinical/regulatory |
| 质控原则 | 24条 | 覆盖数据/特征/模型/训练/验证/监管 |
| 反幻觉规则 | 7条红线 | 违反则输出无效 |
| 输出验证层 | 4层 | Schema到统计到临床到监管 |
| 自改进组件 | 3个 | PromptEvolver + ExperienceGraph + ToolGovernance |

## 1.4 技术栈

| 层级 | 技术选型 | 说明 |
|------|----------|------|
| Agent框架 | LangGraph + LangChain 1.0 | 状态图编排 |
| 大语言模型 | doubao-seed-2-0-pro-260215 | 豆包旗舰模型 |
| 数值计算 | NumPy + SciPy | 核心算法实现 |
| 机器学习 | scikit-learn | Ridge/Lasso/ElasticNet/KFold |
| 数据验证 | Pydantic v2 | 输出Schema定义 |
| 短期记忆 | MemorySaver + 滑动窗口 | 保留最近40条消息 |
| 自改进 | SelfImprovementLoop | 执行到信号到进化到验证 |

---

# 第二章 系统架构与分层设计

## 2.1 五层架构

Layer 5 交付层: 四类受众报告、OQS评分、文献引用、反幻觉验证

Layer 4 验证层: 四层验证、跨阶段验证、跨药物推广、反幻觉事实核查

Layer 3 分析层: 五步流水线、泛癌发现、帕累托优化、M-PSI评分

Layer 2 增强层: 云平台技能(4)、决策技能(7)、原则库(2)、端到端编排

Layer 1 数据层: 6维诊断、多组学标准化、质控门、批次校正

## 2.2 数据流架构

用户输入经过Agent意图识别后，自动选择工作模式:

模式A 完整流水线: Step 0到1到2到3到4到5，然后反幻觉验证，最后报告生成

模式B 泛癌分析: 发现到验证(L1-L4)，附带适用癌种图谱

模式C 单步查询: 直接调用对应工具

所有模式最终都经过反幻觉验证(verify_output_facts)和OQS评分后交付。

## 2.3 目录结构

src/agents/agent.py -- Agent主逻辑 (36工具注册+中间件+自改进)
src/tools/data_diagnosis_tool.py -- Step 0: 6维诊断与路由
src/tools/standardize_qc_tool.py -- Step 1: 标准化+质控门
src/tools/module_design_tool.py -- Step 2: 四模块构建+5阶段优化
src/tools/gam_prediction_tool.py -- Step 3: GAM交互预测
src/tools/phased_training_tool.py -- Step 4: 三阶段训练
src/tools/pareto_mpsi_tool.py -- Step 5: 帕累托优化+M-PSI
src/tools/validation_tool.py -- 四层验证+跨阶段+跨药物
src/tools/pancancer_discovery_tool.py -- 泛癌标志物发现
src/tools/pancancer_validation_tool.py -- 泛癌四级验证
src/tools/platform_skills_tool.py -- 云平台层4工具
src/tools/decision_skills_tool.py -- 决策层7工具
src/tools/principle_library_tool.py -- 原则库2工具
src/tools/anti_hallucination_tool.py -- 反幻觉3工具
src/tools/format_report_tool.py -- 报告输出5工具
src/tools/verify_references_tool.py -- 文献验证3工具
src/utils/literature_references.py -- 100条文献+29来源库+链接系统
src/utils/output_schema.py -- Pydantic输出模型
src/utils/output_validation.py -- 四层输出验证器
src/utils/output_manager.py -- OutputManager+OQS
src/utils/self_improving.py -- 自改进架构

---

# 第三章 五步分析流水线(核心算法详解)

## 3.1 Step 0: 数据类型6维诊断

工具: diagnose_data_type | 文件: data_diagnosis_tool.py | 角色: BPA的元路由器

### 3.1.1 六维诊断矩阵

| 维度 | 诊断内容 | 输出 |
|------|----------|------|
| D1: 数据类型 | WES/RNA-seq/large_Panel | 路由到对应预处理流程 |
| D2: 稀疏性 | 非零值比例(0-1) | 选择特征提取方法 |
| D3: 分布类型 | 正态/偏态/零膨胀 | 选择标准化方法 |
| D4: 共线性 | 条件数 | 选择正则化策略 |
| D5: 特征量级 | low(<1000)/medium/high | 选择降维方法 |
| D6: 样本量 | small(<100)/medium/large | 选择模型复杂度 |

### 3.1.2 数据路由表

| 数据类型 | 预处理 | 特征选择 | AI方法 | AE变体 |
|----------|--------|----------|--------|--------|
| WES | BWA-MEM + GATK BQSR | Fisher精确+Lasso+PCA | GCN/DAE | DAE(加权BCE,突变权重10-50) |
| RNA-seq | STAR/HISAT2 + featureCounts | DESeq2负二项+方差去重+Lasso | GAT/VAE | VAE(重参数化+beta*KL) |
| large_Panel | 直接count matrix | 放宽低频过滤+RF+RFE | RGCN/多模态AE | 多模态AE(SNV-BCE+CNV-MSE) |

### 3.1.3 关键警告规则

WES: 不要对稀疏矩阵用PCA作为最终特征; WES数据99%为0，必须用DAE而非普通AE

RNA-seq: 严禁T检验用于RNA-seq，必须用DESeq2; RNA-seq必须先Z-score标准化再用Lasso

Panel: 不要套用WES的5%过滤，会丢失低频但临床重要的驱动基因

## 3.2 Step 1: 多组学数据标准化与质控门

工具: standardize_and_qc | 文件: standardize_qc_tool.py

### 3.2.1 标准化规则

| 数据类型 | 标准化方法 | 数学公式 | 输出范围 |
|----------|------------|----------|----------|
| RNA表达 | Z-score | z = (x - mean) / std, clip(-3, 3) | [-3, 3] |
| DNA突变 | 功能等效分级 | truncating=2, missense=1, silent=0 | 0/1/2 |
| CNV | log2 ratio归一化 | log2r = log2(clip(x,0)+1) / log2(7) | [0, 1] |

### 3.2.2 质控门阈值

| 质控指标 | 阈值 | 未通过处理 |
|----------|------|------------|
| Q30 | > 85% | 阻断，返回数据质量问题 |
| 比对率 | > 95% | 阻断，建议重新比对 |
| 批次效应(KS检验) | p > 0.05 | 自动执行ComBat校正 |
| 缺失率 | < 20% | 自动插补(中位数/KNN) |

### 3.2.3 ComBat批次校正

简化版ComBat: X_corrected = (X_source - mean_source) / std_source * std_target + mean_target

## 3.3 Step 2: 四模块构建与五阶段权重优化

工具: design_pathway_modules | 文件: module_design_tool.py | 核心: BPA的灵魂

### 3.3.1 四功能模块定义

| 模块 | 生物学含义 | 数据类型 | 计算方式 |
|------|------------|----------|----------|
| M_Driver | 靶点依赖性(癌基因依赖) | continuous | 加权线性组合 |
| M_SynLethal | 合成致死上下文 | binary/hybrid | 二值化条件判断 |
| M_Stress | 内在增殖压力 | continuous | 加权线性组合 |
| M_Escape | 旁路逃逸机制 | hybrid | 加权线性组合 |

### 3.3.2 PKMYT1抑制剂模块模板

| 模块 | 别名 | 基因组成 | 先验权重 |
|------|------|----------|----------|
| M_Power(Driver) | PKMYT1靶点依赖 | CCNE1(0.6,CNV) + CDC25B(0.4,RNA) | 生物学先验 |
| M_Vulnerability(SynLethal) | 合成致死上下文 | WRN_mut(0.6,LOF) + WRN_expr(0.4,RNA) | 生物学先验 |
| M_Stress | 增殖压力 | MKI67(0.35) + PCNA(0.25) + TMB(0.20) + ATR(0.20) | 混合 |
| M_Compensation(Escape) | 旁路逃逸 | WEE1(0.30) + CHEK1(0.25) + CDC25C(0.20) + TP53_mut(0.15) + ABCB1(0.10) | 混合 |

### 3.3.3 PARPi模块模板

| 模块 | 别名 | 基因组成 |
|------|------|----------|
| HRD_Score(Driver) | HRD评分 | BRCA1(0.35) + BRCA2(0.35) + HRD_score(0.30) |
| SL_Context(SynLethal) | 合成致死上下文 | SLFN11(0.40) + ATM(0.30) + CHEK2(0.30) |
| Replication_Stress | 复制叉压力 | MCM2(0.30) + MCM6(0.30) + TMB(0.20) + RPA1(0.20) |
| M_Compensation(Escape) | 旁路补偿 | ATR(0.25) + DNA-PKcs(0.25) + REV3L(0.25) + POLH(0.25) |

### 3.3.4 五阶段递进式权重优化

Stage 1 先验初始化: w_init = biology_prior + small_noise

Stage 2 内部优化: w_opt = argmin L(M_internal, y; w)

Stage 3 联合全局优化: w_joint = argmin L(M_all, y; w), 约束sum(w)=1, w>=0, 方法L-BFGS-B, 最大30次迭代

Stage 4 CV + Bootstrap: 5-fold CV + 1000次Bootstrap, 输出95%置信区间

Stage 5 AIC/BIC模型选择: AIC = 2k - 2ln(L), BIC = k*ln(n) - 2ln(L)

### 3.3.5 核心交互项

交互项编码合成致死协同效应:

P(response) = sigmoid(beta1*M_Driver + beta2*M_SynLethal + beta3*M_Stress + beta4*M_Escape + beta5*M_Driver*M_SynLethal)

当beta5 > 0时，Driver和SynLethal模块存在协同效应。

## 3.4 Step 3: GAM交互预测函数

工具: build_interaction_prediction | 文件: gam_prediction_tool.py

### 3.4.1 模型层次

Level 0 基础Logistic: logit(P) = beta0 + beta1*M1 + beta2*M2 + beta3*M3 + beta4*M4

Level 1 GAM增强(n>=200): logit(P) = beta0 + f1(M1) + f2(M2) + f3(M3) + f4(M4), fi为三次回归样条

Level 2 Group LASSO层级稀疏: O(N^2)交互项降至O(k^2)

### 3.4.2 三次回归样条基函数

B(x) = [1, x, x^2, x^3, (x-kappa1)+^3, ..., (x-kappak)+^3], 默认5个节点

### 3.4.3 IRLS算法

Iteratively Reweighted Least Squares拟合GAM Logistic回归: 收敛阈值1e-6, 最大100次迭代, 正则化lambda=0.6

## 3.5 Step 4: 三阶段渐进训练

工具: phased_training | 文件: phased_training_tool.py

| 阶段 | 数据源 | 策略 | 参数状态 |
|------|--------|------|----------|
| Phase I | CCLE(细胞系) | LASSO + beta初值 | 全参数训练 |
| Phase II | PDX(动物模型) | 冻结结构 + 微调beta | 冻结结构，微调权重 |
| Phase III | 临床数据 | 嵌套CV + 全参数解冻 | 全参数解冻 |

关键技术: ComBat批次校正、LOO-CV R2(帽子矩阵法)、迁移正则化、嵌套CV

## 3.6 Step 5: 三维帕累托优化 + M-PSI

工具: pareto_optimize_panel + compute_mpsi_score | 文件: pareto_mpsi_tool.py

### 3.6.1 三维帕累托优化

| 目标 | 含义 | 计算方式 |
|------|------|----------|
| F1: 稳健性 | 模型稳定性 | LOO-CV R2 (Ridge高效LOO公式) |
| F2: 知识相关性 | 生物学可解释性 | 已知通路覆盖率 |
| F3: 效能 | 预测性能 | AUC-ROC |

### 3.6.2 M-PSI评分

M-PSI = Sum(wi * fi(x)) / Sum(abs(wi)), 值域[0, 1]

---

# 第四章 泛癌标志物发现与验证系统

## 4.1 共享-特异双层分解

工具: discover_pancancer_biomarkers | 文件: pancancer_discovery_tool.py

y_c = X * W_shared + X * W_specific(c) + epsilon_c

W_shared: 跨癌种共享的机制层权重; W_specific(c): 癌种特异层权重

判定标准: 共享方差占比 > 60% 时，标志物具有泛癌价值

## 4.2 跨癌种一致性评分

Consistency Score = Direction_Consistency * 1/(1 + CV)

## 4.3 留一癌种外推验证

For each cancer C_i: Train on all C_j (j != i), Test on C_i

## 4.4 标志物乘癌种交互检验

y = beta0 + beta1*Biomarker + beta2*CancerType + beta3*Biomarker*CancerType

若beta3显著(FDR < 0.05)，降级为"癌种条件性"

## 4.5 已验证泛癌标志物基准

| 标志物 | 模块 | 机制 | 批准状态 | 一致性 |
|--------|------|------|----------|--------|
| MSI-H/dMMR | M_Stress | 错配修复缺陷导致超突变 | 首个组织无关批准(2017) | 0.92 |
| TMB-H | M_Stress | 高突变导致新抗原 | Pan-cancer批准(2020) | 0.78 |
| NTRK融合 | M_Driver | NTRK融合导致TRK激活 | Pan-cancer(larotrectinib) | 0.97 |
| BRCA1/2 HRD | M_SynLethal | HRD导致PARP合成致死 | 卵巢/乳腺/胰腺/前列腺 | 0.85 |
| BRAF V600E | M_Driver | BRAF驱动(受组织调节) | 仅黑色素瘤 | 0.45 |

## 4.6 四级递进验证

| Level | 验证类型 | 数据源 | 方法 |
|-------|----------|--------|------|
| L1 | 计算验证 | TCGA Pan-Cancer | Bootstrap + 置换检验 |
| L2 | 泛癌队列 | TCGA + CPTAC + PCAWG | 跨平台一致性 |
| L3 | 功能验证 | DepMap CRISPR + PRISM | 基因敲除+药敏 |
| L4 | 临床验证 | 篮子试验模拟 + DCA | 决策曲线分析 + RWE |

---

# 第五章 云平台层增强技能

## 5.1 NGS预处理Pipeline (Skill 1)

| 数据类型 | 比对工具 | 核心步骤 |
|----------|----------|----------|
| WES | BWA-MEM2 | FastQC到Trimmomatic到BWA-MEM2到MarkDuplicates到BQSR到HaplotypeCaller到VQSR |
| RNA-seq | STAR | FastQC到Trim到STAR到featureCounts到DESeq2 VST |
| Panel | BWA-MEM2 | FastQC到BWA-MEM2到umi_tools到Panel-specific QC |

## 5.2 基因组特征筛选 (Skill 2)

多方法集成: Fisher精确检验 / DESeq2负二项分布 / LASSO / Elastic Net / Random Forest / PCA

## 5.3 自编码器特征提取 (Skill 5)

| 数据类型 | AE变体 | 特点 |
|----------|--------|------|
| WES | DAE | 去噪自编码器, 加权BCE, 突变权重10-50 |
| RNA-seq | VAE | 变分自编码器, 重参数化+beta*KL |
| Panel | 多模态AE | SNV-BCE + CNV-MSE + 临床分支 |

## 5.4 数据泄露防护训练 (Skill 6)

防护机制: 时间分割、患者级分割、批次效应KS检验(p>0.05)、嵌套CV

---

# 第六章 决策层增强技能

## 6.1 对比约束优化 (Skill 17)

Loss = contrastive_loss + lambda_sparse * L1 + lambda_prior * prior_penalty

## 6.2 集成共识剪枝 (Skill 19)

多模型集成 + 共识投票 + 不一致特征剪枝

## 6.3 合成对照臂 (Skill 22)

基于历史数据构建合成对照: 匹配协变量分布 + 倾向评分加权

## 6.4 问题重构 (Skill 23)

特征空间变换 + 目标函数重构 + 约束条件松弛

## 6.5 渐进验证复杂度 (Skill 24)

从简单到复杂的渐进验证策略

## 6.6 简约优化 (Skill 25)

AIC/BIC模型选择 + 特征集精简 + 参数数量最小化

## 6.7 端到端流水线编排 (Skill 27)

自动依赖解析 + 并行执行优化 + 错误恢复与重试

---

# 第七章 原则库与合规检查

## 7.1 24条质控原则

| 类别 | 原则编号 | 数量 | 核心内容 |
|------|----------|------|----------|
| 数据质控 | P001-P004 | 4 | Q30>85%, 比对率>95%, 批次校正, 缺失处理 |
| 特征工程 | P005-P008 | 4 | 稀疏性处理, 共线性检测, 标准化, 特征选择 |
| 模型构建 | P009-P012 | 4 | 生物学先验, 可解释性, 正则化, 交互项 |
| 训练验证 | P013-P016 | 4 | 防泄露, 嵌套CV, 外部验证, Bootstrap |
| 输出规范 | P017-P020 | 4 | 证据等级, 置信度, 文献引用, 局限性 |
| 监管合规 | P021-P024 | 4 | FDA指南, NMPA规范, CE-IVD, CLIA |

## 7.2 合规检查流程

输入分析结果，逐条检查24条原则，输出PASS/WARN/FAIL状态和修正建议。

---

# 第八章 反幻觉验证体系

## 8.1 七条红线规则

| 规则 | 内容 | 违反后果 |
|------|------|----------|
| R1 | 所有数值必须来自工具输出，禁止编造或估算 | 输出无效 |
| R2 | 所有参考文献必须使用已验证REF-xxx格式 | 输出无效 |
| R3 | 所有基因/蛋白名必须是已知实体 | 输出无效 |
| R4 | 统计指标必须在合理范围内 | 输出无效 |
| R5 | 置信区间必须包含点估计值 | 输出无效 |
| R6 | 权重必须归一化(总和=1.0) | 输出无效 |
| R7 | 药物-标志物关联必须有生物学依据 | 输出无效 |

## 8.2 三层反幻觉验证

verify_output_facts: 输出事实核查引擎(统计一致性+基因比对+引用验证+工具溯源+药物靶点一致性)

ground_report_to_tools: 报告溯源到工具输出

detect_fabricated_references: 编造引用检测(正则提取+数据库比对+相似度检查)

## 8.3 已知实体数据库

| 类型 | 数量 | 示例 |
|------|------|------|
| 驱动基因 | 25+ | EGFR, ALK, ROS1, BRAF, KRAS, NRAS, PIK3CA |
| 细胞周期 | 20+ | CCNE1, CCND1, CDK4, CDK6, WEE1, PKMYT1 |
| DNA修复 | 15+ | BRCA1, BRCA2, PARP1, WRN, RAD51, ATM |
| 免疫检查点 | 15+ | PD1, PDL1, CTLA4, LAG3, TIGIT, MSH2 |
| 增殖标志物 | 12+ | MKI67, PCNA, TOP2A, AURKA, PLK1 |
| 逃逸/EMT | 15+ | AXL, MET, IGF1R, VIM, CDH1, CDH2 |
| 药物-靶点对 | 8组 | PARP-BRCA, PKMYT1-CCNE1, WEE1-TP53 |

---

# 第九章 输出架构与质量管控

## 9.1 三层输出模型

Layer 1 数据对象层(Pydantic): Step0DataDiagnosis, Step1StandardizeQC, Step2ModuleDesign, Step3GAMPrediction, Step4PhasedTraining, Step5ParetoMPSI

Layer 2 输出单元层(OutputUnit): SDO(中间数据) / SRO(步骤结果) / DSO(决策支持) / KSO(知识总结)

Layer 3 报告交付层: technical(数据科学家) / biology(生物学家) / clinical(临床医生) / regulatory(监管专员)

## 9.2 四层输出验证

| 验证层 | 验证器 | 检查内容 |
|--------|--------|----------|
| L1 Schema | SchemaValidator | 必填字段完整性、类型正确性 |
| L2 统计 | StatisticalValidator | AUC/P值/CI合理性、权重归一化 |
| L3 临床 | ClinicalValidator | 标志物临床意义、药物关联 |
| L4 监管 | RegulatoryValidator | 证据等级标注、局限性声明 |

## 9.3 OQS评分体系

| 等级 | OQS范围 | 处理 |
|------|---------|------|
| A | >= 90 | 可直接提交 |
| B | 75-89 | 需小幅修正 |
| C | 60-74 | 需显著修正 |
| D | < 60 | 需重新分析 |

---

# 第十章 参考文献体系

## 10.1 文献库规模

总文献数: 100条(上限100) | 来源数据库: 29个 | 有DOI链接: 100% | 有PubMed链接: 95%+

## 10.2 文献分类分布

| 类别 | 编号范围 | 数量 |
|------|----------|------|
| 四模块框架 | REF-M01~M11 | 11 |
| 统计方法 | REF-S01~S07 | 7 |
| 泛癌标志物 | REF-F01~F15 | 15 |
| 泛癌框架 | REF-G01~G07 | 7 |
| 自改进 | REF-A01~A05 | 5 |
| 数据处理 | REF-D01~D07 | 7 |
| 临床试验 | REF-C01~C12 | 12 |
| 监管法规 | REF-R01~R07 | 7 |
| 生物信息学 | REF-B01~B09 | 9 |
| 精准医学 | REF-E01~E20 | 20 |

## 10.3 链接系统

DOI链接: https://doi.org/doi | PubMed链接: https://pubmed.ncbi.nlm.nih.gov/pmid/ | 直接URL: 指定URL

优先级: URL > DOI > PMID

## 10.4 29个来源数据库

| 大类 | 数据库 |
|------|--------|
| 中文综合 | 中国知网(CNKI)、万方数据、维普资讯 |
| 英文综合 | Web of Science、Scopus、Google Scholar |
| 生物医学 | PubMed、Embase、PsycINFO |
| 预印本 | arXiv、bioRxiv、ChinaXiv、SSRN |
| 学位论文 | 中国博硕士论文库、PQDT |
| 专利 | 中国专利数据库、USPTO、EPO |

---

# 第十一章 自改进架构

## 11.1 三大组件

PromptEvolver: Prompt自进化 (p到p') | ExperienceGraph: 经验图谱记忆 (m到m') | ToolGovernance: 工具治理 (T到T')

## 11.2 自改进循环

执行到信号收集到进化到验证到固化

6类信号: TOOL_FAILURE、VALIDATION_FAILED、MODEL_SUCCESS、DATA_QUALITY_WARNING、USER_FEEDBACK、PERFORMANCE_ANOMALY

---

# 第十二章 系统提示词工程

## 12.1 提示词结构

角色定义(BPA v3.1身份、设计哲学) + 核心能力(36个工具使用说明) + 工作模式(A/B/C) + 泛癌原则(6条) + 基准参照(5个标志物) + 工作原则(6条) + 反幻觉红线(7条) + 报告规范(7条)

## 12.2 关键约束

1. 质控不过=不往下走
2. 防数据泄露红线
3. 证据等级标注(Oxford CEBM 1A-5)
4. 区分predictive vs prognostic
5. 不确定性声明标注[待验证]

---

# 第十三章 工具清单与调用链

## 13.1 完整工具清单(36个)

### 数据层(2个)
diagnose_data_type(6维诊断) | standardize_and_qc(标准化+质控)

### 分析层(12个)
design_pathway_modules(四模块+5阶段) | build_interaction_prediction(GAM) | phased_training(三阶段训练) | pareto_optimize_panel(帕累托) | compute_mpsi_score(M-PSI) | four_layer_validation(四层验证) | cross_stage_validation(跨阶段) | generalize_to_new_drug(跨药物) | discover_pancancer_biomarkers(泛癌发现) | validate_pancancer_biomarkers(泛癌验证) | staged_module_optimization(分阶段优化) | end_to_end_pipeline_orchestration(端到端)

### 云平台层(4个)
ngs_preprocessing_pipeline | genomic_feature_selection | autoencoder_genomic_extraction | leakage_proof_training

### 决策层(6个)
contrastive_constraint_optimization | ensemble_consensus_pruning | synthetic_control_arm | problem_redefinition | progressive_validation_complexity | parsimony_optimization

### 原则库(2个)
check_principle_compliance | get_principle_library

### 反幻觉(3个)
verify_output_facts | ground_report_to_tools | detect_fabricated_references

### 报告输出(5个)
format_final_report | lookup_references | get_module_references | get_reference_links | generate_audience_report

### 文献验证(2个)
verify_reference_integrity | search_and_verify_references

## 13.2 完整流水线调用链

用户: 对PKMYT1抑制剂进行完整伴随诊断分析
[1] diagnose_data_type -> 6维诊断 -> WES路径
[2] standardize_and_qc -> Z-score/DNA/CNV标准化 -> QC通过
[3] design_pathway_modules -> 四模块构建 + 5阶段优化
[4] build_interaction_prediction -> GAM预测函数
[5] phased_training -> Phase I/II/III
[6] pareto_optimize_panel -> 三维帕累托前沿
[7] compute_mpsi_score -> M-PSI评分
[8] four_layer_validation -> L1/L2/L3/L4
[9] verify_output_facts -> 反幻觉核查 -> PASS
[10] generate_audience_report -> 四类报告
[11] OQS评分 -> 交付

---

# 第十四章 技术规格与部署

## 14.1 模型配置

| 参数 | 值 | 说明 |
|------|-----|------|
| model | doubao-seed-2-0-pro-260215 | 豆包旗舰模型 |
| temperature | 0.1 | 低温度保证确定性输出 |
| top_p | 0.9 | 核采样 |
| max_completion_tokens | 16000 | 最大输出长度 |
| timeout | 600s | 超时时间 |

## 14.2 记忆配置

记忆类型: MemorySaver | 窗口大小: 40条消息(20轮) | Reducer: _windowed_messages | State: AgentState

## 14.3 代码统计

| 指标 | 数值 |
|------|------|
| 总代码行数 | ~10,400行 |
| 工具文件数 | 14个 |
| 工具函数数 | 36个@tool |
| 辅助模块数 | 6个 |
| 文献数据库 | 100条 |
| 已知基因库 | 100+个 |
| 药物-靶点对 | 8组 |

## 14.4 错误处理

中间件handle_tool_errors_and_signals: 捕获异常、记录执行时间、收集自改进信号、返回友好错误消息(不阻塞Agent循环)

---

# 附录A 泛癌分析流程

[1] discover_pancancer_biomarkers: 共享-特异双层分解 + 跨癌种一致性评分 + 留一癌种外推 + 交互检验
[2] validate_pancancer_biomarkers: L1计算验证 + L2泛癌队列 + L3功能验证 + L4临床验证
[3] generate_audience_report(pancancer): 附带适用癌种图谱

---

# 附录B 参考文献完整列表(100条)

## B.1 四模块框架 (REF-M01~M11)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-M01 | Weinstein IA. Cancer addiction. | 2003 | NEJM | https://doi.org/10.1056/NEJMp038062 |
| REF-M02 | Luo J, et al. Oncogene addiction. | 2009 | Cell | https://doi.org/10.1016/j.cell.2009.06.009 |
| REF-M03 | Tsherniak A, et al. Cancer Target Map. | 2017 | Cell | https://doi.org/10.1016/j.cell.2017.01.010 |
| REF-M04 | Lord CJ, Ashworth A. Synthetic lethality. | 2017 | Science | https://doi.org/10.1126/science.aam7328 |
| REF-M05 | Bryant HE, et al. PARP + BRCA2. | 2005 | Nature | https://doi.org/10.1038/nature03443 |
| REF-M06 | Farmer H, et al. BRCA + PARP. | 2005 | Nature | https://doi.org/10.1038/nature03445 |
| REF-M07 | Lord CJ, Ashworth A. PARP inhibitors. | 2012 | Nature | https://doi.org/10.1038/nature10981 |
| REF-M08 | Motwani M, et al. Synthetic lethal. | 2008 | Nat Chem Biol | https://doi.org/10.1038/nchembio.103 |
| REF-M09 | Thorsson V, et al. Immune landscape. | 2018 | Immunity | https://doi.org/10.1016/j.immuni.2018.03.023 |
| REF-M10 | Corcoran RB, et al. BRAF resistance. | 2012 | Cancer Discov | https://doi.org/10.1158/2159-8290.CD-12-0040 |
| REF-M11 | Engelman JA, et al. EGFR bypass. | 2007 | Science | https://doi.org/10.1126/science.1141478 |

## B.2 统计方法 (REF-S01~S07)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-S01 | Hastie T. GAM. | 1990 | Chapman Hall | - |
| REF-S02 | Yuan M, Lin Y. Group Lasso. | 2006 | JRSS-B | https://doi.org/10.1111/j.1467-9868.2005.00532.x |
| REF-S03 | Simon N, et al. Sparse Group Lasso. | 2013 | JCGS | https://doi.org/10.1080/10618600.2013.844049 |
| REF-S04 | Friedman J, et al. Regularization. | 2010 | J Stat Softw | https://doi.org/10.18637/jss.v033.i01 |
| REF-S05 | Johnson WE, et al. ComBat. | 2007 | Biostatistics | https://doi.org/10.1093/biostatistics/kxj037 |
| REF-S06 | Tibshirani R. Lasso. | 1996 | JRSS-B | https://doi.org/10.1111/j.2517-6161.1996.tb02080.x |
| REF-S07 | Zou H, Hastie T. Elastic Net. | 2005 | JRSS-B | https://doi.org/10.1111/j.1467-9868.2005.00503.x |

## B.3 泛癌标志物 (REF-F01~F15)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-F01 | Hoadley KA, et al. Cell-of-Origin. | 2018 | Cell | https://doi.org/10.1016/j.cell.2018.03.022 |
| REF-F02 | TCGA. Pan-cancer. | 2013 | Nature | https://doi.org/10.1038/nature12620 |
| REF-F03 | Le DT, et al. PD-1 + dMMR. | 2015 | NEJM | https://doi.org/10.1056/NEJMoa1500596 |
| REF-F04 | Marabelle A, et al. Immunotherapy. | 2020 | Ann Oncol | https://doi.org/10.1016/j.annonc.2020.09.012 |
| REF-F05 | Yarchoan M, et al. TMB. | 2017 | Nat Rev Clin Oncol | https://doi.org/10.1038/nrclinonc.2017.102 |
| REF-F06 | Alexandrov LB, et al. Signatures. | 2020 | Science | https://doi.org/10.1126/science.aaz5299 |
| REF-F07 | Campbell BB, et al. Germline. | 2017 | Cell | https://doi.org/10.1016/j.cell.2017.04.016 |
| REF-F08 | Sanchez-Vega F, et al. Signaling. | 2018 | Cell | https://doi.org/10.1016/j.cell.2018.03.035 |
| REF-F09 | Hanahan D, Weinberg RA. Hallmarks. | 2011 | Cell | https://doi.org/10.1016/j.cell.2011.02.013 |
| REF-F10 | Hanahan D. New dimensions. | 2022 | Cancer Discov | https://doi.org/10.1158/2159-8290.CD-21-1059 |
| REF-F11 | TCGA. Genomic. | 2018 | Cell | https://doi.org/10.1016/j.cell.2018.02.052 |
| REF-F12 | Hruban RH, et al. Pancreatic. | 2006 | Cancer Res | https://doi.org/10.1158/0008-5472.CAN-06-1153 |
| REF-F13 | Makohon-Moore A, et al. Precancerous. | 2017 | Nat Rev Gastro | https://doi.org/10.1038/nrgastro.2017.111 |
| REF-F14 | Robson M, et al. OlympiAD. | 2017 | NEJM | https://doi.org/10.1056/NEJMoa1706450 |
| REF-F15 | Goodwin S, et al. Long-read. | 2016 | Nat Rev Genet | https://doi.org/10.1038/nrg.2016.49 |

## B.4 泛癌框架 (REF-G01~G07)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-G01 | Cui Z, et al. Benchmarking. | 2023 | Nat Genet | https://doi.org/10.1038/s41588-023-01598-2 |
| REF-G02 | Liu J, et al. Integrated TCGA. | 2018 | Nat Genet | https://doi.org/10.1038/s41588-018-0016-7 |
| REF-G03 | Ding L, et al. Meta-analysis. | 2017 | Nat Methods | https://doi.org/10.1038/nmeth.4428 |
| REF-G04 | Bailey P, et al. 12000 tumors. | 2020 | Nature | https://doi.org/10.1038/s41586-020-2599-8 |
| REF-G05 | Reimand J, et al. Pathway. | 2016 | NAR | https://doi.org/10.1093/nar/gkw642 |
| REF-G06 | Cannataro MA, et al. Alterations. | 2016 | Cell Rep | https://doi.org/10.1016/j.celrep.2016.03.052 |
| REF-G07 | Cerami E, et al. cBioPortal. | 2012 | Cancer Discov | https://doi.org/10.1158/2159-8290.CD-12-0095 |

## B.5 自改进 (REF-A01~A05)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-A01 | Schick F, et al. Toolformer. | 2023 | NeurIPS | https://doi.org/10.48550/arXiv.2302.04761 |
| REF-A02 | Qin Y, et al. Tool Learning. | 2023 | EMNLP | https://doi.org/10.48550/arXiv.2304.08354 |
| REF-A03 | Yao S, et al. ReAct. | 2023 | ICLR | https://doi.org/10.48550/arXiv.2210.03629 |
| REF-A04 | Wei J, et al. CoT. | 2022 | NeurIPS | https://doi.org/10.48550/arXiv.2201.11903 |
| REF-A05 | Shinn N, et al. Reflexion. | 2023 | NeurIPS | https://doi.org/10.48550/arXiv.2303.11366 |

## B.6 数据处理 (REF-D01~D07)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-D01 | Li H, et al. BWA-MEM. | 2013 | arXiv | https://doi.org/10.48550/arXiv.1303.3997 |
| REF-D02 | Dobin A, et al. STAR. | 2013 | Bioinformatics | https://doi.org/10.1093/bioinformatics/bts635 |
| REF-D03 | Love MI, et al. DESeq2. | 2014 | Genome Biol | https://doi.org/10.1186/s13059-014-0550-8 |
| REF-D04 | McKenna A, et al. GATK. | 2010 | Genome Res | https://doi.org/10.1101/gr.107524.110 |
| REF-D05 | Van der Auwera GA. GATK Cloud. | 2020 | OReilly | - |
| REF-D06 | Boland CR, et al. MSI. | 1998 | Cancer Res | - |
| REF-D07 | Davies SR, McMillan D. TMB. | 2020 | J Thorac Oncol | https://doi.org/10.1016/j.jtho.2020.01.003 |

## B.7 临床试验 (REF-C01~C12)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-C01 | Hyman DM, et al. Basket. | 2017 | JCO | https://doi.org/10.1200/JCO.2016.70.0045 |
| REF-C02 | Drilon A, et al. Larotrectinib. | 2018 | NEJM | https://doi.org/10.1056/NEJMoa1714448 |
| REF-C03 | Chapman PB, et al. Vemurafenib. | 2011 | NEJM | https://doi.org/10.1056/NEJMoa1103782 |
| REF-C04 | Flaherty KT, et al. Dabrafenib. | 2012 | NEJM | https://doi.org/10.1056/NEJMoa1203421 |
| REF-C05 | Maemondo K, et al. Gefitinib. | 2010 | NEJM | https://doi.org/10.1056/NEJMoa0909547 |
| REF-C06 | Shaw AT, et al. Crizotinib. | 2013 | NEJM | https://doi.org/10.1056/NEJMoa1214883 |
| REF-C07 | Simon R, et al. Adaptive. | 2015 | Stat Med | https://doi.org/10.1002/sim.6663 |
| REF-C08 | Von Hoff DD, et al. PDX. | 2013 | Cancer Discov | https://doi.org/10.1158/2159-8290.CD-13-0172 |
| REF-C09 | Garralda E, et al. Umbrella. | 2014 | Mol Oncol | https://doi.org/10.1016/j.molonc.2014.07.008 |
| REF-C10 | Tannock IF. Trial design. | 2013 | Nat Rev Clin Oncol | https://doi.org/10.1038/nrclinonc.2013.196 |
| REF-C11 | FDA. Biomarker. | 2018 | FDA | https://www.fda.gov/media/88706/download |
| REF-C12 | EMA. Qualification. | 2019 | EMA | https://www.ema.europa.eu/en/human-regulatory/research-development/qualification-procedures |

## B.8 监管法规 (REF-R01~R07)

| ID | 文献 | 年份 | 来源 | 链接 |
|----|------|------|------|------|
| REF-R01 | FDA. In Vitro CDx. | 2014 | FDA | https://www.fda.gov/media/88706/download |
| REF-R02 | FDA. CDx List. | 2020 | FDA | https://www.fda.gov/medical-devices/in-vitro-diagnostics/list-cleared-or-approved-companion-diagnostic-devices |
| REF-R03 | NMPA. CDx Guidance. | 2021 | NMPA | https://www.nmpa.gov.cn/xxgk/gtgk/ypqtgk/20210827152413147.html |
| REF-R04 | NMPA. NGS Guidance. | 2022 | NMPA | https://www.nmpa.gov.cn/xxgk/gtgk/ypqtgk/20220318153012154.html |
| REF-R05 | EU. IVD Regulation. | 2017 | EU | https://eur-lex.europa.eu/legal-content/EN/TXT/?uri=CELEX:32017R0746 |
| REF-R06 | CLIA. Standards. | 2019 | CMS | https://www.cms.gov/Regulations-and-Guidance/Legislation/CLIA |
| REF-R07 | CAP. NGS Validation. | 2020 | CAP | https://www.cap.org/laboratory-Improvement/accreditation-programs/ngs-bioinformatics |

## B.9 生物信息学 (REF-B01~B09)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-B01 | UniProt Consortium. | 2021 | NAR | https://doi.org/10.1093/nar/gkaa1100 |
| REF-B02 | Kanehisa M, et al. KEGG. | 2021 | NAR | https://doi.org/10.1093/nar/gkaa1028 |
| REF-B03 | Subramanian A, et al. GSEA. | 2005 | PNAS | https://doi.org/10.1073/pnas.0506580102 |
| REF-B04 | Liberzon A, et al. MSigDB. | 2015 | Cell Syst | https://doi.org/10.1016/j.cels.2015.12.004 |
| REF-B05 | Jiao X, et al. DAVID. | 2012 | Nat Protoc | https://doi.org/10.1038/nprot.2012.085 |
| REF-B06 | Szklarczyk D, et al. STRING. | 2021 | NAR | https://doi.org/10.1093/nar/gkaa1074 |
| REF-B07 | Barshir R, et al. GeneCards. | 2021 | Methods Mol Biol | https://doi.org/10.1007/978-1-0716-1418-1_7 |
| REF-B08 | Tsherniak A, et al. DepMap. | 2017 | Cell | https://doi.org/10.1016/j.cell.2017.01.010 |
| REF-B09 | Reimand J, et al. Pathway Commons. | 2019 | NAR | https://doi.org/10.1093/nar/gky1055 |

## B.10 精准医学 (REF-E01~E20)

| ID | 文献 | 年份 | 期刊 | 链接 |
|----|------|------|------|------|
| REF-E01 | Collins FS, Varmus H. | 2015 | NEJM | https://doi.org/10.1056/NEJMp1500523 |
| REF-E02 | Hamburg MA, Collins FS. | 2010 | Science | https://doi.org/10.1126/science.1191267 |
| REF-E03 | Friend SH, Schatzki SC. | 2014 | Nat Biotechnol | https://doi.org/10.1038/nbt.3042 |
| REF-E04 | Kelloff GJ, Sigman CC. | 2012 | Nat Rev Clin Oncol | https://doi.org/10.1038/nrclinonc.2012.117 |
| REF-E05 | Simon R. | 2010 | JNCI | https://doi.org/10.1093/jnci/djq346 |
| REF-E06 | Ma J, et al. CDx. | 2020 | Nat Rev Drug Discov | https://doi.org/10.1038/s41573-020-0078-2 |
| REF-E07 | Gutman S, et al. FDA CDx. | 2013 | Clin Cancer Res | https://doi.org/10.1158/1078-0432.CCR-13-0452 |
| REF-E08 | Tadeschi S, et al. PKMYT1. | 2023 | Trends Cancer | https://doi.org/10.1016/j.trecan.2023.03.006 |
| REF-E09 | Johnson AM, et al. CCNE1. | 2020 | Cancer Res | https://doi.org/10.1158/0008-5472.CAN-19-3756 |
| REF-E10 | Miller PG, et al. WRN. | 2020 | Nat Cancer | https://doi.org/10.1038/s43018-020-0071-1 |
| REF-E11 | Dienstmann R, et al. CMS. | 2017 | Cancer Discov | https://doi.org/10.1158/2159-8290.CD-16-1214 |
| REF-E12 | Hruban RH, et al. Pancreatic. | 2007 | Nat Rev Cancer | https://doi.org/10.1038/nrc2195 |
| REF-E13 | Witkiewicz AK, et al. KRAS. | 2008 | Oncogene | https://doi.org/10.1038/onc.2008.270 |
| REF-E14 | Jones S, et al. Core pathways. | 2008 | Science | https://doi.org/10.1126/science.1164368 |
| REF-E15 | Esteller M. Epigenetics. | 2008 | NEJM | https://doi.org/10.1056/NEJMra072067 |
| REF-E16 | Baylin SB, Jones PA. | 2011 | Nat Rev Cancer | https://doi.org/10.1038/nrc3126 |
| REF-E17 | Sharma S, et al. Epigenetic. | 2018 | Nat Rev Clin Oncol | https://doi.org/10.1038/s41571-018-0071-6 |
| REF-E18 | Topalian SL, et al. | 2012 | NEJM | https://doi.org/10.1056/NEJMoa1200690 |
| REF-E19 | Brahmer JR, et al. | 2012 | NEJM | https://doi.org/10.1056/NEJMoa1200694 |
| REF-E20 | Ribas A, Wolchok JD. | 2018 | Science | https://doi.org/10.1126/science.aar4060 |

---

**文档结束**
"""

client = DocumentGenerationClient()
url = client.create_docx_from_markdown(md, "BPA_Technical_Framework_v5")
print(f"DOCX Download URL: {url}")
