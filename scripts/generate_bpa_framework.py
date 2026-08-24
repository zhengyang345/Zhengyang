#!/usr/bin/env python3
"""Generate BPA Technical Framework DOCX document."""
import sys
sys.path.insert(0, '/workspace/projects/src')

from coze_coding_dev_sdk import DocumentGenerationClient, DOCXConfig

config = DOCXConfig(font_name="Noto Sans CJK SC", font_size=11)
client = DocumentGenerationClient(docx_config=config)

markdown_content = r"""
# BPA 技术框架详细设计文档

**Biomarker Platform Agent (BPA) — 多组学生物标志物发现全链路智能体**

**版本**: v4.0 | **日期**: 2025年 | **状态**: 生产就绪

---

# 第一章 系统总览

## 1.1 系统定位

BPA 是一个面向肿瘤精准医学的多组学生物标志物发现全链路智能体，采用 LangGraph 框架构建，集成了从原始数据处理到临床报告输出的完整分析流水线。系统以"机制驱动 + 数据驱动"双引擎为核心，通过四模块抽象（M_Driver / M_SynLethal / M_Stress / M_Escape）实现肿瘤生物学机制的系统化建模。

## 1.2 核心能力指标

| 维度 | 指标 |
|------|------|
| 工具总数 | 36 个 |
| 工具层分类 | 云平台层(4) + 决策层(6) + 原则库(2) + 分析层(14) + 验证层(5) + 输出层(5) |
| 参考文献 | 100 条（全部附带DOI/PubMed/FDA链接） |
| 来源数据库 | 29 个（6大类） |
| 输出受众类型 | 4 类（技术/生物学/临床/监管） |
| 原则库条目 | 24 条（p001-p024，6大类） |
| 反幻觉机制 | 3 层验证（事实核查 + 引用验证 + 工具溯源） |
| 代码规模 | 14 个工具文件 + 6 个工具模块 + ~10,000 行代码 |

## 1.3 技术栈

| 组件 | 技术选型 |
|------|----------|
| Agent 框架 | LangGraph (create_agent) |
| 模型 | doubao-seed-2-0-pro-260215 |
| 短期记忆 | 滑动窗口 (MAX_MESSAGES=40) |
| Checkpointer | MemorySaver |
| 数据模型 | Pydantic v2 |
| 文档生成 | coze-coding-dev-sdk (DOCX/PDF/XLSX) |
| 依赖管理 | uv |

---

# 第二章 系统架构

## 2.1 整体架构图

```
┌─────────────────────────────────────────────────────────────────┐
│                     BPA Agent (LangGraph)                        │
│  ┌──────────────────────────────────────────────────────────┐   │
│  │              System Prompt + Anti-Hallucination           │   │
│  │         (7条红线规则 + 24条原则库约束)                      │   │
│  └──────────────────────────────────────────────────────────┘   │
│                                                                  │
│  ┌─────────────┐  ┌─────────────┐  ┌─────────────────────┐     │
│  │  云平台层    │  │  决策层      │  │  原则库              │     │
│  │  (4 tools)  │  │  (6 tools)  │  │  (2 tools, 24条)    │     │
│  └──────┬──────┘  └──────┬──────┘  └──────────┬──────────┘     │
│         │                │                     │                 │
│  ┌──────┴────────────────┴─────────────────────┴──────────┐     │
│  │                   分析流水线层 (14 tools)                 │     │
│  │  数据类型诊断 → 标准化质控 → 四模块构建 → GAM交互 → 帕累托  │     │
│  └──────────────────────────┬──────────────────────────────┘     │
│                              │                                    │
│  ┌──────────────────────────┴──────────────────────────────┐     │
│  │                   验证层 (5 tools)                        │     │
│  │  四级递进验证 + 泛癌发现 + 反幻觉验证(3) + 文献验证(3)     │     │
│  └──────────────────────────┬──────────────────────────────┘     │
│                              │                                    │
│  ┌──────────────────────────┴──────────────────────────────┐     │
│  │                   输出层 (5 tools)                        │     │
│  │  摘要报告 + 完整报告 + 受众报告(4类) + 文献查询(2)         │     │
│  └─────────────────────────────────────────────────────────┘     │
└─────────────────────────────────────────────────────────────────┘
```

## 2.2 数据流架构

```
原始数据 → Step1诊断 → Step2标准化/质控 → Step3四模块构建
    → Step4 GAM交互预测 → Step5帕累托优化+M-PSI
    → 验证层(四级验证+泛癌验证+反幻觉) → 输出层(四类受众报告)
```

## 2.3 目录结构

```
/workspace/projects/
├── config/
│   └── agent_llm_config.json          # 模型配置 + System Prompt + 工具列表
├── src/
│   ├── agents/
│   │   └── agent.py                    # Agent主逻辑 (build_agent, 36工具注册)
│   ├── tools/
│   │   ├── platform_skills_tool.py     # 云平台层: 4个工具
│   │   ├── decision_skills_tool.py     # 决策层: 6个工具
│   │   ├── principle_library_tool.py   # 原则库: 2个工具
│   │   ├── data_type_diagnosis_tool.py # Step1: 数据类型诊断
│   │   ├── standardization_qc_tool.py  # Step2: 标准化与质控
│   │   ├── module_construction_tool.py # Step3: 四模块构建
│   │   ├── gam_interaction_tool.py     # Step4: GAM交互预测
│   │   ├── pareto_mpsi_tool.py        # Step5: 帕累托优化+M-PSI
│   │   ├── module_design_tool.py       # 四模块设计+五阶段权重优化
│   │   ├── pancancer_discovery_tool.py # 泛癌标志物发现
│   │   ├── pancancer_validation_tool.py# 泛癌标志物验证
│   │   ├── four_level_validation_tool.py# 四级递进验证
│   │   ├── format_report_tool.py       # 报告生成: 5个工具
│   │   ├── verify_references_tool.py   # 文献验证: 3个工具
│   │   └── anti_hallucination_tool.py  # 反幻觉: 3个工具
│   ├── utils/
│   │   ├── literature_references.py    # 100条文献 + 29来源库 + 链接系统
│   │   ├── output_schema.py            # Pydantic输出数据模型
│   │   ├── output_validation.py        # 四层输出验证器
│   │   └── output_manager.py           # OutputManager + OQS评分
│   ├── storage/
│   │   └── memory/memory_saver.py      # 短期记忆实现
│   └── main.py                         # 运行入口
└── assets/                             # 资源目录
```

---

# 第三章 工具清单详细设计

## 3.1 云平台层工具 (Platform Skills) — 4个

### 3.1.1 ngs_preprocessing_pipeline

| 属性 | 值 |
|------|-----|
| 功能 | NGS数据预处理流水线 |
| 输入 | 原始测序数据(FASTQ/BAM/VCF)、数据类型、质控参数 |
| 输出 | 质控后的标准化数据对象 |
| 核心逻辑 | 接头去除 → 质量过滤 → 比对 → 变异 calling → 注释 |
| 调用时机 | 用户提供原始测序数据时首先调用 |

### 3.1.2 genomic_feature_selection

| 属性 | 值 |
|------|-----|
| 功能 | 基因组特征选择 |
| 输入 | 标准化数据、特征选择方法(LASSO/ElasticNet/Boruta)、top_k |
| 输出 | 筛选后的特征列表及重要性排序 |
| 核心逻辑 | 支持LASSO、ElasticNet、Boruta三种特征选择方法，自动交叉验证 |
| 调用时机 | Step2标准化完成后，进入模块构建前 |

### 3.1.3 autoencoder_genomic_extraction

| 属性 | 值 |
|------|-----|
| 功能 | 自编码器基因组特征提取 |
| 输入 | 特征矩阵、隐空间维度(latent_dim)、训练轮数(epochs) |
| 输出 | 隐空间特征表示、重构误差、训练历史 |
| 核心逻辑 | 基于PyTorch的变分自编码器(VAE)，支持dropout防泄漏 |
| 调用时机 | 需要降维或提取非线性特征时 |

### 3.1.4 leakage_proof_training

| 属性 | 值 |
|------|-----|
| 功能 | 防数据泄漏训练框架 |
| 输入 | 训练数据、验证策略(k_fold/hold_out/loo)、泄漏检测级别 |
| 输出 | 训练结果、泄漏检测报告、验证指标 |
| 核心逻辑 | 严格的数据分割 + 泄漏检测(时间/空间/信息泄漏) + 交叉验证 |
| 调用时机 | 所有模型训练场景，确保结果可靠性 |

## 3.2 决策层工具 (Decision Skills) — 6个

### 3.2.1 contrastive_constraint_optimization

| 属性 | 值 |
|------|-----|
| 功能 | 对比约束优化 |
| 输入 | 优化目标、约束条件集、对比基线 |
| 输出 | 最优参数配置、约束满足度、对比分析 |
| 核心逻辑 | 在约束空间内进行对比搜索，找到帕累托最优解 |

### 3.2.2 ensemble_consensus_pruning

| 属性 | 值 |
|------|-----|
| 功能 | 集成共识剪枝 |
| 输入 | 多模型预测结果、共识阈值、剪枝策略 |
| 输出 | 共识预测、模型权重、剪枝后模型集 |
| 核心逻辑 | 多模型投票/加权平均，移除离群模型，提升鲁棒性 |

### 3.2.3 synthetic_control_arm

| 属性 | 值 |
|------|-----|
| 功能 | 合成对照臂构建 |
| 输入 | 治疗组数据、对照来源(历史/公开数据库)、匹配方法 |
| 输出 | 合成对照组、匹配质量评估、效应量估计 |
| 核心逻辑 | 倾向性评分匹配 + 逆概率加权，构建虚拟对照组 |

### 3.2.4 problem_redefinition

| 属性 | 值 |
|------|-----|
| 功能 | 问题重定义 |
| 输入 | 当前问题定义、性能瓶颈、可用替代方案 |
| 输出 | 重定义后的问题、替代策略、预期改善 |
| 核心逻辑 | 当当前方案遇到瓶颈时，自动分析问题并建议替代方案 |

### 3.2.5 progressive_validation_complexity

| 属性 | 值 |
|------|-----|
| 功能 | 渐进验证复杂度 |
| 输入 | 验证目标、数据规模、验证级别(internal/cross/external) |
| 输出 | 验证方案、复杂度评估、资源需求 |
| 核心逻辑 | 根据数据量和任务复杂度自动选择验证策略 |

### 3.2.6 parsimony_optimization

| 属性 | 值 |
|------|-----|
| 功能 | 简约性优化 |
| 输入 | 当前模型/标志物组合、简约性目标(特征数/AIC/BIC) |
| 输出 | 简约化后的模型、性能对比、推荐方案 |
| 核心逻辑 | 在保证性能的前提下最小化模型复杂度 |

## 3.3 原则库工具 (Principle Library) — 2个

### 3.3.1 check_principle_compliance

| 属性 | 值 |
|------|-----|
| 功能 | 原则合规性检查 |
| 输入 | 当前分析步骤、参数配置、原则ID列表 |
| 输出 | 合规状态、违反原则列表、修正建议 |
| 原则覆盖 | p001-p024，6大类（数据/特征/模型/训练/验证/输出/监管） |

### 3.3.2 get_principle_library

| 属性 | 值 |
|------|-----|
| 功能 | 获取原则库 |
| 输入 | 类别筛选(可选) |
| 输出 | 24条原则的完整定义、适用范围、检查方法 |

**原则库分类**:

| 类别 | 原则ID | 数量 | 核心内容 |
|------|--------|------|----------|
| 数据质控 | p001-p004 | 4 | 样本完整性、批次效应、缺失值处理、异常值检测 |
| 特征工程 | p005-p008 | 4 | 特征选择方法、多重检验校正、特征稳定性、共线性 |
| 模型构建 | p009-p012 | 4 | 模型复杂度、正则化、交互项、非线性关系 |
| 训练验证 | p013-p016 | 4 | 数据分割、交叉验证、泄漏检测、超参数优化 |
| 输出验证 | p017-p020 | 4 | 统计显著性、临床意义、可重复性、不确定性量化 |
| 监管合规 | p021-p024 | 4 | FDA/NMPA指南、IVD标准、伴随诊断规范、数据完整性 |

## 3.4 分析流水线工具 — 14个

### 3.4.1 diagnose_data_type (Step 1)

| 属性 | 值 |
|------|-----|
| 功能 | 数据类型智能诊断 |
| 输入 | 原始数据路径/内容、数据类型提示 |
| 输出 | 数据类型(RNA-seq/WES/WGS/甲基化/蛋白组/多组学)、质控建议、预处理方案 |
| 核心逻辑 | 自动识别数据格式、评估数据质量、推荐预处理策略 |

### 3.4.2 standardize_and_qc (Step 2)

| 属性 | 值 |
|------|-----|
| 功能 | 数据标准化与质量控制 |
| 输入 | 诊断后的数据、标准化方法(TMM/DESeq2/quantile)、质控阈值 |
| 输出 | 标准化数据、质控报告(PCA/箱线图/热图)、批次效应检测结果 |
| 核心逻辑 | 支持多种标准化方法，自动检测批次效应并提供校正方案 |

### 3.4.3 construct_four_modules (Step 3)

| 属性 | 值 |
|------|-----|
| 功能 | 四模块构建 |
| 输入 | 标准化数据、模块定义、特征映射 |
| 输出 | M_Driver/M_SynLethal/M_Stress/M_Escape 四个模块的特征权重和评分 |
| 四模块定义 | |

| 模块 | 生物学含义 | 核心特征 |
|------|-----------|----------|
| M_Driver | 靶点依赖性（癌基因成瘾） | 基因扩增/过表达/激活突变 |
| M_SynLethal | 合成致死相互作用 | 基因对互补缺失/突变 |
| M_Stress | 增殖压力信号 | 细胞周期/有丝分裂/复制压力 |
| M_Escape | 旁路逃逸机制 | 信号通路激活/免疫逃逸/代谢重编程 |

### 3.4.4 fit_gam_interaction (Step 4)

| 属性 | 值 |
|------|-----|
| 功能 | 广义加性模型(GAM)交互预测 |
| 输入 | 四模块评分、交互类型(两两/三阶/全阶)、样条自由度 |
| 输出 | 交互效应图、显著性检验、交互强度排序 |
| 核心逻辑 | 基于GAM的非参数交互检测，支持非线性交互效应建模 |

### 3.4.5 pareto_optimize_mpsi (Step 5)

| 属性 | 值 |
|------|-----|
| 功能 | 帕累托多目标优化 + 多参数整合评分(M-PSI) |
| 输入 | 四模块权重、交互效应、优化目标(敏感性/特异性/简约性) |
| 输出 | 帕累托前沿、M-PSI评分(0-1)、最优标志物组合、权重分配 |
| 核心逻辑 | NSGA-II多目标优化 → 帕累托前沿 → M-PSI加权整合 |

### 3.4.6 staged_module_optimization

| 属性 | 值 |
|------|-----|
| 功能 | 五阶段递进式权重优化 |
| 输入 | 数据、优化阶段(1-5)、先验权重 |
| 输出 | 各阶段优化结果、最终权重、模型选择指标(AIC/BIC) |

**五阶段流程**:

| 阶段 | 名称 | 方法 | 目标 |
|------|------|------|------|
| Stage 1 | 先验初始化 | 文献/领域知识驱动 | 建立合理初始权重 |
| Stage 2 | 内部优化 | 模块内梯度下降/EM | 各模块独立最优 |
| Stage 3 | 联合全局优化 | 全局梯度下降/L-BFGS | 模块间联合最优 |
| Stage 4 | CV + Bootstrap | 交叉验证+自助法 | 评估稳定性 |
| Stage 5 | 模型选择 | AIC/BIC/嵌套CV | 选择最优复杂度 |

### 3.4.7 design_module_architecture

| 属性 | 值 |
|------|-----|
| 功能 | 模块架构设计 |
| 输入 | 数据类型、生物学问题、模块数量 |
| 输出 | 模块架构方案、特征分配、连接关系 |

### 3.4.8 discover_pancancer_biomarkers

| 属性 | 值 |
|------|-----|
| 功能 | 泛癌标志物发现 |
| 输入 | 多癌种数据、共享-特异分解方法、一致性阈值 |
| 输出 | 共享标志物、癌种特异标志物、一致性评分 |
| 核心逻辑 | 共享-特异双层分解 → 跨癌种一致性评分 → 留一癌种外推验证 |

**一致性评分公式**:

```
Consistency = Direction_Consistency × 1/(1 + CV)
```

其中 Direction_Consistency 为效应方向一致比例，CV 为效应量大小的变异系数。

### 3.4.9 validate_pancancer_biomarkers

| 属性 | 值 |
|------|-----|
| 功能 | 泛癌标志物四级验证 |
| 输入 | 发现的标志物、验证数据、验证级别 |
| 输出 | 各级验证结果、综合证据评分 |

### 3.4.10 four_level_validation

| 属性 | 值 |
|------|-----|
| 功能 | 四级递进验证 |
| 输入 | 标志物组合、验证策略、数据集 |
| 输出 | 各级验证通过率、综合验证报告 |

**四级验证体系**:

| 级别 | 名称 | 方法 | 通过标准 |
|------|------|------|----------|
| Level 1 | 内部验证 | 训练集交叉验证 | AUC > 0.7 |
| Level 2 | 时间验证 | 独立时间点样本 | AUC下降 < 10% |
| Level 3 | 中心验证 | 多中心外部队列 | HR置信区间不含1 |
| Level 4 | 前瞻性验证 | 前瞻性临床试验 | 主要终点达标 |

## 3.5 验证层工具 — 5个

### 3.5.1 verify_output_facts (反幻觉)

| 属性 | 值 |
|------|-----|
| 功能 | 输出事实核查引擎 |
| 输入 | Agent输出文本、工具输出、药物靶点 |
| 输出 | 核查结论(PASS/BLOCKED)、问题列表(含严重级别)、反幻觉指南 |
| 检查维度 | 统计一致性 + 基因数据库比对 + 引用验证 + 工具输出溯源 + 药物-靶点一致性 |

### 3.5.2 ground_report_to_tools (反幻觉)

| 属性 | 值 |
|------|-----|
| 功能 | 报告溯源到工具输出 |
| 输入 | 报告文本、工具输出字典 |
| 输出 | 溯源覆盖率、无源声明列表、溯源矩阵 |
| 核心逻辑 | 提取报告中的数值声明，逐一匹配工具输出来源 |

### 3.5.3 detect_fabricated_references (反幻觉)

| 属性 | 值 |
|------|-----|
| 功能 | 检测编造引用 |
| 输入 | 文本内容、已知文献库 |
| 输出 | 编造引用列表、可疑引用列表、验证统计 |
| 核心逻辑 | 正则提取REF-xxx → 数据库精确匹配 → 相似度检查 |

### 3.5.4 verify_reference_integrity (文献验证)

| 属性 | 值 |
|------|-----|
| 功能 | 文献完整性验证 |
| 输入 | 文献ID列表 |
| 输出 | 验证结果(格式+交叉+内容三层) |

### 3.5.5 search_and_verify_references (文献验证)

| 属性 | 值 |
|------|-----|
| 功能 | 文献检索与验证 |
| 输入 | 检索关键词、来源数据库列表 |
| 输出 | 验证后的文献列表（含链接） |

## 3.6 输出层工具 — 5个

### 3.6.1 generate_summary_report

| 属性 | 值 |
|------|-----|
| 功能 | 生成摘要报告 |
| 输入 | 分析结果字典 |
| 输出 | Markdown格式摘要报告（含参考文献链接） |

### 3.6.2 generate_full_report

| 属性 | 值 |
|------|-----|
| 功能 | 生成完整技术报告 |
| 输入 | 分析结果字典 |
| 输出 | 完整Markdown报告（含参考文献表格+链接列） |

### 3.6.3 generate_audience_report

| 属性 | 值 |
|------|-----|
| 功能 | 生成受众定制报告 |
| 输入 | 分析结果、受众类型(technical/biology/clinical/regulatory) |
| 输出 | 针对特定受众优化的报告（每条引用附DOI链接） |

**四类受众报告**:

| 受众 | 重点 | 语言风格 | 文献链接 |
|------|------|----------|----------|
| technical | 算法细节、统计方法、代码实现 | 技术精确 | DOI链接 |
| biology | 生物学机制、通路分析、功能注释 | 机制导向 | DOI+PubMed链接 |
| clinical | 临床意义、患者分层、治疗方案 | 临床实用 | DOI链接 |
| regulatory | 监管合规、验证证据、质量标准 | 规范严谨 | DOI+FDA链接 |

### 3.6.4 lookup_references

| 属性 | 值 |
|------|-----|
| 功能 | 文献主题检索 |
| 输入 | 检索主题/关键词 |
| 输出 | 匹配文献列表（含URL、DOI、PMID、证据等级） |

### 3.6.5 get_reference_links

| 属性 | 值 |
|------|-----|
| 功能 | 批量查询文献链接 |
| 输入 | 文献ID列表(逗号分隔)，留空返回全部100条 |
| 输出 | 每条文献的URL、DOI、PMID、标题、作者、年份、期刊 |

---

# 第四章 参考文献系统

## 4.1 文献库概览

| 类别 | 数量 | 覆盖范围 |
|------|------|----------|
| 四模块框架 (M) | 11 | 癌基因成瘾、合成致死、靶点图谱、应激信号、旁路逃逸 |
| 统计方法 (S) | 7 | GAM、帕累托优化、多重检验校正、交叉验证、Bootstrap |
| 泛癌标志物 (P) | 15 | TCGA泛癌分析、MSI/dMMR、TMB、HRD、ctDNA |
| 泛癌框架 (PF) | 7 | 泛癌分类器、跨癌种验证、组织特异性 |
| 自改进 (A) | 5 | 自评估、持续学习、元学习、主动学习 |
| 数据处理 (D) | 7 | 批次效应校正、标准化方法、质控标准、缺失值处理 |
| 临床试验 (C) | 12 | 适应性设计、篮式试验、伞式试验、真实世界证据 |
| 监管法规 (R) | 7 | FDA/NMPA/EMA指南、IVD法规、伴随诊断规范 |
| 生物信息学 (B) | 9 | 通路分析、网络分析、单细胞分析、整合分析 |
| 精准医学 (E) | 20 | 分子分型、靶向治疗、免疫治疗、表观遗传、MRD |
| **合计** | **100** | |

## 4.2 文献链接系统

每条文献均包含以下可访问链接：

| 链接类型 | 生成规则 | 示例 |
|----------|----------|------|
| DOI链接 | `https://doi.org/{doi}` | https://doi.org/10.1056/NEJMp038062 |
| PubMed链接 | `https://pubmed.ncbi.nlm.nih.gov/{pmid}/` | https://pubmed.ncbi.nlm.nih.gov/12890840/ |
| 直接URL | 指定URL | https://www.fda.gov/media/88706/download |

**链接优先级**: URL > DOI > PMID

## 4.3 来源数据库 (29个)

| 大类 | 数据库 | 数量 |
|------|--------|------|
| 中文综合 | CNKI(中国知网)、万方数据、维普资讯(CQVIP) | 3 |
| 英文综合 | Web of Science、Scopus、Google Scholar | 3 |
| 生物医学 | PubMed/MEDLINE、EMBASE、Cochrane Library、ClinicalTrials.gov | 4 |
| 预印本 | bioRxiv、medRxiv、ChinaXiv、arXiv、SSRN | 5 |
| 学位论文 | ProQuest Dissertations、CNKI博硕士论文、万方学位论文 | 3 |
| 专利 | USPTO、EPO、WIPO、CNIPA(中国国家知识产权局) | 4 |
| 监管法规 | FDA、EMA、NMPA、PMDA、ICH | 5 |
| 专业数据库 | UniProt、NCBI Gene、COSMIC、cBioPortal | 2 |

## 4.4 文献真实性三层验证

| 层级 | 验证内容 | 方法 |
|------|----------|------|
| 第一层 | 格式验证 | REF-xxx格式检查、DOI格式校验 |
| 第二层 | 交叉验证 | DOI↔PMID双向核对、多数据库交叉检索 |
| 第三层 | 内容验证 | 标题/作者/年份一致性、摘要内容匹配 |

---

# 第五章 输出架构

## 5.1 三层输出模型

```
┌─────────────────────────────────────────┐
│ 第三层：报告交付层                         │
│ 摘要报告 | 完整报告 | 受众报告(4类)        │
├─────────────────────────────────────────┤
│ 第二层：输出单元层                         │
│ SDO(统计数据) | DSO(诊断数据)              │
│ SRO(评分数据) | KSO(知识库数据)            │
├─────────────────────────────────────────┤
│ 第一层：数据对象层 (Pydantic)              │
│ BiomarkerPanel | ModuleScore             │
│ InteractionEffect | ValidationReport     │
│ LiteratureReference | QualityMetrics     │
└─────────────────────────────────────────┘
```

## 5.2 四层输出验证

| 层级 | 验证内容 | 方法 |
|------|----------|------|
| Schema验证 | 数据结构完整性 | Pydantic模型验证 |
| 统计一致性 | 数值合理性 | 范围检查、CI包含点估计、权重归一化 |
| 临床合理性 | 生物学意义 | 基因-疾病关联、药物-靶点一致性 |
| 监管合规 | 法规要求 | FDA/NMPA指南对照 |

## 5.3 OQS (Output Quality Score)

```
OQS = 0.3×Schema完整性 + 0.25×统计一致性 + 0.25×临床合理性 + 0.2×监管合规
```

| OQS范围 | 质量等级 | 处理方式 |
|---------|----------|----------|
| 90-100 | 优秀 | 直接交付 |
| 75-89 | 良好 | 附注意事项交付 |
| 60-74 | 一般 | 需修正后交付 |
| <60 | 不合格 | 阻断交付，要求重新分析 |

---

# 第六章 反幻觉机制

## 6.1 七条红线规则

1. **所有数值必须来自工具输出，禁止编造**
2. **所有参考文献必须使用已验证的REF-xxx格式，禁止编造不存在的引用**
3. **基因名必须是已知基因/蛋白，禁止编造不存在的基因**
4. **统计指标必须在合理范围内（AUC: 0.5-1.0, P值: 0-1）**
5. **置信区间必须包含点估计值**
6. **权重必须归一化（总和=1.0）**
7. **药物-标志物关联必须有生物学依据**

## 6.2 三层反幻觉验证

| 工具 | 功能 | 检查维度 |
|------|------|----------|
| verify_output_facts | 事实核查 | 统计一致性 + 基因比对 + 引用验证 + 工具溯源 + 药物-靶点 |
| ground_report_to_tools | 报告溯源 | 数值声明 → 工具输出匹配 |
| detect_fabricated_references | 引用检测 | REF-xxx提取 → 数据库比对 → 相似度检查 |

## 6.3 质量门控

```
Agent输出 → verify_output_facts → PASS → 交付
                                 → BLOCKED → 修正 → 重新验证
```

---

# 第七章 系统提示词设计

## 7.1 核心角色定义

```
你是 Biomarker Platform Agent (BPA)，一个专注于多组学生物标志物发现
的全链路智能体。你的核心能力是将原始组学数据转化为可临床转化的标志物面板。
```

## 7.2 关键约束

- 所有数值必须来自工具输出，禁止编造
- 所有参考文献必须使用已验证的REF-xxx格式
- 基因名必须是已知基因/蛋白
- 遵循24条原则库(p001-p024)约束
- 输出必须通过四层验证

---

# 第八章 技术规格

## 8.1 模型配置

| 参数 | 值 |
|------|-----|
| 模型 | doubao-seed-2-0-pro-260215 |
| Temperature | 0.7 |
| Top-P | 0.9 |
| Max Tokens | 10000 |
| Timeout | 600s |
| Thinking | disabled |

## 8.2 记忆配置

| 参数 | 值 |
|------|-----|
| 记忆类型 | 滑动窗口 |
| 最大消息数 | 40 (20轮对话) |
| Checkpointer | MemorySaver |

## 8.3 代码统计

| 文件 | 行数 | 功能 |
|------|------|------|
| agent.py | ~220 | Agent主逻辑 |
| platform_skills_tool.py | ~200 | 云平台层4工具 |
| decision_skills_tool.py | ~350 | 决策层6工具 |
| principle_library_tool.py | ~250 | 原则库2工具 |
| module_design_tool.py | ~400 | 四模块设计+五阶段优化 |
| module_construction_tool.py | ~300 | 四模块构建 |
| pancancer_discovery_tool.py | ~350 | 泛癌标志物发现 |
| pancancer_validation_tool.py | ~300 | 泛癌验证 |
| format_report_tool.py | ~840 | 报告生成5工具 |
| anti_hallucination_tool.py | ~300 | 反幻觉3工具 |
| verify_references_tool.py | ~250 | 文献验证3工具 |
| literature_references.py | ~1300 | 100条文献+链接系统 |
| output_schema.py | ~200 | Pydantic数据模型 |
| output_validation.py | ~250 | 四层验证器 |
| output_manager.py | ~200 | OQS评分+管理器 |
| **合计** | **~6,000+** | |

---

# 附录A 工具调用链示例

## A.1 完整分析流水线

```
1. diagnose_data_type(data_path) → 数据类型诊断
2. standardize_and_qc(data, method="TMM") → 标准化+质控
3. genomic_feature_selection(data, method="LASSO") → 特征选择
4. construct_four_modules(data, features) → 四模块构建
5. staged_module_optimization(data, stage=1-5) → 五阶段权重优化
6. fit_gam_interaction(module_scores) → GAM交互检测
7. pareto_optimize_mpsi(weights, interactions) → 帕累托优化+M-PSI
8. four_level_validation(biomarkers) → 四级验证
9. verify_output_facts(report) → 反幻觉核查
10. generate_audience_report(results, audience="clinical") → 临床报告
```

## A.2 泛癌标志物发现流程

```
1. discover_pancancer_biomarkers(multi_cancer_data) → 共享-特异分解
2. validate_pancancer_biomarkers(biomarkers, validation_data) → 四级验证
3. lookup_references("pan-cancer biomarker") → 文献支持
4. get_reference_links("REF-P01,REF-P02,...") → 文献链接
5. generate_full_report(results) → 完整报告
```

---

*文档生成时间: 2025年 | BPA v4.0*
"""

url = client.create_docx_from_markdown(markdown_content, "BPA_Technical_Framework_v4")
print(f"DOCX Download URL: {url}")
