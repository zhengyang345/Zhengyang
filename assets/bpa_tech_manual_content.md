# Biomarker Platform Agent (BPA) 技术框架详细文档

**版本**: v4.0 | **日期**: 2026-08-20 | **状态**: 生产就绪

---

## 目录

1. 系统概述与设计哲学
2. 系统架构与代码结构
3. 五步流水线核心工作流
4. 15个工具函数规范
5. 四模块构建与五阶段权重优化
6. GAM交互预测模型
7. 三阶段渐进训练
8. 帕累托优化与M-PSI评分
9. 四层验证框架
10. 泛癌标志物发现与验证
11. 自改进架构
12. 文献引用体系
13. 输出架构与报告规范
14. 状态机与记忆管理
15. 部署与运维

---

# 第1章 系统概述与设计哲学

## 1.1 系统定位

Biomarker Platform Agent (BPA) 是一个多组学生物标志物发现与验证的全链路智能体系统。其核心使命是将肿瘤学领域的复杂生物学知识转化为可计算、可验证、可监管的临床决策支持工具。

**设计哲学**: "生物学先验驱动的模块化交互建模"

**核心理念**:
- 肿瘤药物响应可分解为四个正交的生物学机制模块
- 标志物的价值不在于其本身，而在于其所处的机制上下文
- 跨癌种的机制不变性是泛癌标志物发现的理论基础
- 单靶点泛癌标志物正在被"模块组合泛癌标志物"取代

## 1.2 技术栈

| 层级 | 技术选型 | 用途 |
|------|----------|------|
| Agent框架 | LangGraph + LangChain 1.0 | 状态机编排、工具调用 |
| LLM | doubao-seed-2-0-pro-260215 | 推理决策（temperature=0.1） |
| 记忆层 | AsyncPostgresSaver | 短期记忆（滑动窗口20轮） |
| 数值计算 | NumPy + SciPy + scikit-learn | 优化、统计、机器学习 |
| 文档生成 | coze-coding-dev-sdk | DOCX/PDF报告生成 |

## 1.3 代码规模

| 模块 | 文件数 | 代码行数 | 功能描述 |
|------|--------|----------|----------|
| Agent核心 | 1 | 185 | 状态机、工具注册、中间件 |
| 工具层 | 10 | 4,310 | 15个工具函数 |
| 工具库 | 3 | 2,098 | 文献数据库、输出模板、自改进 |
| 基础设施 | 4 | 659 | 记忆、存储、入口 |
| **合计** | **18** | **7,252** | - |

---

# 第2章 系统架构与代码结构

## 2.1 目录结构

```
workspace/projects/
├── config/
│   └── agent_llm_config.json      # LLM配置 + 系统提示词
├── src/
│   ├── agents/
│   │   └── agent.py                # Agent主逻辑（build_agent）
│   ├── tools/
│   │   ├── data_diagnosis_tool.py  # Step 0: 数据类型6维诊断
│   │   ├── standardize_qc_tool.py  # Step 1: 多组学标准化+质控
│   │   ├── module_design_tool.py   # Step 2: 四模块构建+五阶段优化
│   │   ├── gam_prediction_tool.py  # Step 3: GAM交互预测
│   │   ├── phased_training_tool.py # Step 4: 三阶段渐进训练
│   │   ├── pareto_mpsi_tool.py     # Step 5: 帕累托优化+M-PSI
│   │   ├── validation_tool.py      # 四层验证+跨药物推广
│   │   ├── pancancer_discovery_tool.py # 泛癌标志物发现+验证
│   │   └── format_report_tool.py   # 报告格式化+文献查询
│   ├── utils/
│   │   ├── literature_references.py # 文献引用数据库(100+条)
│   │   ├── output_templates.py     # 结构化输出模板
│   │   └── self_improving.py       # 自改进架构
│   ├── storage/
│   │   ├── memory/memory_saver.py  # 短期记忆（Postgres）
│   │   ├── database/db.py          # 数据库连接
│   │   └── s3/s3_storage.py        # 对象存储
│   └── main.py                     # 服务入口
└── pyproject.toml                  # 依赖声明(uv)
```

## 2.2 架构分层

```
┌─────────────────────────────────────────────────────────────┐
│                    用户交互层 (Chat UI)                       │
├─────────────────────────────────────────────────────────────┤
│                 Agent编排层 (LangGraph)                       │
│  ┌──────────┐  ┌──────────┐  ┌──────────┐  ┌──────────┐    │
│  │ 状态机   │  │ 中间件   │  │ 记忆管理 │  │ 自改进   │    │
│  │ State    │  │ Middleware│ │ Checkpoint│ │ Loop     │    │
│  └──────────┘  └──────────┘  └──────────┘  └──────────┘    │
├─────────────────────────────────────────────────────────────┤
│                    工具层 (15 Tools)                          │
│  ┌────────┐ ┌────────┐ ┌────────┐ ┌────────┐ ┌────────┐   │
│  │Step 0  │ │Step 1  │ │Step 2  │ │Step 3  │ │Step 4  │   │
│  │诊断    │ │标准化  │ │四模块  │ │GAM     │ │训练    │   │
│  └────────┘ └────────┘ └────────┘ └────────┘ └────────┘   │
│  ┌────────┐ ┌────────┐ ┌────────┐ ┌────────┐ ┌────────┐   │
│  │Step 5  │ │验证    │ │泛癌    │ │报告    │ │文献    │   │
│  │帕累托  │ │四层    │ │发现    │ │格式化  │ │查询    │   │
│  └────────┘ └────────┘ └────────┘ └────────┘ └────────┘   │
├─────────────────────────────────────────────────────────────┤
│                  基础设施层 (Storage/Memory)                  │
│  ┌──────────┐  ┌──────────┐  ┌──────────┐                  │
│  │ Postgres │  │ S3       │  │ 文献DB   │                  │
│  │ 记忆     │  │ 对象存储 │  │ 100+条   │                  │
│  └──────────┘  └──────────┘  └──────────┘                  │
└─────────────────────────────────────────────────────────────┘
```

## 2.3 Agent状态定义

状态通过 MessagesState 管理，使用自定义的 _windowed_messages reducer 实现滑动窗口，防止上下文过长。默认保留最近20轮对话（40条消息）。

---

# 第3章 五步流水线核心工作流

## 3.1 流水线概览

```
Step 0          Step 1          Step 2              Step 3           Step 4          Step 5
数据类型   →   多组学     →   四模块构建      →   GAM交互     →   三阶段      →   帕累托优化
6维诊断       标准化+QC      +五阶段权重优化      预测模型        渐进训练        +M-PSI评分
```

## 3.2 Step 0: 数据类型差异化诊断

**工具**: diagnose_data_type

**诊断维度** (6维):

| 维度 | 判定标准 | 路由影响 |
|------|----------|----------|
| 连续/离散 | 数据类型本质 | 选择标准化方法 |
| 稀疏性 | 0比例 <30%/30-70%/>70% | 选择AE变体(DAE/VAE) |
| 分布 | 正态/偏态/零膨胀 | 选择统计检验 |
| 共线性 | 条件数 <10/10-30/>30 | 选择正则化类型 |
| 特征量级 | p/n比值 | 选择降维方法 |
| 样本量 | n <50/50-200/>200 | 选择GAM自由度 |

**路由表**:

| 数据类型 | 预处理 | 特征选择 | 模型 | AE变体 |
|----------|--------|----------|------|--------|
| WES | BWA-MEM + GATK | Fisher + Lasso | Lasso | DAE |
| RNA-seq | STAR + featureCounts | DESeq2 + Lasso | ElasticNet | VAE |
| 大Panel | 定制化 | 方差去重 + Lasso | Ridge | VAE |

## 3.3 Step 1: 多组学标准化 + 质控

**工具**: standardize_and_qc

**标准化方法**:

| 组学类型 | 方法 | 公式 |
|----------|------|------|
| RNA-seq | Z-score | (x - median) / MAD |
| DNA突变 | 0/1/2功能分级 | 2=截短, 1=错义, 0=沉默 |
| CNV | log2 ratio | log2(拷贝数/2) |

**质控门阈值**:

| 指标 | 阈值 | 失败处理 |
|------|------|----------|
| 元数据完整度 | ≥95% | 拒绝入组 |
| 缺失率 | ≤10% | 多重插补 |
| Q30测序质量 | ≥85% | 重新测序 |
| 比对率 | ≥95% | 检查文库 |
| 批次效应(KS p) | >0.05 | ComBat校正 |

---

# 第4章 15个工具函数规范

## 4.1 工具注册表

| # | 工具名 | 文件 | 行数 | 功能 |
|---|--------|------|------|------|
| 1 | diagnose_data_type | data_diagnosis_tool.py | 184 | 数据类型6维诊断 |
| 2 | standardize_and_qc | standardize_qc_tool.py | 239 | 多组学标准化+QC |
| 3 | design_pathway_modules | module_design_tool.py | 922 | 四模块+五阶段优化 |
| 4 | build_interaction_prediction | gam_prediction_tool.py | 369 | GAM交互预测 |
| 5 | phased_training | phased_training_tool.py | 274 | 三阶段渐进训练 |
| 6 | pareto_optimize_panel | pareto_mpsi_tool.py | 566 | 帕累托Panel优化 |
| 7 | compute_mpsi_score | pareto_mpsi_tool.py | 566 | M-PSI评分计算 |
| 8 | four_layer_validation | validation_tool.py | 330 | 四层验证 |
| 9 | cross_stage_validation | validation_tool.py | 330 | 跨阶段验证 |
| 10 | generalize_to_new_drug | validation_tool.py | 330 | 跨药物推广 |
| 11 | discover_pancancer_biomarkers | pancancer_discovery_tool.py | 923 | 泛癌标志物发现 |
| 12 | validate_pancancer_biomarkers | pancancer_discovery_tool.py | 923 | 泛癌标志物验证 |
| 13 | format_final_report | format_report_tool.py | 503 | 报告格式化 |
| 14 | lookup_references | format_report_tool.py | 503 | 文献查询 |
| 15 | get_module_references | format_report_tool.py | 503 | 模块文献查询 |

## 4.2 工具设计规范

所有工具遵循统一规范:
- 使用 @tool 装饰器，函数签名包含类型注解
- 通过 request_context.get() 获取请求上下文
- 返回 JSON 字符串（可被 Agent 解析）
- 包含完整的 docstring（Agent 用于理解工具用途）
- 错误处理：捕获异常并返回结构化错误信息

---

# 第5章 四模块构建与五阶段权重优化

## 5.1 四模块生物学定义

| 模块 | 功能 | 效应方向 | 核心基因示例 |
|------|------|----------|-------------|
| M_Driver | 靶点依赖性 | +（高=敏感） | CCNE1, CDC25B |
| M_SynLethal | 合成致死上下文 | +（缺陷=敏感） | WRN, BRCA1/2 |
| M_Stress | 增殖/基因组压力 | +（高=敏感） | MKI67, PCNA, TMB |
| M_Escape | 旁路逃逸机制 | +（高=耐药） | WEE1, CHEK1, TP53 |

## 5.2 五阶段递进式权重优化

### Stage 1: 先验初始化
- 模块间权重: 均匀 w=[0.25, 0.25, 0.25, 0.25]
- 模块内权重: 均匀 w=[1/n_genes]
- 计算 baseline MSE

### Stage 2: 内部权重优化
- 固定模块间权重=均匀
- 仅优化模块内基因权重
- 约束: Σw=1, w≥0（Softmax编码）
- 10次重启L-BFGS-B
- 过滤无预测价值基因（权重→0）

### Stage 3: 联合全局优化
- 同时优化模块间+模块内权重
- 总参数数 = (n_modules-1) + Σ(n_genes[m]-1)
- 以Stage 2结果为热启动
- 30次多起点L-BFGS-B

### Stage 4: 交叉验证 + Bootstrap
- 5-fold CV评估权重稳定性
- 1000次Bootstrap获取权重95%CI
- 过滤不稳定参数（CV>0.5）

### Stage 5: 模型选择
- 比较11种候选模型:
  - 有/无交互项 (2种)
  - Ridge/Lasso/ElasticNet (3种)
  - 有交互+正则化 (6种)
- BIC最小者胜出

## 5.3 核心类: StagedModuleOptimizer

五阶段递进式模块权重优化器，核心方法:
- __init__: 初始化模块基因列表、样本量、Bootstrap次数
- _build_param_index: 构建参数索引映射
- optimize: 执行五阶段优化主流程
- _stage1_prior_init: 先验初始化
- _stage2_internal_opt: 内部权重优化
- _stage3_joint_global: 联合全局优化
- _stage4_cv_bootstrap: 交叉验证+Bootstrap
- _stage5_model_selection: 模型选择

---

# 第6章 GAM交互预测模型

## 6.1 模型公式

ln(P/(1-P)) = β₀ + f₁(M_Driver) + f₂(M_SynLethal) - f₃(M_Escape) + β₄·(M_Driver × M_SynLethal)

其中 f_i 为三次回归样条函数。

## 6.2 样本量自适应退化

| 样本量 | 策略 | 有效自由度 |
|--------|------|------------|
| n < 200 | 线性回归（无样条） | 0 |
| 200 ≤ n < 500 | 受限GAM | df ≤ 5 |
| n ≥ 500 | 全GAM | df ≤ 10 |

## 6.3 Group LASSO交互选择

- 候选交互对: 所有模块两两组合 (最多10对)
- 块坐标下降法求解Group LASSO
- 压缩比: 通常90%+（10对→1对核心交互）

---

# 第7章 三阶段渐进训练

## 7.1 训练范式

```
Phase I (CCLE)    →    Phase II (PDX)    →    Phase III (临床)
细胞系200例            模型60例               队列120例
Lasso初筛              冻结结构+微调          解冻全参数
LOO-CV                 ComBat校正             嵌套CV
```

## 7.2 数据泄露防护红线

1. 特征预筛仅在内层CV训练折执行
2. SMOTE/过采样仅在训练集内部实施
3. 外部测试集物理隔离
4. 多中心数据按来源分组，同组不跨折

---

# 第8章 帕累托优化与M-PSI评分

## 8.1 三维帕累托优化

**目标函数**:
- F1(稳健性): 负的标准误均值
- F2(知识相关性): 与先验知识的吻合度
- F3(效能): 负的检测成本

**搜索策略**:
- k ≤ 5: 穷举搜索
- k > 5: 贪心前向选择

## 8.2 M-PSI评分公式

M-PSI = σ(β₀ + β₁·M_Driver + β₂·M_SynLethal - β₃·M_Escape + β₄·(M_Driver × M_SynLethal) + δ_c)

其中 δ_c 为癌种校准偏移量。

**分层决策**:

| M-PSI区间 | 判定 | 临床建议 |
|-----------|------|----------|
| > 0.7 | 高敏感 | 推荐单药治疗 |
| 0.3-0.7 | 边界 | 联合治疗/密切监测 |
| < 0.3 | 耐药 | 不推荐，考虑替代方案 |

---

# 第9章 四层验证框架

## 9.1 验证层级

| 层级 | 方法 | 通过标准 |
|------|------|----------|
| Level 1: 统计验证 | 嵌套CV + Bootstrap | AUC > 0.7, P < 0.05 |
| Level 2: 技术验证 | 跨平台一致性 | KS p > 0.05 |
| Level 3: 生物验证 | 通路富集 + DepMap | OR > 2, P < 0.01 |
| Level 4: 临床验证 | DCA + NRI | 净获益 > treat-all |

## 9.2 跨药物推广

通过四模块的"药物-模块映射表"，将已验证的标志物系统推广到新药物类别:
- PARP抑制剂 → M_SynLethal(BRCA1/2)
- BRAF抑制剂 → M_Driver(BRAF V600E)
- PD-1抑制剂 → M_Stress(TMB/MSI)
- HER2-ADC → M_Driver(HER2)

---

# 第10章 泛癌标志物发现与验证

## 10.1 共享-特异双层分解

y_hat = Σ W_shared · M_shared(X) + Σ W_cancer_specific · M_specific(X)

**优化**: Ridge共享层 + GroupLasso特异层，交替优化

## 10.2 一致性评分

Consistency Score = (方向一致的癌种数/总癌种数) × (1 / (1 + CV(效应量)))

- ≥ 0.7: 泛癌核心
- 0.5-0.7: 泛癌候选
- < 0.5: 癌种特异性

## 10.3 四级递进验证

| 级别 | 方法 | 通过标准 |
|------|------|----------|
| Level 1 | 留一癌种外推 + Bootstrap + 置换检验 | AUC > 0.7, P < 0.05 |
| Level 2 | TCGA/CPTAC/PCAWG多队列 | 跨组学一致性 > 0.7 |
| Level 3 | DepMap CRISPR + PRISM + 类器官 | 功能效应显著 |
| Level 4 | 篮子试验模拟 + 真实世界证据 | ORR > 30%, DCA净获益 > 0 |

## 10.4 已知泛癌标志物基准

| 标志物 | 模块 | 监管批准 | 一致性 |
|--------|------|----------|--------|
| MSI-H/dMMR | M_Stress | 首个组织无关批准(2017) | 0.92 |
| TMB-H | M_Stress | ≥10 mut/Mb pan-cancer | 0.85 |
| NTRK融合 | M_Driver | pan-cancer(larotrectinib) | 0.97 |
| BRCA1/2 | M_SynLethal | 卵巢/乳腺/胰腺/前列腺 | 0.90 |
| BRAF V600E | M_Driver | 黑色素瘤(结直肠癌需联合EGFRi) | 0.45 |

---

# 第11章 自改进架构

## 11.1 三大组件

### PromptEvolver (Prompt自进化)
- 文本梯度生成: 基于执行历史生成优化建议
- LLM Prompt优化: 调用LLM根据梯度修改Prompt
- 验证回滚: 新Prompt在测试集上验证，性能下降则回滚

### ExperienceGraph (经验图谱)
- 节点: 任务、工具、结果
- 边: 执行关系、因果关系
- 语义搜索: 基于embedding的相似任务检索
- 衰减遗忘: 旧经验权重随时间衰减

### ToolGovernance (工具治理)
- 动态注册/废弃: 根据使用频率和成功率管理工具
- 性能追踪: 记录每个工具的执行时间、成功率
- 智能路由: 根据任务特征选择最优工具组合

## 11.2 闭环控制

执行 → 收集信号 → 分析信号 → 触发改进 → 验证改进 → 应用/回滚

信号类型:
- PERFORMANCE_REGRESSION: 性能下降
- DATA_QUALITY_WARNING: 数据质量警告
- TOOL_FAILURE_SPIKE: 工具失败率飙升
- PATTERN_DISCOVERED: 发现新模式

---

# 第12章 文献引用体系

## 12.1 数据库规模

| 分类 | 数量 | 覆盖范围 |
|------|------|----------|
| 四模块机制文献 | 25条 | 癌基因依赖性、合成致死、基因组不稳定性、旁路逃逸 |
| 统计方法文献 | 15条 | GAM、ComBat、Group LASSO、Pareto优化 |
| 泛癌研究文献 | 15条 | TCGA泛癌分型、跨癌种保守性 |
| 临床验证文献 | 20条 | 篮子试验、真实世界证据、监管批准 |
| 药物类别文献 | 20条 | PARPi/免疫检查点/BRAF/PKMYT1等 |
| 监管指南 | 8条 | FDA/NMPA伴随诊断指南 |

## 12.2 证据等级体系 (Oxford CEBM)

| 等级 | 描述 | 示例 |
|------|------|------|
| 1A | 多项RCT系统综述 | MSI-H pembrolizumab (KEYNOTE-158) |
| 1B | 单项高质量RCT | BRCA PARPi (OlympiAD) |
| 2A | 前瞻性队列综述 | DepMap依赖性图谱 |
| 2B | 单项前瞻性队列 | TCGA泛癌分型 |
| 3A | 回顾性队列综述 | 真实世界证据汇总 |
| 3B | 单项回顾性 | 单中心回顾性分析 |
| 4 | 病例系列 | 病例报告 |
| 5 | 专家意见/机制推导 | 生物学先验假设 |

## 12.3 核心参考文献

| 编号 | 引用 | 等级 | 关联 |
|------|------|------|------|
| REF-M01 | Weinstein (2003) NEJM | 5 | 癌基因依赖性概念 |
| REF-M03 | Tsherniak (2017) Cell | 2A | DepMap依赖性图谱 |
| REF-M04 | Lord (2017) Science | 2A | 合成致死综述 |
| REF-M05 | Bryant (2005) Nature | 1B | PARP合成致死 |
| REF-M10 | Corcoran (2012) Cancer Discov | 3B | BRAF逃逸机制 |
| REF-S01 | Hastie (1990) | 5 | GAM理论 |
| REF-S05 | Johnson (2007) Biostatistics | 2A | ComBat批次校正 |
| REF-F01 | Hoadley (2018) Cell | 2A | TCGA泛癌分型 |
| REF-P01 | Le (2015) NEJM | 1B | MSI-H pembrolizumab |
| REF-P06 | Drilon (2018) NEJM | 1B | NTRK larotrectinib |
| REF-P08 | Robson (2017) NEJM | 1B | OlympiAD BRCA |
| REF-P13 | Chapman (2011) NEJM | 1B | vemurafenib |

---

# 第13章 输出架构与报告规范

## 13.1 三种工作模式

| 模式 | 触发条件 | 行为 |
|------|----------|------|
| A: 完整流水线 | 用户要求完整分析 | 执行Step 0-5 + 生成报告 |
| B: 单步专项 | 用户指定特定步骤 | 直接调用对应工具 |
| C: 友好对话 | 用户闲聊/提问 | 直接回答 |

## 13.2 输出格式规范

1. **结构化表格**: 维度/结果/解释三列
2. **证据等级标注**: 每个结论标注Oxford CEBM等级
3. **文献引用**: 关键方法/结论后标注REF-xxx编号
4. **置信度标注**: high(P<0.001)/moderate(P<0.01)/low(P<0.05)/exploratory
5. **predictive vs prognostic**: 明确区分预测性与预后性标志物
6. **适用癌种图谱**: 泛癌标志物附带适用/排除癌种列表
7. **局限性声明**: 报告末尾必须包含

## 13.3 报告类型

| 类型 | 内容 | 用途 |
|------|------|------|
| full | 完整五步流水线报告 | 临床决策 |
| pancancer | 泛癌分析专题报告 | 研究探索 |
| summary | 摘要报告 | 快速参考 |

---

# 第14章 状态机与记忆管理

## 14.1 状态定义

AgentState 继承自 MessagesState，包含 messages 字段，使用自定义的 _windowed_messages reducer 实现滑动窗口。

## 14.2 滑动窗口机制

- 默认保留最近20轮对话(40条消息)
- 通过自定义reducer _windowed_messages 实现
- 超出窗口的消息自动丢弃

## 14.3 记忆持久化

- 使用 AsyncPostgresSaver 作为checkpointer
- 支持跨会话记忆恢复
- 通过 thread_id 区分会话

---

# 第15章 部署与运维

## 15.1 环境要求

| 组件 | 要求 |
|------|------|
| Python | 3.10+ |
| 依赖管理 | uv |
| 数据库 | PostgreSQL (记忆持久化) |
| 对象存储 | S3兼容 (文件存储) |
| LLM服务 | doubao-seed-2-0-pro-260215 |

## 15.2 关键配置

```
{
    "config": {
        "model": "doubao-seed-2-0-pro-260215",
        "temperature": 0.1,
        "top_p": 0.9,
        "max_completion_tokens": 10000,
        "timeout": 600,
        "thinking": "disabled"
    }
}
```

## 15.3 质控门汇总

| 检查点 | 指标 | 阈值 | 失败处理 |
|--------|------|------|----------|
| 数据入组 | 完整度 | ≥95% | 拒绝 |
| 测序质量 | Q30 | ≥85% | 重测 |
| 比对率 | mapping rate | ≥95% | 检查文库 |
| 批次效应 | KS p | >0.05 | ComBat |
| 模型性能 | AUC | >0.7 | 重新训练 |
| 数据泄露 | 检查 | 0容忍 | 终止流程 |

---

## 附录A: 缩略语表

| 缩略语 | 全称 |
|--------|------|
| BPA | Biomarker Platform Agent |
| M-PSI | Multi-module Predictive Sensitivity Index |
| GAM | Generalized Additive Model |
| HRD | Homologous Recombination Deficiency |
| MSI | Microsatellite Instability |
| TMB | Tumor Mutational Burden |
| DCA | Decision Curve Analysis |
| CPTAC | Clinical Proteomic Tumor Analysis Consortium |
| PCAWG | Pan-Cancer Analysis of Whole Genomes |

## 附录B: 参考文献完整列表

1. Weinstein IB. (2003). Cancer. Dependence on oncogenes. NEJM, 348(20), 2031-2032.
2. Lord CJ, Ashworth A. (2017). The expanded landscape of synthetic lethality in cancer. Science, 355, 1106-1111.
3. Bryant HE, et al. (2005). Specific killing of BRCA2-deficient tumours with inhibitors of poly(ADP-ribose) polymerase. Nature, 434, 913-917.
4. Farmer H, et al. (2005). Targeting the DNA repair defect in BRCA mutant cells as a therapeutic strategy. Nature, 434, 917-921.
5. Tsherniak A, et al. (2017). Defining a Pan-Cancer Dependency Map. Cell, 170(3), 564-576.
6. Hoadley KA, et al. (2018). Cell-of-Origin Patterns Dominate the Molecular Classification of 10,000 Tumors. Cell, 173(2), 291-304.
7. Le DT, et al. (2015). PD-1 Blockade in Tumors with Mismatch-Repair Deficiency. NEJM, 372(26), 2509-2520.
8. Drilon A, et al. (2018). Efficacy of Larotrectinib in TRK Fusion-Positive Cancers. NEJM, 378(8), 731-739.
9. Robson M, et al. (2017). Olaparib for Metastatic Breast Cancer in Patients with a Germline BRCA Mutation. NEJM, 376(8), 711-723.
10. Chapman PB, et al. (2011). Improved Survival with Vemurafenib in Melanoma with BRAF V600E Mutation. NEJM, 364(26), 2507-2516.
11. Corcoran RB, et al. (2012). EGFR-Mediated Reactivation of MAPK Signaling Contributes to Insensitivity of BRAF-Mutant Colorectal Cancers. Cancer Discov, 2(3), 227-235.
12. Hastie TJ, Tibshirani RJ. (1990). Generalized Additive Models. Chapman and Hall/CRC.
13. Johnson WE, Li C, Rabinovic A. (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. Biostatistics, 8(1), 118-127.

---

*文档生成时间: 2026-08-20 | BPA v4.0*
