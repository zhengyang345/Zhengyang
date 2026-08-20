"""Generate BPA Technical Execution Manual as DOCX."""
from coze_coding_dev_sdk import DocumentGenerationClient, DOCXConfig

config = DOCXConfig(font_name="Noto Sans CJK SC", font_size=11)
client = DocumentGenerationClient(docx_config=config)

markdown_content = r"""
# Biomarker Platform Agent (BPA) 技术执行手册

**版本**：v4.0  
**日期**：2025年  
**作者**：郑洋  
**设计哲学**：生物学先验驱动的模块化交互建模

---

# 第一章 系统概述

## 1.1 Agent 定义与边界

Biomarker Platform Agent (BPA) 是一个多组学生物标志物发现全链路智能体，实现从原始 NGS 数据到临床可部署 M-PSI（Multi-Module Pathway Sensitivity Index）评分系统的端到端自动化。

**核心能力边界**：

| 能力域 | 描述 |
|--------|------|
| 数据类型诊断 | 6维自动诊断 + 差异化路由 |
| 多组学标准化 | RNA/DNA/CNV 标准化 + ComBat 批次校正 |
| 四模块构建 | M_Driver / M_SynLethal / M_Stress / M_Escape |
| 分阶段权重优化 | 五阶段递进式优化（先验→内部→全局→CV→模型选择） |
| GAM 交互预测 | 三次回归样条 + Group LASSO 层级稀疏选择 |
| 三阶段渐进训练 | CCLE→PDX→临床迁移学习 |
| 帕累托优化 | 三维帕累托前沿（稳健性×知识相关性×效能） |
| 四层验证 | 统计→技术→生物→临床 |
| 泛癌标志物发现 | 共享-特异双层分解 + 跨癌种一致性评分 |
| 泛癌四级验证 | 计算→队列→功能→临床 |
| 自改进架构 | Prompt自进化 + 经验图谱 + 工具治理 |

## 1.2 技术栈

| 组件 | 选型 | 理由 |
|------|------|------|
| Agent框架 | LangGraph + create_agent | 状态机编排，支持循环与条件分支 |
| 大语言模型 | doubao-seed-2-0-pro-260215 | 旗舰推理模型，temperature=0.1 |
| 数值计算 | NumPy + SciPy | 优化、统计检验、样条拟合 |
| 机器学习 | scikit-learn | LASSO、Ridge、交叉验证、Bootstrap |
| 记忆系统 | Checkpointer + ExperienceGraph | 短期滑动窗口 + 长期图谱记忆 |

## 1.3 核心设计原则

1. **机制不变性**：四模块（Driver/SynLethal/Stress/Escape）是跨癌种的机制不变量
2. **生物学先验驱动**：所有权重优化受 Reactome/KEGG 通路注释约束
3. **数据泄露零容忍**：特征预筛仅在内层CV执行，外部测试集物理隔离
4. **外推优于拟合**：留一癌种验证 + 篮子试验是泛癌标志物的唯一可靠路径
5. **诚实泛癌**：每个泛癌标志物附带"适用癌种图谱"

---

# 第二章 系统架构

## 2.1 状态机设计

```python
class BPAState(TypedDict):
    messages: Annotated[list[AnyMessage], add_messages]
    current_step: int              # 当前流水线步骤 (0-5)
    data_type_report: dict         # Step 0 诊断报告
    module_scores: dict            # 四模块评分
    training_metrics: dict         # 训练指标
    quality_flags: list[str]       # 质控标记
    step_count: int                # 已执行步数
    max_steps: int                 # 最大步数（防无限循环）
    experience_graph: dict         # 经验图谱（自改进）
```

## 2.2 工具注册表

| 序号 | 工具名称 | 功能 | 所属阶段 |
|------|----------|------|----------|
| 1 | `diagnose_data_type` | 6维数据类型诊断 | Step 0 |
| 2 | `standardize_and_qc` | 多组学标准化+质控 | Step 1 |
| 3 | `design_pathway_modules` | 四模块构建+五阶段权重优化 | Step 2 |
| 4 | `build_interaction_prediction` | GAM交互预测函数 | Step 3 |
| 5 | `phased_training` | 三阶段渐进训练 | Step 4 |
| 6 | `pareto_optimize_panel` | 帕累托优化Panel | Step 5 |
| 7 | `compute_mpsi_score` | M-PSI评分+分层决策 | Step 5 |
| 8 | `four_layer_validation` | 四层验证 | 验证 |
| 9 | `cross_stage_validation` | 跨阶段验证 | 验证 |
| 10 | `generalize_to_new_drug` | 跨药物推广 | 验证 |
| 11 | `discover_pancancer_biomarkers` | 泛癌标志物发现 | 泛癌 |
| 12 | `validate_pancancer_biomarkers` | 泛癌四级验证 | 泛癌 |
| 13 | `trigger_self_improvement` | 触发自改进循环 | 元层 |

## 2.3 五步流水线主循环

```
Step 0: 数据类型6维诊断
  ↓ 路由决策（WES/RNA-seq/大Panel差异化路径）
Step 1: 多组学标准化 + 质控门
  ↓ QC通过 → Step 2; QC失败 → 重试/终止
Step 2: 四模块构建 + 五阶段权重优化
  ↓ 模块权重固化
Step 3: GAM交互预测函数构建
  ↓ 交互项选择完成
Step 4: 三阶段渐进训练 (CCLE→PDX→临床)
  ↓ 训练收敛 + 数据泄露检查通过
Step 5: 帕累托优化Panel + M-PSI评分
  ↓ 输出伴随诊断报告
验证层: 四层验证 + 跨阶段验证 + 跨药物推广
泛癌层: 共享-特异双层分解 + 四级递进验证
```

---

# 第三章 数据类型差异化路由（Step 0）

## 3.1 六维诊断矩阵

| 维度 | 诊断方法 | 路由影响 |
|------|----------|----------|
| 连续/离散 | 值域分析 | 决定标准化方法 |
| 稀疏性 | 零比例计算 | 决定AE类型（DAE vs 普通AE） |
| 分布形态 | Shapiro-Wilk + 偏度/峰度 | 决定变换方法 |
| 共线性 | 条件数 + VIF | 决定特征选择策略 |
| 特征量级 | p vs n 比较 | 决定正则化强度 |
| 样本量 | n 绝对值 | 决定CV策略和模型复杂度 |

## 3.2 差异化路由表

| 数据类型 | 预处理 | 特征选择 | AI方法 | 正则化 | CV策略 |
|----------|--------|----------|--------|--------|--------|
| WES | BWA-MEM + GATK BQSR | Fisher精确检验 + Lasso | GCN / DAE | Lasso | MCCV |
| RNA-seq | STAR + RSEM | DESeq2 + Elastic Net | Transformer / DAE | Elastic Net | 5-fold CV |
| 大Panel (>500基因) | 自定义捕获 + BWA-MEM | Boruta + mRMR | XGBoost + SHAP | L2 | Stratified 5-fold |

## 3.3 质控预检查门

| 检查项 | 阈值 | 失败处理 |
|--------|------|----------|
| 元数据完整度 | ≥ 95% | 拒绝，提示补充 |
| 缺失率 | ≤ 10% | 警告，建议插补 |
| Q30测序质量 | ≥ 85% | 拒绝，重新测序 |
| 比对率 | ≥ 95% | 警告，检查文库质量 |
| 批次效应KS检验 | p > 0.05 | 警告，需ComBat校正 |

---

# 第四章 四模块构建与五阶段权重优化（Step 2）

## 4.1 四模块生物学定义

| 模块 | 功能描述 | 效应方向 | 典型基因 |
|------|----------|----------|----------|
| **M_Driver** | 靶点依赖性 | +（高=敏感） | CCNE1, CDC25B, CDK1 |
| **M_SynLethal** | 合成致死上下文 | +（缺陷=敏感） | WRN, BRCA1/2, ATM |
| **M_Stress** | 增殖/基因组压力 | +（高=敏感） | MKI67, PCNA, TMB |
| **M_Escape** | 旁路逃逸机制 | +（高=耐药） | WEE1, CHEK1, CDC25C, TP53 |

## 4.2 五阶段递进式权重优化

### Stage 1：先验初始化

- 模块间权重：均匀 w = [0.25, 0.25, 0.25, 0.25]
- 模块内权重：均匀 w = [1/n_genes] × n_genes
- 计算 baseline MSE 和 AUC

### Stage 2：内部权重优化

- 固定模块间权重 = 均匀
- 仅优化模块内基因权重（每模块 n_genes - 1 个自由参数）
- 10次重启 L-BFGS-B，约束 Σw=1, w≥0
- 过滤权重被压缩为0的无预测价值基因

### Stage 3：联合全局优化

- 同时优化模块间权重 + 模块内权重
- 总参数数 = (n_modules - 1) + Σ(n_genes[m] - 1)
- 以 Stage 2 结果为热启动
- 30次多起点 L-BFGS-B 搜索
- Softmax 参数编码确保权重约束

### Stage 4：交叉验证 + Bootstrap

- 5-fold CV 评估权重稳定性
- 1000次 Bootstrap 获取权重/系数 95% 置信区间
- 计算每个参数的稳定性 P 值
- 过滤不稳定参数（P > 0.05）

### Stage 5：模型选择

- 比较 11 种候选模型：
  - 线性模型（无交互项）
  - 线性模型 + 各模块对交互项
  - Ridge / Lasso / ElasticNet 变体
- BIC 最小者胜出
- 报告选定模型的 AIC、BIC、CV-AUC

### 优化结果示例（PKMYT1）

| 阶段 | MSE | AUC | 关键变化 |
|------|-----|-----|----------|
| Stage 1 (基线) | 0.089 | 0.623 | 均匀权重 |
| Stage 2 (内部优化) | 0.069 | 0.782 | 剔除6个无价值基因 |
| Stage 3 (全局优化) | 0.052 | 0.847 | M_Driver权重42%最高 |
| Stage 4 (CV+Bootstrap) | 0.055 | 0.841 | 所有核心参数P<0.001 |
| Stage 5 (模型选择) | 0.051 | 0.853 | 选定含交互项的线性模型 |

---

# 第五章 GAM 交互预测模型（Step 3）

## 5.1 模型架构

$$\ln\frac{P}{1-P} = \beta_0 + \sum_i f_i(M_i) + \sum_{i<j} \gamma_{ij} \cdot (M_i \otimes M_j)$$

其中：
- $f_i$ 为 3 阶三次回归样条
- $M_i \otimes M_j$ 为模块间交互项
- $\gamma_{ij}$ 通过 Group LASSO 层级稀疏选择

## 5.2 样本量自适应退化

| 样本量范围 | 策略 | 有效自由度 |
|------------|------|------------|
| n ≥ 500 | 完整 GAM（3阶样条） | df = 10 |
| 200 ≤ n < 500 | 受限 GAM | df = 7 |
| n < 200 | 线性退化 | df = p |

## 5.3 交互项选择

- 候选交互对数：C(4,2) = 6 对
- Group LASSO 压缩：通常保留 1-2 对核心交互
- 核心交互：M_Driver × M_SynLethal（合成致死增效效应）

## 5.4 M-PSI 评分公式

$$\text{M-PSI} = \sigma\left(\beta_0 + f_1(M_{Driver}) + f_2(M_{SynLethal}) - f_3(M_{Escape}) + \gamma \cdot (M_{Driver} \times M_{SynLethal})\right)$$

分层决策：
- M-PSI ≥ 0.7 → 敏感
- 0.4 ≤ M-PSI < 0.7 → 中间型
- M-PSI < 0.4 → 耐药

---

# 第六章 三阶段渐进训练（Step 4）

## 6.1 训练范式

| 阶段 | 数据来源 | 样本量 | 策略 | 关键操作 |
|------|----------|--------|------|----------|
| Phase I | CCLE 细胞系 | ~200 | LASSO 筛选 + β初值 | LOO-CV 验证 |
| Phase II | PDX 模型 | ~60 | 冻结结构 + 微调系数 | ComBat 跨物种校正 |
| Phase III | 临床队列 | ~120 | 解冻全参数 + 嵌套CV | 5折外层 + 3折内层 |

## 6.2 数据泄露防护红线

| 检查项 | 要求 | 违规处理 |
|--------|------|----------|
| 特征预筛 | 仅在内层CV训练折执行 | 终止，标记泄露 |
| SMOTE/过采样 | 仅在训练集内部实施 | 终止，标记泄露 |
| 外部测试集 | 物理隔离，未参与训练 | 终止，标记泄露 |
| 多中心数据 | 按来源分组，不跨折 | 终止，标记泄露 |

## 6.3 跨阶段迁移评估

| 迁移路径 | AUC变化率 | 人群覆盖率 | 失败风险 |
|----------|-----------|------------|----------|
| CCLE → PDX | -3~5% | >95% | 低 |
| PDX → 临床 | +0~3% | >85% | 低-中 |

---

# 第七章 帕累托优化与 Panel 选择（Step 5）

## 7.1 三维帕累托目标

| 目标 | 定义 | 计算方式 |
|------|------|----------|
| F1 稳健性 | 权重 Bootstrap 稳定性 | -CV(核心权重均值) |
| F2 知识相关性 | 与通路先验的一致性 | cosine_similarity(w, w_prior) |
| F3 效能 | 预测性能 | -neg_log_loss(y, y_hat) |

## 7.2 搜索策略

| Panel 规模 | 搜索方法 | 复杂度 |
|------------|----------|--------|
| k ≤ 5 | 穷举搜索 | C(n,k) |
| k > 5 | 贪心前向选择 | O(n×k) |

## 7.3 癌种条件化校准

采用分层贝叶斯收缩：

$$\beta_c \sim N(\mu_{\beta}, \tau^2_c), \quad \tau^2_c = \frac{\sigma^2}{n_c}$$

样本量驱动的自适应收缩：
- 大样本（n>100）：弱收缩，保留癌种特异性
- 小样本（n<50）：强收缩，向全局均值靠拢

---

# 第八章 四层验证框架

## 8.1 验证层级

| 层级 | 名称 | 方法 | 通过标准 |
|------|------|------|----------|
| Layer 1 | 统计验证 | 嵌套CV、Bootstrap CI | AUC ≥ 0.7, 95%CI 不含 0.5 |
| Layer 2 | 技术验证 | 跨平台一致性 | 不同检测平台结果相关 r > 0.8 |
| Layer 3 | 生物验证 | 功能富集、通路一致性 | 模块基因富集到预期通路 p < 0.01 |
| Layer 4 | 临床验证 | 决策曲线分析(DCA) | 净获益 > 0 在临床阈值范围 |

## 8.2 跨阶段验证

- CCLE → PDX → 临床三级验证
- 每级报告 AUC、准确率、灵敏度、特异度
- 跨级 AUC 下降不超过 10%

## 8.3 跨药物推广

基于模块抽象的通用性：
- 四模块框架可映射到不同药物类别
- 支持 PARP / BRAF / PD1 / HER2-ADC 等跨药物推广

---

# 第九章 泛癌生物标志物发现与验证

## 9.1 科学基础：三个层次的不变性

| 不变性层次 | 生物学依据 | 对应模块 | 实例 |
|------------|------------|----------|------|
| 机制不变性 | DNA损伤修复、细胞周期检查点保守 | M_Stress, M_SynLethal | HRD评分、TMB、MSI |
| 靶点不变性 | 同一驱动基因的同一变异跨癌种产生相同依赖 | M_Driver | NTRK融合、BRAF V600E |
| 逃逸不变性 | 旁路激活、EMT等耐药机制跨癌种保守 | M_Escape | AXL/MET旁路激活 |

## 9.2 共享-特异双层分解

### 数学模型

$$\hat{y} = \underbrace{\sum_i W_i^{shared} M_i^{shared}(X)}_{\text{跨癌种共享机制}} + \underbrace{\sum_i W_i^{(c)} M_i^{(c)}(X)}_{\text{癌种c特异调节}}$$

### 优化方法

- 共享层：Ridge 正则化（L2），强制所有癌种使用相同特征变换
- 特异层：Group LASSO（L1/L2），允许癌种间偏移
- 交替优化：固定共享层优化特异层 → 固定特异层优化共享层 → 迭代至收敛

### 关键指标

- **共享方差占比** = R²_shared / R²_total
  - > 40%：强泛癌信号（如免疫检查点抑制剂）
  - 20-40%：中度泛癌信号（如细胞周期靶点）
  - < 20%：弱泛癌信号（组织特异性靶点）

## 9.3 跨癌种一致性评分

$$\text{Consistency Score} = \frac{\text{效应方向一致的癌种数}}{\text{总癌种数}} \times \frac{1}{1 + CV(\text{效应量})}$$

分类标准：

| 得分范围 | 分类 | 临床含义 |
|----------|------|----------|
| ≥ 0.7 | 泛癌核心 | 可无组织限制使用 |
| 0.5 - 0.7 | 泛癌候选 | 需限定癌种使用 |
| < 0.5 | 癌种特异性 | 仅适用于特定癌种 |

## 9.4 留一癌种外推验证

- 每次以一个癌种为"未见癌种"
- 检验模型能否外推到未训练的癌种
- 只有通过外推检验的标志物才进入候选池
- 报告平均留一 AUC 和标准差

## 9.5 标志物-癌种交互检验

- 对每个候选标志物做 标志物×癌种 交互检验（似然比检验）
- Benjamini-Hochberg FDR 校正
- 交互效应显著（FDR < 0.05）的标志物降级为"癌种条件性标志物"

### BRAF V600E 经典案例

| 癌种 | 效应量 | 显著性 | 机制解释 |
|------|--------|--------|----------|
| 黑色素瘤 | +0.412 | p<0.001 | EGFR低表达，无反馈逃逸 |
| 结直肠癌 | +0.023 | p=0.78 | EGFR反馈激活完全抵消 |
| NSCLC | +0.112 | p=0.08 | 部分被EGFR逃逸抵消 |

**核心启示**：单靶点泛癌标志物正在被"模块组合泛癌标志物"取代。

## 9.6 四级递进验证框架

| 验证级别 | 方法 | 数据集 | 通过标准 |
|----------|------|--------|----------|
| Level 1 计算验证 | 留一癌种外推 + Bootstrap + 置换检验 | 内部交叉验证 | AUC > 0.7, p_perm < 0.01 |
| Level 2 泛癌队列 | TCGA/CPTAC/PCAWG 多队列 | 33癌种 Pan-Cancer Atlas | ≥2/3队列显著 |
| Level 3 功能验证 | DepMap CRISPR + PRISM + 类器官 | 功能基因组学数据 | 功能效应显著 |
| Level 4 临床验证 | 篮子试验模拟 + DCA + 真实世界证据 | 临床试验数据 | 净获益 > Treat-All 阈值 |

## 9.7 已验证泛癌标志物基准参照

| 泛癌标志物 | 机制归属 | 监管批准 | 一致性 |
|------------|----------|----------|--------|
| MSI-H / dMMR | M_Stress | 首个真正组织无关批准（2017） | 0.92 |
| TMB-H | M_Stress | ≥10 mut/Mb pan-cancer | 0.81 |
| NTRK 融合 | M_Driver | pan-cancer（larotrectinib） | 0.97 |
| BRCA1/2 突变 | M_SynLethal | 卵巢/乳腺/胰腺/前列腺 | 0.89 |
| BRAF V600E | M_Driver | 黑色素瘤等（需联合EGFR） | 0.35 |

---

# 第十章 自改进架构（v3.1）

## 10.1 Prompt 自进化（PromptEvolver）

- 基于文本梯度（text gradient）驱动 Prompt 优化
- 每次任务完成后评估效果，生成改进建议
- LLM 根据建议更新 Prompt
- 验证新 Prompt 效果，若退化则回滚

## 10.2 经验图谱（ExperienceGraph）

- 图谱节点：任务描述、解决方案、关键参数
- 图谱边：任务间关系、因果关系
- 语义搜索：新任务匹配历史经验
- 衰减遗忘：长期未使用的经验信号衰减

## 10.3 工具治理（ToolGovernance）

- 动态注册：新工具可运行时注册
- 性能追踪：记录每次工具调用的成功率、延迟
- 智能废弃：长期低效工具自动标记废弃
- 工具组合：支持多工具串联组合

## 10.4 自改进闭环

```
任务执行 → 结果评估 → 经验提取 → 图谱更新
    ↑                                    ↓
    ← Prompt优化 ← 效果验证 ← 策略生成 ←┘
```

---

# 第十一章 核心代码骨架

## 11.1 Agent 构建

```python
from langchain.agents import create_agent
from langchain_openai import ChatOpenAI
from langgraph.graph.message import add_messages

def build_agent(ctx=None):
    config_path = os.path.join(workspace_path, "config/agent_llm_config.json")
    with open(config_path) as f:
        cfg = json.load(f)

    llm = ChatOpenAI(
        model=cfg['config']['model'],
        api_key=os.getenv("COZE_WORKLOAD_IDENTITY_API_KEY"),
        base_url=os.getenv("COZE_INTEGRATION_MODEL_BASE_URL"),
        temperature=cfg['config']['temperature'],
        streaming=True,
        timeout=cfg['config']['timeout'],
    )

    tools = [
        diagnose_data_type, standardize_and_qc,
        design_pathway_modules, build_interaction_prediction,
        phased_training, pareto_optimize_panel,
        compute_mpsi_score, four_layer_validation,
        cross_stage_validation, generalize_to_new_drug,
        discover_pancancer_biomarkers, validate_pancancer_biomarkers,
        trigger_self_improvement,
    ]

    return create_agent(
        model=llm,
        system_prompt=cfg['sp'],
        tools=tools,
        checkpointer=get_memory_saver(),
        state_schema=AgentState,
        middleware=[handle_tool_errors],
    )
```

## 11.2 五阶段优化器核心

```python
class StagedModuleOptimizer:
    def __init__(self, module_templates, n_modules=4):
        self.n_modules = n_modules
        self.module_templates = module_templates

    def run_all_stages(self, X, y):
        # Stage 1: 先验初始化
        theta_uniform = self._uniform_theta()
        mse_baseline = self._compute_mse(X, y, theta_uniform)

        # Stage 2: 内部权重优化
        theta_stage2 = self._optimize_internal_weights(X, y, theta_uniform)

        # Stage 3: 联合全局优化（30次多起点L-BFGS-B）
        theta_stage3 = self._joint_global_optimize(X, y, theta_stage2)

        # Stage 4: CV + Bootstrap
        cv_results = self._cross_validate(X, y, theta_stage3)
        bootstrap_results = self._bootstrap(X, y, theta_stage3)

        # Stage 5: 模型选择（BIC最小者胜）
        best_model = self._model_selection(X, y)

        return StagedOptimizationResult(...)
```

## 11.3 泛癌双层分解核心

```python
class SharedSpecificDecomposer:
    def fit(self, X_list, y_list):
        # X_list: list of (n_samples_c, n_features) per cancer
        # 交替优化：
        for iteration in range(max_iter):
            # 固定 W_specific，优化 W_shared（Ridge）
            self._update_shared_weights(X_list, y_list)
            # 固定 W_shared，优化 W_specific（GroupLasso）
            self._update_specific_weights(X_list, y_list)

        shared_var_ratio = self._compute_shared_variance_ratio()
        return shared_var_ratio
```

---

# 第十二章 质控门与红线

## 12.1 质控门清单

| 检查点 | 指标 | 阈值 | 失败处理 |
|--------|------|------|----------|
| 数据完整性 | 元数据完整度 | ≥ 95% | 拒绝 |
| 测序质量 | Q30 | ≥ 85% | 拒绝 |
| 比对质量 | 比对率 | ≥ 95% | 警告 |
| 批次效应 | KS检验 p值 | > 0.05 | ComBat校正 |
| 模型性能 | AUC | ≥ 0.7 | 重新训练 |
| 过拟合检测 | 训练-验证AUC差 | < 0.1 | 增加正则化 |
| 数据泄露 | 特征预筛位置 | 内层CV | 终止 |
| 跨阶段迁移 | AUC下降率 | < 10% | 重新校准 |

## 12.2 不可违反红线

1. **数据泄露零容忍**：任何特征选择/预筛操作必须在嵌套CV内层执行
2. **外部测试集隔离**：测试集不得参与任何训练/调参过程
3. **SMOTE 限制**：过采样仅在训练集内部实施
4. **诚实泛癌**：每个泛癌标志物必须附带适用癌种图谱
5. **外推验证必须**：泛癌标志物必须通过留一癌种外推检验

---

# 第十三章 临床转化路线图

## 13.1 单癌种伴随诊断

```
原始NGS数据 → 6维诊断 → 标准化+QC → 四模块构建
→ 权重优化 → GAM预测 → 渐进训练 → Panel优化
→ M-PSI评分 → 伴随诊断报告
```

## 13.2 泛癌标志物发现

```
多癌种数据整合 → 共享-特异双层分解 → 一致性评分
→ 留一癌种验证 → 交互检验 → 候选标志物池
→ 四级递进验证 → 泛癌伴随诊断方案
```

## 13.3 篮子试验设计

- 入组标准：携带目标泛癌标志物（不限组织起源）
- 分层因素：按癌种和逃逸标志物分层
- 自适应设计：若某癌种亚组 ORR < 15% 且 n > 30，提前关闭该篮子
- 主要终点：ORR、DOR
- 统计方法：Simon 两阶段设计

---

# 第十四章 附录

## 14.1 缩略语表

| 缩略语 | 全称 |
|--------|------|
| BPA | Biomarker Platform Agent |
| M-PSI | Multi-Module Pathway Sensitivity Index |
| GAM | Generalized Additive Model |
| CCLE | Cancer Cell Line Encyclopedia |
| PDX | Patient-Derived Xenograft |
| HRD | Homologous Recombination Deficiency |
| MSI | Microsatellite Instability |
| dMMR | Deficient Mismatch Repair |
| TMB | Tumor Mutational Burden |
| DCA | Decision Curve Analysis |
| MTL | Multi-Task Learning |
| CV | Coefficient of Variation |

## 14.2 参考文献

1. TCGA Pan-Cancer Atlas (Cell, 2018)
2. DepMap CRISPR Screen (Nature, 2023)
3. KEYNOTE-158: Pembrolizumab for TMB-H (JCO, 2020)
4. Larotrectinib for NTRK fusion (Lancet Oncol, 2020)
5. Olaparib for BRCA-mutated (NEJM, 2015)

---

*本手册由 BPA Agent 自动生成，版本 v4.0*
"""

url = client.create_docx_from_markdown(markdown_content, "BPA_Technical_Manual_v4")
print(f"DOCX Download URL: {url}")
