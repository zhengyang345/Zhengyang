"""BPA 输出架构 — 三层输出模型定义

基于深化设计 VI 文档实现：
- Layer 1: 数据对象层 (Pydantic 模型)
- Layer 2: 输出单元层 (SDO/SRO/DSO/KSO)
- Layer 3: 报告交付层 (4类受众报告)

四类输出单元:
- SDO (Step Data Output): 中间数据产物
- SRO (Step Result Output): 步骤最终结果
- DSO (Decision Support Output): 临床决策支持
- KSO (Knowledge Summary Output): 知识总结
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime
from enum import Enum
from typing import Any, Dict, List, Optional, Union

from pydantic import BaseModel, Field, validator


# ============================================================
# 基础枚举
# ============================================================

class OutputClass(str, Enum):
    """输出单元类别"""
    SDO = "SDO"  # Step Data Output - 中间数据
    SRO = "SRO"  # Step Result Output - 步骤结果
    DSO = "DSO"  # Decision Support Output - 决策支持
    KSO = "KSO"  # Knowledge Summary Output - 知识总结


class PipelineStep(str, Enum):
    """流水线步骤"""
    STEP0_DIAGNOSIS = "step0_data_diagnosis"
    STEP1_STANDARDIZE = "step1_standardize_qc"
    STEP2_MODULES = "step2_module_design"
    STEP3_GAM = "step3_gam_prediction"
    STEP4_TRAINING = "step4_phased_training"
    STEP5_PARETO = "step5_pareto_mpsi"


class ReportType(str, Enum):
    """报告类型"""
    TECHNICAL = "technical"      # 技术报告 (数据科学家)
    BIOLOGY = "biology"          # 生物学报告 (生物学家)
    CLINICAL = "clinical"        # 临床报告 (临床医生)
    REGULATORY = "regulatory"    # 监管报告 (FDA/NMPA)


class QualityGrade(str, Enum):
    """质量等级"""
    A = "A"  # OQS >= 0.90, 可直接提交
    B = "B"  # OQS >= 0.75, 需小幅修正
    C = "C"  # OQS >= 0.60, 需显著修正
    D = "D"  # OQS < 0.60, 需重新分析


# ============================================================
# Layer 1: 各步骤数据模型
# ============================================================

class Step0DataDiagnosis(BaseModel):
    """Step 0: 数据类型诊断结果"""
    data_type: str = Field(..., description="数据类型 (WES/RNA-seq/Panel)")
    sparsity: float = Field(..., ge=0, le=1, description="稀疏度")
    distribution: str = Field(..., description="分布特征")
    collinearity_condition_number: float = Field(..., gt=0, description="共线性条件数")
    feature_count: int = Field(..., gt=0, description="特征数量")
    feature_tier: str = Field(..., description="特征量级 (low/medium/high)")
    sample_size: int = Field(..., gt=0, description="样本量")
    sample_tier: str = Field(..., description="样本量级 (small/medium/large)")
    data_modality: Dict[str, bool] = Field(default_factory=dict, description="数据模态可用性")
    routing: Dict[str, str] = Field(default_factory=dict, description="路由方案")
    warnings: List[str] = Field(default_factory=list, description="警告信息")


class Step1StandardizeQC(BaseModel):
    """Step 1: 标准化与质控结果"""
    quality_gate: str = Field(..., description="质控门结果 (PASS/FAIL)")
    missing_rate: float = Field(..., ge=0, le=1, description="缺失率")
    q30: float = Field(..., ge=0, le=1, description="Q30测序质量")
    alignment_rate: float = Field(..., ge=0, le=1, description="比对率")
    batch_correction: str = Field(..., description="批次校正方法")
    batch_ks_p_value: Optional[float] = Field(None, description="批次KS检验p值")
    standardization_methods: Dict[str, str] = Field(default_factory=dict, description="标准化方法")


class Step2ModuleDesign(BaseModel):
    """Step 2: 四模块构建结果"""
    modules: Dict[str, Any] = Field(..., description="四模块定义与权重")
    optimization_stages: Dict[str, Any] = Field(default_factory=dict, description="五阶段优化结果")
    r2: Optional[float] = Field(None, description="模型R²")
    cv_r2: Optional[float] = Field(None, description="交叉验证R²")
    n_samples: int = Field(..., gt=0, description="训练样本数")
    selected_model: str = Field("linear_with_interaction", description="选定模型")


class Step3GAMPrediction(BaseModel):
    """Step 3: GAM交互预测结果"""
    model_type: str = Field(..., description="模型类型")
    formula: str = Field(..., description="模型公式")
    coefficients: Dict[str, float] = Field(..., description="模型系数")
    model_metrics: Dict[str, float] = Field(..., description="模型性能指标")
    gam_splines: Optional[Dict[str, Any]] = Field(None, description="GAM样条参数")
    interaction_selection: Optional[Dict[str, Any]] = Field(None, description="交互项选择")
    sample_size_adaptation: Optional[Dict[str, Any]] = Field(None, description="样本量自适应策略")


class Step4PhasedTraining(BaseModel):
    """Step 4: 三阶段渐进训练结果"""
    phase_i: Dict[str, Any] = Field(..., description="Phase I (CCLE) 结果")
    phase_ii: Dict[str, Any] = Field(..., description="Phase II (PDX) 结果")
    phase_iii: Dict[str, Any] = Field(..., description="Phase III (临床) 结果")
    data_leakage_protection: Dict[str, bool] = Field(default_factory=dict, description="数据泄露防护检查")
    cross_stage_transfer: Optional[Dict[str, Any]] = Field(None, description="跨阶段迁移性能")


class Step5ParetoMPSI(BaseModel):
    """Step 5: 帕累托优化与M-PSI结果"""
    pareto_front: List[Dict[str, Any]] = Field(default_factory=list, description="帕累托前沿")
    recommended_panel: Dict[str, Any] = Field(..., description="推荐Panel")
    mpsi_result: Dict[str, Any] = Field(..., description="M-PSI评分结果")
    cancer_type: str = Field(..., description="癌种")
    n_genes: int = Field(..., gt=0, description="Panel基因数")


# ============================================================
# Layer 2: 输出单元 (Output Unit)
# ============================================================

class OutputMetadata(BaseModel):
    """输出物溯源元数据"""
    ou_id: str = Field(..., description="输出单元唯一ID")
    task_id: str = Field(..., description="任务ID")
    run_id: str = Field(default="", description="运行ID")
    created_at: str = Field(default_factory=lambda: datetime.utcnow().isoformat(), description="创建时间")
    pipeline_version: str = Field(default="4.0.0", description="BPA版本号")
    schema_version: str = Field(default="1.0", description="Schema版本")

    # 数据溯源
    input_data_hashes: Dict[str, str] = Field(default_factory=dict, description="输入数据哈希")
    input_data_versions: Dict[str, str] = Field(default_factory=dict, description="输入数据版本")

    # 模型溯源
    model_version: str = Field(default="", description="模型版本")
    random_seed: int = Field(default=42, description="随机种子")

    # 计算溯源
    upstream_ou_ids: List[str] = Field(default_factory=list, description="上游依赖OU ID")

    # 质量标记
    quality_flags: List[Dict[str, Any]] = Field(default_factory=list, description="质量标记")
    oqs_score: Optional[float] = Field(None, description="输出质量评分")
    oqs_grade: Optional[str] = Field(None, description="质量等级")


class OutputUnit(BaseModel):
    """输出单元 — BPA 输出的最小可管理粒度

    每个 OutputUnit 包含:
    - 元数据 (metadata): 溯源、版本、质量标记
    - 内容 (content): 实际数据
    - 分类 (output_class): SDO/SRO/DSO/KSO
    - 流水线步骤 (pipeline_step): 对应的步骤
    """
    ou_id: str = Field(..., description="输出单元唯一ID")
    output_class: OutputClass = Field(..., description="输出类别")
    pipeline_step: PipelineStep = Field(..., description="流水线步骤")
    content: Dict[str, Any] = Field(..., description="输出内容")
    metadata: OutputMetadata = Field(..., description="溯源元数据")
    description: str = Field(default="", description="人类可读描述")
    references: List[str] = Field(default_factory=list, description="关联参考文献ID")

    def content_hash(self) -> str:
        """计算内容哈希"""
        content_str = json.dumps(self.content, sort_keys=True, ensure_ascii=False)
        return f"sha256:{hashlib.sha256(content_str.encode()).hexdigest()[:16]}"


# ============================================================
# Layer 3: 报告交付模型
# ============================================================

class ReportRequest(BaseModel):
    """报告生成请求"""
    task_id: str = Field(..., description="任务ID")
    report_type: ReportType = Field(..., description="报告类型")
    output_format: str = Field(default="markdown", description="输出格式 (markdown/pdf/docx)")
    include_references: bool = Field(default=True, description="是否包含参考文献")
    include_limitations: bool = Field(default=True, description="是否包含局限性声明")
    target_audience: Optional[str] = Field(None, description="目标受众描述")


class ReportOutput(BaseModel):
    """报告输出"""
    report_id: str = Field(..., description="报告ID")
    task_id: str = Field(..., description="任务ID")
    report_type: ReportType = Field(..., description="报告类型")
    content: str = Field(..., description="报告内容")
    generated_at: str = Field(default_factory=lambda: datetime.utcnow().isoformat())
    oqs_score: Optional[float] = Field(None, description="输出质量评分")
    n_references: int = Field(default=0, description="参考文献数量")
    regulatory_compliance: Optional[Dict[str, Any]] = Field(None, description="监管合规状态")


# ============================================================
# 输出质量评分 (OQS)
# ============================================================

class OutputQualityScore(BaseModel):
    """输出质量评分模型

    OQS = α1*Q_schema + α2*Q_stat + α3*Q_clin + α4*Q_reg
    α = (0.15, 0.25, 0.30, 0.30)
    """
    q_schema: float = Field(..., ge=0, le=1, description="Schema验证通过率")
    q_stat: float = Field(..., ge=0, le=1, description="统计一致性得分")
    q_clin: float = Field(..., ge=0, le=1, description="临床合理性得分")
    q_reg: float = Field(..., ge=0, le=1, description="监管合规率")

    # 权重
    alpha_schema: float = Field(default=0.15)
    alpha_stat: float = Field(default=0.25)
    alpha_clin: float = Field(default=0.30)
    alpha_reg: float = Field(default=0.30)

    @property
    def oqs(self) -> float:
        """计算综合OQS"""
        return (
            self.alpha_schema * self.q_schema
            + self.alpha_stat * self.q_stat
            + self.alpha_clin * self.q_clin
            + self.alpha_reg * self.q_reg
        )

    @property
    def grade(self) -> QualityGrade:
        """根据OQS确定质量等级"""
        score = self.oqs
        if score >= 0.90:
            return QualityGrade.A
        elif score >= 0.75:
            return QualityGrade.B
        elif score >= 0.60:
            return QualityGrade.C
        else:
            return QualityGrade.D

    def to_dict(self) -> dict:
        return {
            "oqs_score": round(self.oqs, 4),
            "oqs_grade": self.grade.value,
            "components": {
                "q_schema": round(self.q_schema, 4),
                "q_stat": round(self.q_stat, 4),
                "q_clin": round(self.q_clin, 4),
                "q_reg": round(self.q_reg, 4),
            },
            "weights": {
                "alpha_schema": self.alpha_schema,
                "alpha_stat": self.alpha_stat,
                "alpha_clin": self.alpha_clin,
                "alpha_reg": self.alpha_reg,
            }
        }
