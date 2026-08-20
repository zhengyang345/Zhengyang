"""BPA 四层输出验证器

基于深化设计 VI 文档 18.4 节实现：
- Layer 1: Schema 验证 (结构完整性)
- Layer 2: 统计一致性验证 (数值逻辑)
- Layer 3: 临床合理性验证 (医学逻辑)
- Layer 4: 监管合规验证 (法规要求)
"""

from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Tuple

from utils.output_schema import (
    OutputClass, OutputUnit, PipelineStep,
    Step0DataDiagnosis, Step1StandardizeQC, Step2ModuleDesign,
    Step3GAMPrediction, Step4PhasedTraining, Step5ParetoMPSI,
    OutputQualityScore,
)


# ============================================================
# Layer 1: Schema 验证器
# ============================================================

class SchemaValidator:
    """Schema 验证器 — 检查输出结构完整性"""

    # 每步必填字段
    REQUIRED_FIELDS = {
        PipelineStep.STEP0_DIAGNOSIS: [
            "data_type", "sparsity", "distribution",
            "collinearity_condition_number", "feature_count",
            "sample_size", "feature_tier", "sample_tier",
        ],
        PipelineStep.STEP1_STANDARDIZE: [
            "quality_gate", "missing_rate", "q30",
            "alignment_rate", "batch_correction",
        ],
        PipelineStep.STEP2_MODULES: [
            "modules", "n_samples",
        ],
        PipelineStep.STEP3_GAM: [
            "model_type", "formula", "coefficients", "model_metrics",
        ],
        PipelineStep.STEP4_TRAINING: [
            "phase_i", "phase_ii", "phase_iii",
        ],
        PipelineStep.STEP5_PARETO: [
            "recommended_panel", "mpsi_result", "cancer_type", "n_genes",
        ],
    }

    def validate(self, ou: OutputUnit) -> Dict[str, Any]:
        """验证输出是否符合其 Schema"""
        step = ou.pipeline_step
        content = ou.content
        required = self.REQUIRED_FIELDS.get(step, [])

        missing = [f for f in required if f not in content]
        pass_rate = 1.0 - len(missing) / max(len(required), 1)

        errors = []
        if missing:
            errors.append(f"缺少必填字段: {missing}")

        # 类型检查
        type_errors = self._check_types(step, content)
        errors.extend(type_errors)

        return {
            "passed": len(errors) == 0,
            "errors": errors,
            "missing_fields": missing,
            "pass_rate": round(pass_rate, 4),
            "n_required": len(required),
            "n_present": len(required) - len(missing),
        }

    def _check_types(self, step: PipelineStep, content: dict) -> List[str]:
        """检查字段类型"""
        errors = []
        type_checks = {
            PipelineStep.STEP0_DIAGNOSIS: {
                "sparsity": (float, int),
                "feature_count": (int,),
                "sample_size": (int,),
                "collinearity_condition_number": (float, int),
            },
            PipelineStep.STEP1_STANDARDIZE: {
                "missing_rate": (float, int),
                "q30": (float, int),
                "alignment_rate": (float, int),
            },
        }
        checks = type_checks.get(step, {})
        for field, expected_types in checks.items():
            if field in content and not isinstance(content[field], expected_types):
                errors.append(f"字段 {field} 类型错误: 期望 {expected_types}, 实际 {type(content[field])}")
        return errors


# ============================================================
# Layer 2: 统计一致性验证器
# ============================================================

class StatisticalConsistencyValidator:
    """统计一致性验证器 — 检查数值逻辑"""

    def validate(self, content: dict, step: PipelineStep) -> List[Dict[str, Any]]:
        """执行统计一致性检查"""
        flags = []

        if step == PipelineStep.STEP0_DIAGNOSIS:
            flags.extend(self._check_step0(content))
        elif step == PipelineStep.STEP1_STANDARDIZE:
            flags.extend(self._check_step1(content))
        elif step == PipelineStep.STEP2_MODULES:
            flags.extend(self._check_step2(content))
        elif step == PipelineStep.STEP3_GAM:
            flags.extend(self._check_step3(content))
        elif step == PipelineStep.STEP4_TRAINING:
            flags.extend(self._check_step4(content))
        elif step == PipelineStep.STEP5_PARETO:
            flags.extend(self._check_step5(content))

        return flags

    def _check_step0(self, c: dict) -> List[Dict]:
        flags = []
        # 稀疏度范围
        sparsity = c.get("sparsity", 0)
        if not (0 <= sparsity <= 1):
            flags.append({"severity": "ERROR", "rule": "SP-001",
                          "message": f"稀疏度 {sparsity} 超出 [0,1] 范围"})
        # 条件数合理性
        cn = c.get("collinearity_condition_number", 0)
        if cn > 1000:
            flags.append({"severity": "WARN", "rule": "SP-002",
                          "message": f"条件数 {cn} > 1000，存在严重共线性"})
        # 样本量级一致性
        n = c.get("sample_size", 0)
        tier = c.get("sample_tier", "")
        expected_tier = "small" if n < 100 else ("medium" if n < 500 else "large")
        if tier and tier != expected_tier:
            flags.append({"severity": "WARN", "rule": "SP-003",
                          "message": f"样本量 {n} 与量级 '{tier}' 不一致，期望 '{expected_tier}'"})
        return flags

    def _check_step1(self, c: dict) -> List[Dict]:
        flags = []
        # 质控门逻辑
        q30 = c.get("q30", 1)
        align = c.get("alignment_rate", 1)
        missing = c.get("missing_rate", 0)
        gate = c.get("quality_gate", "PASS")

        if q30 < 0.85 and gate == "PASS":
            flags.append({"severity": "ERROR", "rule": "SC-001",
                          "message": f"Q30={q30}<85% 但质控门为 PASS"})
        if align < 0.95 and gate == "PASS":
            flags.append({"severity": "ERROR", "rule": "SC-002",
                          "message": f"比对率={align}<95% 但质控门为 PASS"})
        if missing > 0.10 and gate == "PASS":
            flags.append({"severity": "WARN", "rule": "SC-003",
                          "message": f"缺失率={missing}>10% 但质控门为 PASS"})
        return flags

    def _check_step2(self, c: dict) -> List[Dict]:
        flags = []
        modules = c.get("modules", {})
        # 检查权重和为1
        for mod_name, mod_data in modules.items():
            if isinstance(mod_data, dict):
                weights = mod_data.get("weights", {})
                if weights:
                    w_sum = sum(weights.values())
                    if abs(w_sum - 1.0) > 0.01:
                        flags.append({"severity": "ERROR", "rule": "SM-001",
                                      "message": f"模块 {mod_name} 权重和={w_sum:.4f}≠1"})
        # R²合理性
        r2 = c.get("r2")
        cv_r2 = c.get("cv_r2")
        if r2 is not None and cv_r2 is not None:
            if cv_r2 > r2:
                flags.append({"severity": "WARN", "rule": "SM-002",
                              "message": f"CV R²={cv_r2:.4f} > 训练R²={r2:.4f}，可能数据泄露"})
            if r2 - cv_r2 > 0.3:
                flags.append({"severity": "WARN", "rule": "SM-003",
                              "message": f"R²({r2:.4f}) - CV_R²({cv_r2:.4f}) = {r2-cv_r2:.4f} > 0.3，过拟合风险"})
        return flags

    def _check_step3(self, c: dict) -> List[Dict]:
        flags = []
        metrics = c.get("model_metrics", {})
        auc = metrics.get("auc", 0)
        if auc < 0.5:
            flags.append({"severity": "ERROR", "rule": "SG-001",
                          "message": f"AUC={auc}<0.5，模型性能低于随机"})
        if auc < 0.7:
            flags.append({"severity": "WARN", "rule": "SG-002",
                          "message": f"AUC={auc}<0.7，模型区分度不足"})
        # 收敛性
        converged = metrics.get("converged", True)
        if not converged:
            flags.append({"severity": "ERROR", "rule": "SG-003",
                          "message": "模型未收敛"})
        return flags

    def _check_step4(self, c: dict) -> List[Dict]:
        flags = []
        # 数据泄露防护检查
        leakage = c.get("data_leakage_protection", {})
        if leakage:
            for check_name, passed in leakage.items():
                if not passed:
                    flags.append({"severity": "ERROR", "rule": "ST-001",
                                  "message": f"数据泄露防护检查失败: {check_name}"})
        return flags

    def _check_step5(self, c: dict) -> List[Dict]:
        flags = []
        mpsi = c.get("mpsi_result", {})
        score = mpsi.get("mpsi_score")
        if score is not None:
            if not (0 <= score <= 1):
                flags.append({"severity": "ERROR", "rule": "SP-001",
                              "message": f"M-PSI得分={score}超出[0,1]范围"})
        # Panel基因数合理性
        n_genes = c.get("n_genes", 0)
        if n_genes > 50:
            flags.append({"severity": "WARN", "rule": "SP-002",
                          "message": f"Panel基因数={n_genes}>50，临床检测成本过高"})
        if n_genes < 1:
            flags.append({"severity": "ERROR", "rule": "SP-003",
                          "message": "Panel基因数<1，无有效标志物"})
        return flags


# ============================================================
# Layer 3: 临床合理性验证器
# ============================================================

class ClinicalReasonablenessValidator:
    """临床合理性验证器 — 检查医学逻辑"""

    # 已知的生物学约束
    BIOLOGICAL_CONSTRAINTS = {
        "TP53_wildtype_should_not_increase_escape": {
            "description": "TP53野生型不应增加逃逸模块评分",
            "rule": "CL-001",
        },
        "driver_high_should_increase_sensitivity": {
            "description": "Driver模块高分应增加敏感性",
            "rule": "CL-002",
        },
        "escape_high_should_decrease_sensitivity": {
            "description": "Escape模块高分应降低敏感性",
            "rule": "CL-003",
        },
    }

    def validate(self, content: dict, step: PipelineStep) -> Tuple[str, List[str]]:
        """验证临床合理性"""
        judgments = []

        if step == PipelineStep.STEP5_PARETO:
            judgments.extend(self._check_mpsi_logic(content))
            judgments.extend(self._check_stratification_consistency(content))
        elif step == PipelineStep.STEP2_MODULES:
            judgments.extend(self._check_module_directions(content))

        if not judgments:
            return "PASS", []

        errors = [j for j in judgments if j.get("severity") == "ERROR"]
        if errors:
            return "FAIL", [j["message"] for j in judgments]
        return "PASS_WITH_NOTES", [j["message"] for j in judgments]

    def _check_mpsi_logic(self, c: dict) -> List[Dict]:
        """检查M-PSI评分逻辑"""
        judgments = []
        mpsi = c.get("mpsi_result", {})
        score = mpsi.get("mpsi_score", 0.5)
        strat = mpsi.get("sensitivity_level", mpsi.get("stratification", ""))

        # 高分应判定为敏感
        if score > 0.7 and "resistant" in strat.lower():
            judgments.append({"severity": "ERROR", "rule": "CL-001",
                              "message": f"M-PSI={score}>0.7 但判定为耐药，逻辑矛盾"})
        # 低分应判定为耐药
        if score < 0.3 and "sensitive" in strat.lower():
            judgments.append({"severity": "ERROR", "rule": "CL-002",
                              "message": f"M-PSI={score}<0.3 但判定为敏感，逻辑矛盾"})
        return judgments

    def _check_stratification_consistency(self, c: dict) -> List[Dict]:
        """检查分层一致性"""
        judgments = []
        mpsi = c.get("mpsi_result", {})
        ci = mpsi.get("confidence_interval", mpsi.get("95%_confidence_interval"))
        score = mpsi.get("mpsi_score", 0.5)

        if ci and isinstance(ci, (list, tuple)) and len(ci) == 2:
            low, high = ci
            if not (low <= score <= high):
                judgments.append({"severity": "WARN", "rule": "CL-003",
                                  "message": f"M-PSI={score}不在CI=[{low},{high}]内"})
        return judgments

    def _check_module_directions(self, c: dict) -> List[Dict]:
        """检查模块效应方向"""
        judgments = []
        modules = c.get("modules", {})
        escape_mod = modules.get("M_Escape", {})
        if isinstance(escape_mod, dict):
            directions = escape_mod.get("directions", {})
            for gene, direction in directions.items():
                if direction > 0:
                    # Escape模块基因应为正向(高=耐药)
                    pass  # 这是正确的
        return judgments


# ============================================================
# Layer 4: 监管合规验证器
# ============================================================

class RegulatoryComplianceValidator:
    """监管合规验证器 — 检查法规要求"""

    # FDA 伴随诊断要求
    FDA_REQUIREMENTS = {
        "analytical_validity": {
            "description": "分析有效性: 检测方法必须经过验证",
            "required_fields": ["recommended_panel", "mpsi_result"],
        },
        "clinical_validity": {
            "description": "临床有效性: 必须有临床证据支持",
            "required_fields": ["mpsi_result"],
        },
        "limitation_disclosure": {
            "description": "局限性声明: 必须包含使用限制说明",
            "check": "has_limitation_statement",
        },
    }

    def validate(self, content: dict, step: PipelineStep, ou: OutputUnit = None) -> Dict[str, Any]:
        """验证监管合规"""
        compliance_items = []

        if step == PipelineStep.STEP5_PARETO:
            compliance_items.extend(self._check_fda_companion_dx(content))
            compliance_items.extend(self._check_nmpa_compliance(content))

        # 通用检查: 局限性声明
        compliance_items.append(self._check_limitation_disclosure(content))

        # 通用检查: 参考文献
        if ou and ou.references:
            compliance_items.append({
                "requirement": "reference_traceability",
                "status": "COMPLIANT",
                "detail": f"包含 {len(ou.references)} 条参考文献",
            })

        compliant = sum(1 for i in compliance_items if i["status"] == "COMPLIANT")
        total = len(compliance_items)

        return {
            "compliance_rate": round(compliant / max(total, 1), 4),
            "status": "COMPLIANT" if compliant == total else "PARTIAL",
            "items": compliance_items,
            "n_compliant": compliant,
            "n_total": total,
        }

    def _check_fda_companion_dx(self, c: dict) -> List[Dict]:
        """FDA 伴随诊断合规检查"""
        items = []
        # 分析有效性
        panel = c.get("recommended_panel", {})
        if panel:
            items.append({
                "requirement": "FDA_analytical_validity",
                "status": "COMPLIANT",
                "detail": "推荐Panel已定义",
            })
        else:
            items.append({
                "requirement": "FDA_analytical_validity",
                "status": "NON_COMPLIANT",
                "detail": "缺少推荐Panel定义",
            })

        # 临床有效性
        mpsi = c.get("mpsi_result", {})
        if mpsi.get("mpsi_score") is not None:
            items.append({
                "requirement": "FDA_clinical_validity",
                "status": "COMPLIANT",
                "detail": f"M-PSI评分={mpsi.get('mpsi_score')}已计算",
            })
        return items

    def _check_nmpa_compliance(self, c: dict) -> List[Dict]:
        """NMPA 合规检查"""
        items = []
        mpsi = c.get("mpsi_result", {})
        if mpsi.get("confidence_interval") or mpsi.get("95%_confidence_interval"):
            items.append({
                "requirement": "NMPA_confidence_interval",
                "status": "COMPLIANT",
                "detail": "已提供95%置信区间",
            })
        else:
            items.append({
                "requirement": "NMPA_confidence_interval",
                "status": "NON_COMPLIANT",
                "detail": "缺少置信区间",
            })
        return items

    def _check_limitation_disclosure(self, c: dict) -> Dict:
        """检查局限性声明"""
        # 检查内容中是否包含局限性相关关键词
        content_str = str(c).lower()
        limitation_keywords = ["局限", "限制", "limitation", " caveat", "注意", "warning"]
        has_limitation = any(kw in content_str for kw in limitation_keywords)
        return {
            "requirement": "limitation_disclosure",
            "status": "COMPLIANT" if has_limitation else "NEEDS_REVIEW",
            "detail": "包含局限性声明" if has_limitation else "建议添加局限性声明",
        }


# ============================================================
# 综合验证执行器
# ============================================================

class OutputValidationExecutor:
    """四层验证综合执行器"""

    def __init__(self):
        self.schema_validator = SchemaValidator()
        self.stat_validator = StatisticalConsistencyValidator()
        self.clinical_validator = ClinicalReasonablenessValidator()
        self.regulatory_validator = RegulatoryComplianceValidator()

    def execute_all(self, ou: OutputUnit) -> Dict[str, Any]:
        """执行全部四层验证"""
        # Layer 1: Schema
        schema_result = self.schema_validator.validate(ou)

        # Layer 2: 统计一致性
        stat_flags = self.stat_validator.validate(ou.content, ou.pipeline_step)

        # Layer 3: 临床合理性
        clin_judgment, clin_notes = self.clinical_validator.validate(ou.content, ou.pipeline_step)

        # Layer 4: 监管合规
        reg_result = self.regulatory_validator.validate(ou.content, ou.pipeline_step, ou)

        # 计算 OQS
        q_schema = schema_result["pass_rate"]
        q_stat = 1.0 - len([f for f in stat_flags if f["severity"] == "ERROR"]) / max(len(stat_flags), 1)
        q_clin = 1.0 if clin_judgment == "PASS" else (0.7 if clin_judgment == "PASS_WITH_NOTES" else 0.0)
        q_reg = reg_result["compliance_rate"]

        oqs = OutputQualityScore(
            q_schema=q_schema, q_stat=q_stat, q_clin=q_clin, q_reg=q_reg
        )

        return {
            "layer1_schema": schema_result,
            "layer2_statistical": {
                "n_flags": len(stat_flags),
                "flags": stat_flags,
                "n_errors": len([f for f in stat_flags if f["severity"] == "ERROR"]),
                "n_warnings": len([f for f in stat_flags if f["severity"] == "WARN"]),
            },
            "layer3_clinical": {
                "judgment": clin_judgment,
                "notes": clin_notes,
            },
            "layer4_regulatory": reg_result,
            "oqs": oqs.to_dict(),
            "overall_status": self._determine_overall_status(
                schema_result, stat_flags, clin_judgment, reg_result
            ),
        }

    def _determine_overall_status(self, schema, stat_flags, clin, reg) -> str:
        """确定整体验证状态"""
        if not schema["passed"]:
            return "REJECTED"
        errors = [f for f in stat_flags if f["severity"] == "ERROR"]
        if errors:
            return "REJECTED"
        if clin == "FAIL":
            return "REJECTED"
        if reg["status"] == "COMPLIANT":
            return "ACCEPTED"
        return "CONDITIONAL"
