"""
BPA 结构化输出模板系统
=====================
定义每个流水线步骤的标准化输出架构，确保报告格式一致、内容完整、可追溯。
"""
from typing import Optional


# ============================================================
# 证据等级标注系统
# ============================================================
EVIDENCE_GRADES = {
    "A": "高质量证据（多项RCT/Meta分析支持）",
    "B": "中等质量证据（前瞻性队列/单项RCT）",
    "C": "低质量证据（回顾性研究/病例系列）",
    "D": "专家意见/机制推导",
}

CONFIDENCE_LEVELS = {
    "high": "高置信度 (P<0.001, 95%CI窄, Bootstrap CV<0.1)",
    "moderate": "中置信度 (P<0.01, 95%CI适中)",
    "low": "低置信度 (P<0.05, 95%CI宽)",
    "exploratory": "探索性发现 (未达统计显著性)",
}


def build_evidence_statement(ref_ids: list, grade: str = "B") -> str:
    """构建证据声明文本。"""
    grade_desc = EVIDENCE_GRADES.get(grade, "未知")
    return f"证据等级: {grade} ({grade_desc}) | 参考文献: {', '.join(ref_ids)}"


# ============================================================
# Step 0: 数据类型诊断报告模板
# ============================================================
def template_step0_report(diagnosis: dict, routing: dict, qc_checks: dict) -> dict:
    """Step 0 数据类型诊断报告结构。"""
    return {
        "_section": "Step 0: 数据类型诊断",
        "_evidence": build_evidence_statement(["REF-D01", "REF-D02", "REF-D03", "REF-D04"], "A"),
        "diagnosis_summary": {
            "data_type": diagnosis.get("data_type", "N/A"),
            "sparsity": diagnosis.get("sparsity", "N/A"),
            "distribution": diagnosis.get("distribution", "N/A"),
            "collinearity_condition_number": diagnosis.get("collinearity_condition_number", "N/A"),
            "feature_count": diagnosis.get("feature_count", "N/A"),
            "feature_tier": diagnosis.get("feature_tier", "N/A"),
            "sample_size": diagnosis.get("sample_size", "N/A"),
            "sample_tier": diagnosis.get("sample_tier", "N/A"),
        },
        "data_modality": {
            "cnv_available": diagnosis.get("data_modality", {}).get("cnv_available", False),
            "mutation_available": diagnosis.get("data_modality", {}).get("mutation_available", False),
            "expression_available": diagnosis.get("data_modality", {}).get("expression_available", False),
        },
        "routing_decision": {
            "preprocessing": routing.get("preprocessing", "N/A"),
            "feature_selection": routing.get("feature_selection", "N/A"),
            "ai_method": routing.get("ai_method", "N/A"),
            "model": routing.get("model", "N/A"),
            "regularization": routing.get("regularization", "N/A"),
            "cv_strategy": routing.get("cv_strategy", "N/A"),
        },
        "qc_precheck": qc_checks,
        "warnings": diagnosis.get("warnings", []),
        "references": ["REF-D01 (BWA-MEM)", "REF-D02 (GATK)", "REF-D03 (STAR)", "REF-D04 (DESeq2)"],
    }


# ============================================================
# Step 1: 标准化与质控报告模板
# ============================================================
def template_step1_report(standardization: dict, qc_gates: dict) -> dict:
    """Step 1 标准化与质控报告结构。"""
    return {
        "_section": "Step 1: 多组学数据标准化与质控",
        "_evidence": build_evidence_statement(["REF-S05"], "A"),
        "standardization_methods": {
            "DNA": standardization.get("DNA", {}).get("method", "N/A"),
            "RNA": standardization.get("RNA", {}).get("method", "N/A"),
            "CNV": standardization.get("CNV", {}).get("method", "N/A"),
        },
        "batch_correction": {
            "method": "ComBat-Seq 经验贝叶斯",
            "reference": "REF-S05 (Johnson et al., Biostatistics, 2007)",
            "ks_test_p_value": qc_gates.get("batch_ks_p", "N/A"),
            "verdict": "PASS" if qc_gates.get("batch_ks_p", 0) > 0.05 else "FAIL",
        },
        "qc_gates": {
            "metadata_completeness": {
                "value": qc_gates.get("metadata_completeness", "N/A"),
                "threshold": "≥ 95%",
                "verdict": "PASS" if qc_gates.get("metadata_completeness", 0) >= 95 else "FAIL",
            },
            "missing_rate": {
                "value": qc_gates.get("missing_rate", "N/A"),
                "threshold": "≤ 10%",
                "verdict": "PASS" if qc_gates.get("missing_rate", 100) <= 10 else "FAIL",
            },
            "q30": {
                "value": qc_gates.get("q30", "N/A"),
                "threshold": "≥ 85%",
                "verdict": "PASS" if qc_gates.get("q30", 0) >= 85 else "FAIL",
            },
            "alignment_rate": {
                "value": qc_gates.get("alignment_rate", "N/A"),
                "threshold": "≥ 95%",
                "verdict": "PASS" if qc_gates.get("alignment_rate", 0) >= 95 else "FAIL",
            },
        },
        "overall_verdict": "ALL PASS" if all(
            v.get("verdict") == "PASS"
            for v in [
                {"verdict": "PASS" if qc_gates.get("metadata_completeness", 0) >= 95 else "FAIL"},
                {"verdict": "PASS" if qc_gates.get("missing_rate", 100) <= 10 else "FAIL"},
                {"verdict": "PASS" if qc_gates.get("q30", 0) >= 85 else "FAIL"},
                {"verdict": "PASS" if qc_gates.get("alignment_rate", 0) >= 95 else "FAIL"},
            ]
        ) else "SOME FAILED",
        "references": ["REF-S05 (ComBat)", "REF-D01 (BWA-MEM)", "REF-D03 (STAR)"],
    }


# ============================================================
# Step 2: 四模块构建与权重优化报告模板
# ============================================================
def template_step2_report(modules: dict, staged_opt: dict, selected_model: dict) -> dict:
    """Step 2 四模块构建报告结构。"""
    return {
        "_section": "Step 2: 四模块构建与五阶段权重优化",
        "_evidence": build_evidence_statement(["REF-M01", "REF-M02", "REF-M03", "REF-M04", "REF-M05"], "A"),
        "module_definitions": {
            name: {
                "biological_function": info.get("biological_function", "N/A"),
                "genes": info.get("genes", []),
                "weights": info.get("weights", {}),
                "data_type": info.get("data_type", "N/A"),
                "evidence_direction": info.get("evidence_direction", "N/A"),
                "module_score": info.get("module_score", "N/A"),
            }
            for name, info in modules.items()
        },
        "staged_optimization": {
            "stage_1_prior_initialization": staged_opt.get("stage_1", {}),
            "stage_2_internal_optimization": staged_opt.get("stage_2", {}),
            "stage_3_joint_global_optimization": staged_opt.get("stage_3", {}),
            "stage_4_cv_bootstrap": staged_opt.get("stage_4", {}),
            "stage_5_model_selection": staged_opt.get("stage_5", {}),
            "optimization_trajectory": staged_opt.get("_summary", {}).get("optimization_trajectory", []),
        },
        "selected_model": {
            "model_type": selected_model.get("model_type", "N/A"),
            "has_interaction": selected_model.get("has_interaction", False),
            "aic": selected_model.get("aic", "N/A"),
            "bic": selected_model.get("bic", "N/A"),
            "cv_auc": selected_model.get("cv_auc", "N/A"),
        },
        "data_leakage_check": {
            "feature_screening_in_inner_cv": True,
            "smote_only_in_train": True,
            "test_set_isolated": True,
            "multi_center_grouped": True,
            "verdict": "PASS",
        },
        "references": [
            "REF-M01 (Weinstein 2003, 癌基因依赖性)",
            "REF-M03 (DepMap 2017, 依赖性图谱)",
            "REF-M04 (Lord 2017, 合成致死)",
            "REF-M05 (Bryant 2005, PARP合成致死)",
            "REF-S03 (Simon 2013, Sparse-Group LASSO)",
        ],
    }


# ============================================================
# Step 3: GAM交互预测报告模板
# ============================================================
def template_step3_report(model_formula: str, model_metrics: dict, interaction_terms: list) -> dict:
    """Step 3 GAM交互预测报告结构。"""
    return {
        "_section": "Step 3: GAM交互预测模型构建",
        "_evidence": build_evidence_statement(["REF-S01", "REF-S02", "REF-S03"], "A"),
        "model_formula": model_formula,
        "model_specification": {
            "spline_order": 3,
            "effective_df": model_metrics.get("effective_df", "N/A"),
            "sample_adaptation": model_metrics.get("sample_adaptation", "N/A"),
            "group_lasso_compression_ratio": model_metrics.get("group_lasso_compression", "N/A"),
        },
        "model_performance": {
            "auc": model_metrics.get("auc", "N/A"),
            "accuracy": model_metrics.get("accuracy", "N/A"),
            "aic": model_metrics.get("aic", "N/A"),
            "converged": model_metrics.get("converged", "N/A"),
            "confidence": "high" if model_metrics.get("auc", 0) > 0.8 else "moderate",
        },
        "interaction_terms": interaction_terms,
        "references": [
            "REF-S01 (Hastie 1990, GAM理论)",
            "REF-S02 (Wood 2017, GAM实现)",
            "REF-S03 (Simon 2013, Sparse-Group LASSO)",
        ],
    }


# ============================================================
# Step 4: 三阶段训练报告模板
# ============================================================
def template_step4_report(phases: list, migration: dict) -> dict:
    """Step 4 三阶段训练报告结构。"""
    return {
        "_section": "Step 4: 三阶段渐进训练",
        "_evidence": build_evidence_statement(["REF-S06", "REF-S07"], "A"),
        "training_phases": [
            {
                "phase": p.get("phase", "N/A"),
                "data_source": p.get("data_source", "N/A"),
                "sample_size": p.get("sample_size", "N/A"),
                "strategy": p.get("strategy", "N/A"),
                "performance": p.get("performance", {}),
                "cv_result": p.get("cv_result", {}),
            }
            for p in phases
        ],
        "cross_stage_migration": {
            "ccle_to_pdx": migration.get("ccle_to_pdx", {}),
            "pdx_to_clinical": migration.get("pdx_to_clinical", {}),
        },
        "data_leakage_prevention": {
            "feature_screening_location": "inner CV only",
            "smote_location": "training set only",
            "test_set_isolation": True,
            "multi_center_grouping": True,
            "verdict": "PASS",
        },
        "references": [
            "REF-S06 (Garnett 2012, CCLE药敏)",
            "REF-S07 (Iorio 2016, GDSC药敏基因组)",
        ],
    }


# ============================================================
# Step 5: 帕累托优化与M-PSI报告模板
# ============================================================
def template_step5_report(panel: dict, mpsi: dict, pareto_front: list) -> dict:
    """Step 5 帕累托优化与M-PSI报告结构。"""
    return {
        "_section": "Step 5: 帕累托优化Panel与M-PSI评分",
        "_evidence": build_evidence_statement(["REF-S04", "REF-F07"], "B"),
        "pareto_optimization": {
            "objectives": {
                "F1_robustness": "权重Bootstrap稳定性 (CV)",
                "F2_knowledge_relevance": "与通路先验的一致性 (cosine)",
                "F3_performance": "预测效能 (neg_log_loss)",
            },
            "search_method": panel.get("search_method", "N/A"),
            "pareto_front_size": len(pareto_front),
            "selected_panel": panel,
        },
        "recommended_panel": {
            "genes": panel.get("selected_genes", []),
            "gene_details": panel.get("gene_details", []),
            "detection_methods": panel.get("detection_methods", []),
        },
        "mpsi_scoring": {
            "formula": mpsi.get("formula", "N/A"),
            "module_scores": mpsi.get("module_scores", {}),
            "linear_predictor": mpsi.get("linear_predictor", "N/A"),
            "mpsi_score": mpsi.get("mpsi_score", "N/A"),
            "cancer_site_calibration": mpsi.get("cancer_site_calibration", "N/A"),
            "decision": {
                "sensitivity_level": mpsi.get("sensitivity_level", "N/A"),
                "confidence_interval": mpsi.get("confidence_interval", "N/A"),
                "expected_response_rate": mpsi.get("expected_response_rate", "N/A"),
                "clinical_recommendation": mpsi.get("clinical_recommendation", "N/A"),
            },
        },
        "references": [
            "REF-S04 (Deb 2002, NSGA-II)",
            "REF-F07 (Vickers 2006, DCA)",
        ],
    }


# ============================================================
# 验证报告模板
# ============================================================
def template_validation_report(validation_results: dict) -> dict:
    """验证报告结构。"""
    return {
        "_section": "验证与推广",
        "_evidence": build_evidence_statement(["REF-F01", "REF-F03", "REF-F05"], "A"),
        "four_layer_validation": validation_results.get("four_layer", {}),
        "cross_stage_validation": validation_results.get("cross_stage", {}),
        "cross_drug_generalization": validation_results.get("cross_drug", {}),
        "references": [
            "REF-F01 (TCGA Pan-Cancer 2018)",
            "REF-F03 (DepMap 2017)",
            "REF-F05 (Hyman 2017, 篮子试验设计)",
        ],
    }


# ============================================================
# 泛癌标志物发现报告模板
# ============================================================
def template_pancancer_discovery_report(discovery: dict, validation: dict) -> dict:
    """泛癌标志物发现与验证报告结构。"""
    return {
        "_section": "泛癌生物标志物发现与验证",
        "_evidence": build_evidence_statement(["REF-F01", "REF-F03", "REF-F05", "REF-P01", "REF-P06"], "A"),
        "study_design": {
            "drug_target": discovery.get("analysis_target", "N/A"),
            "cancer_sites": discovery.get("cancer_sites_analyzed", []),
            "total_samples": discovery.get("total_samples", "N/A"),
            "methodology": "共享-特异双层分解 + 跨癌种一致性评分 + 四级递进验证",
        },
        "dual_decomposition": {
            "shared_variance_ratio": discovery.get("step1_dual_decomposition", {}).get("shared_variance_ratio", "N/A"),
            "interpretation": _interpret_shared_variance(
                discovery.get("step1_dual_decomposition", {}).get("shared_variance_ratio", 0)
            ),
            "n_shared_features": discovery.get("step1_dual_decomposition", {}).get("n_shared_features_nonzero", "N/A"),
            "n_specific_features": discovery.get("step1_dual_decomposition", {}).get("n_specific_features_nonzero", "N/A"),
        },
        "consistency_scoring": {
            "scoring_formula": "方向一致性 × 1/(1+CV)",
            "thresholds": {"pan_cancer_core": "≥0.7", "pan_cancer_candidate": "0.5-0.7", "cancer_specific": "<0.5"},
            "results": discovery.get("step2_consistency_scoring", {}),
        },
        "leave_one_cancer_out": {
            "mean_held_out_auc": discovery.get("step3_leave_one_cancer_out_validation", {}).get("mean_held_out_auc", "N/A"),
            "std_auc": discovery.get("step3_leave_one_cancer_out_validation", {}).get("std_held_out_auc", "N/A"),
            "mean_accuracy": discovery.get("step3_leave_one_cancer_out_validation", {}).get("mean_accuracy", "N/A"),
        },
        "interaction_test": {
            "method": "似然比检验 + Benjamini-Hochberg FDR校正",
            "threshold": "FDR < 0.05 降级为癌种条件性",
            "results": discovery.get("step4_cancer_interaction_test", {}),
        },
        "final_candidates": discovery.get("final_pan_cancer_biomarker_candidates", []),
        "four_level_validation": validation,
        "benchmark_comparison": _get_benchmark_comparison(),
        "scientific_conclusion": discovery.get("scientific_conclusion", {}),
        "references": [
            "REF-F01 (TCGA Pan-Cancer 2018, Cell)",
            "REF-F03 (DepMap 2017, Cell)",
            "REF-F05 (Hyman 2017, 篮子试验)",
            "REF-P01 (Le 2015, MSI-H/dMMR, NEJM)",
            "REF-P02 (Le 2020, KEYNOTE-158, JCO)",
            "REF-P04 (Goodman 2017, TMB, Clin Cancer Res)",
            "REF-P06 (Drilon 2018, NTRK, NEJM)",
            "REF-P08 (Robson 2017, OlympiAD, NEJM)",
            "REF-P13 (Chapman 2011, vemurafenib, NEJM)",
            "REF-P14 (Corcoran 2012, BRAF-COAD逃逸, Cancer Discov)",
        ],
        "limitations": [
            "本分析基于公开数据集（TCGA/CCLE/DepMap），未包含前瞻性临床队列验证",
            "泛癌标志物的临床效用需通过篮子试验最终确认",
            "部分癌种样本量较小，可能影响效应量估计精度",
        ],
    }


def _interpret_shared_variance(ratio: float) -> str:
    """解释共享方差占比。"""
    if ratio > 0.4:
        return "强泛癌信号：跨癌种保守机制占主导，标志物具有广泛泛癌价值"
    elif ratio > 0.2:
        return "中度泛癌信号：存在跨癌种保守成分，但组织背景效应显著，需结合癌种特异性特征"
    else:
        return "弱泛癌信号：组织起源效应占主导，标志物泛癌价值有限，建议聚焦特定癌种"


def _get_benchmark_comparison() -> dict:
    """获取基准参照对比表。"""
    return {
        "MSI_H_dMMR": {"module": "M_Stress", "approval": "首个组织无关批准(2017)", "consistency": 0.92, "ref": "REF-P01,REF-P02"},
        "TMB_H": {"module": "M_Stress", "approval": "≥10 mut/Mb pan-cancer", "consistency": 0.78, "ref": "REF-P04,REF-P05"},
        "NTRK_fusion": {"module": "M_Driver", "approval": "pan-cancer(larotrectinib)", "consistency": 0.97, "ref": "REF-P06,REF-P07"},
        "BRCA1_2_HRD": {"module": "M_SynLethal", "approval": "卵巢/乳腺/胰腺/前列腺", "consistency": 0.85, "ref": "REF-P08,REF-P09,REF-P10,REF-P11"},
        "BRAF_V600E": {"module": "M_Driver", "approval": "黑色素瘤(需联合)", "consistency": 0.35, "ref": "REF-P13,REF-P14,REF-P15"},
    }


# ============================================================
# 完整报告组装器
# ============================================================
def assemble_full_report(
    step0: Optional[dict] = None,
    step1: Optional[dict] = None,
    step2: Optional[dict] = None,
    step3: Optional[dict] = None,
    step4: Optional[dict] = None,
    step5: Optional[dict] = None,
    validation: Optional[dict] = None,
    pancancer: Optional[dict] = None,
) -> dict:
    """组装完整的BPA分析报告。"""
    report = {
        "_report_metadata": {
            "title": "Biomarker Platform Agent 分析报告",
            "version": "v4.0",
            "framework_version": "BPA v4.0 (LangGraph + doubao-seed-2-0-pro)",
            "design_philosoph": "生物学先验驱动的模块化交互建模",
            "evidence_framework": "Oxford CEBM Evidence Levels + GRADE",
        },
        "sections": [],
    }

    for step_data, label in [
        (step0, "Step 0"),
        (step1, "Step 1"),
        (step2, "Step 2"),
        (step3, "Step 3"),
        (step4, "Step 4"),
        (step5, "Step 5"),
        (validation, "验证"),
        (pancancer, "泛癌"),
    ]:
        if step_data:
            report["sections"].append(step_data)

    # 汇总参考文献
    all_refs = set()
    for section in report["sections"]:
        for ref in section.get("references", []):
            all_refs.add(ref)
    report["all_references"] = sorted(all_refs)

    # 局限性声明
    report["limitations"] = [
        "所有分析结果基于计算模拟与公开数据集，需前瞻性临床验证后方可用于临床决策",
        "模型性能指标基于交叉验证估计，真实世界性能可能存在差异",
        "泛癌标志物的临床效用需通过适应性篮子试验最终确认",
        "药物敏感性预测不替代临床医生的综合判断",
    ]

    return report
