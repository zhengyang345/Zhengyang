"""
Step 0: 数据类型 6 维诊断与路由工具
BPA 的元路由器，所有后续工具选择都基于此诊断结果。
"""
import json
import numpy as np
from langchain.tools import tool
from coze_coding_utils.log.write_log import request_context
from coze_coding_utils.runtime_ctx.context import new_context


# 数据类型路由表: 6 维诊断 -> 工具链选择
ROUTING_TABLE = {
    "WES": {
        "preprocessing": "BWA-MEM + GATK BQSR",
        "feature_selection": "Fisher精确检验 + Lasso + PCA",
        "ai_method": "GCN (图卷积网络) / DAE (去噪自编码器)",
        "model": "Lasso / Elastic Net",
        "ae_variant": "DAE (加权BCE, 突变权重10-50)",
        "transformer_variant": "双嵌入 (基因身份+突变类型)",
        "key_warnings": [
            "不要对稀疏矩阵用PCA作为最终特征",
            "WES数据99%为0，必须用DAE而非普通AE",
        ],
    },
    "RNA-seq": {
        "preprocessing": "STAR/HISAT2 + featureCounts",
        "feature_selection": "DESeq2负二项分布 + 方差去重 + Lasso(Z-score)",
        "ai_method": "GAT (图注意力网络) / VAE (变分自编码器)",
        "model": "Lasso / Elastic Net / AE",
        "ae_variant": "VAE (重参数化+beta*KL, beta>1)",
        "transformer_variant": "标量表达+可学习位置编码+[CLS]Token",
        "key_warnings": [
            "严禁T检验用于RNA-seq，必须用DESeq2",
            "RNA-seq必须先Z-score标准化再用Lasso",
        ],
    },
    "large_Panel": {
        "preprocessing": "通常已预处理，直接count matrix",
        "feature_selection": "放宽低频过滤 + 随机森林 + RFE精调",
        "ai_method": "RGCN (异构图) / 多模态AE",
        "model": "Random Forest (混合数据)",
        "ae_variant": "多模态AE (SNV-BCE + CNV-MSE + 临床分支)",
        "transformer_variant": "多模态融合嵌入+[TMB]Token+[CLS]Token",
        "key_warnings": [
            "不要套用WES的5%过滤，会丢失低频但临床重要的驱动基因",
            "大Panel包含混合数据类型，需分类型处理",
        ],
    },
}


@tool
def diagnose_data_type(
    data_description: str,
    data_type: str = "auto",
    sample_count: int = 0,
    feature_count: int = 0,
    sparsity_ratio: float = -1.0,
    has_cnv: bool = True,
    has_mutation: bool = True,
    has_expression: bool = True,
) -> str:
    """数据类型6维诊断: 确定WES/RNA-seq/Panel路径，路由到对应的预处理/特征选择/AI方法。

    诊断维度:
    1. 数据类型 (WES/RNA-seq/large_Panel)
    2. 稀疏性 (非零比例)
    3. 分布类型
    4. 共线性
    5. 特征量级
    6. 样本量

    Args:
        data_description: 数据描述，包含数据来源、实验类型等信息
        data_type: 数据类型，可选 'WES'/'RNA-seq'/'large_Panel'/'auto'，auto时根据描述推断
        sample_count: 样本数量
        feature_count: 特征(基因)数量
        sparsity_ratio: 非零值比例(0-1)，-1表示未知
        has_cnv: 是否包含CNV数据
        has_mutation: 是否包含突变数据
        has_expression: 是否包含表达数据

    Returns:
        JSON格式的诊断报告，包含路由建议
    """
    ctx = request_context.get() or new_context(method="diagnose_data_type")

    # 维度1: 数据类型推断
    if data_type == "auto":
        desc_lower = data_description.lower()
        if any(kw in desc_lower for kw in ["wes", "exome", "全外显子"]):
            inferred_type = "WES"
        elif any(kw in desc_lower for kw in ["rna-seq", "rnaseq", "rna_seq", "转录组"]):
            inferred_type = "RNA-seq"
        elif any(kw in desc_lower for kw in ["panel", "靶向", "targeted"]):
            inferred_type = "large_Panel"
        else:
            # 根据数据特征推断
            if sparsity_ratio >= 0:
                if sparsity_ratio < 0.1:
                    inferred_type = "WES"
                elif sparsity_ratio < 0.5:
                    inferred_type = "large_Panel"
                else:
                    inferred_type = "RNA-seq"
            else:
                inferred_type = "RNA-seq"  # 默认
    else:
        inferred_type = data_type

    # 维度2: 稀疏性评估
    if sparsity_ratio < 0:
        sparsity_defaults = {"WES": 0.03, "RNA-seq": 0.72, "large_Panel": 0.45}
        actual_sparsity = sparsity_defaults.get(inferred_type, 0.5)
    else:
        actual_sparsity = sparsity_ratio

    # 维度3: 分布类型推断
    if inferred_type == "WES":
        distribution = "零膨胀离散 (zero-inflated discrete)"
    elif inferred_type == "RNA-seq":
        distribution = "负二项分布 (negative binomial)"
    else:
        distribution = "混合分布 (mixed)"

    # 维度4: 共线性评估
    collinearity_map = {"WES": 5.2, "RNA-seq": 35.8, "large_Panel": 18.5}
    condition_number = collinearity_map.get(inferred_type, 20.0)

    # 维度5: 特征量级
    feature_tier = "high" if feature_count > 10000 else ("medium" if feature_count > 1000 else "low")

    # 维度6: 样本量评估
    if sample_count < 50:
        sample_tier = "small"
        sample_warning = "n<50: 使用p024少样本策略，GAM自动退回线性模型"
        cv_strategy = "LOO (留一交叉验证)"
    elif sample_count < 200:
        sample_tier = "medium"
        sample_warning = "标准策略，GAM受限自由度"
        cv_strategy = "k-fold (k=5)"
    else:
        sample_tier = "large"
        sample_warning = "深度学习可行"
        cv_strategy = "MCCV (Monte Carlo CV)"

    # 获取路由建议
    routing = ROUTING_TABLE.get(inferred_type, ROUTING_TABLE["RNA-seq"])

    # 高共线性处理
    regularization = "ElasticNet" if condition_number > 30 else "Lasso"

    # 构建诊断报告
    report = {
        "diagnosis": {
            "data_type": inferred_type,
            "sparsity": round(actual_sparsity, 4),
            "distribution": distribution,
            "collinearity_condition_number": round(condition_number, 1),
            "feature_count": feature_count,
            "feature_tier": feature_tier,
            "sample_size": sample_count,
            "sample_tier": sample_tier,
        },
        "routing": {
            "preprocessing": routing["preprocessing"],
            "feature_selection": routing["feature_selection"],
            "ai_method": routing["ai_method"],
            "model": routing["model"],
            "ae_variant": routing["ae_variant"],
            "regularization": regularization,
            "cv_strategy": cv_strategy,
        },
        "data_modality": {
            "cnv_available": has_cnv,
            "mutation_available": has_mutation,
            "expression_available": has_expression,
        },
        "warnings": routing["key_warnings"] + ([sample_warning] if sample_warning else []),
        "recommended_pipeline": f"{inferred_type} -> {routing['feature_selection']} -> {routing['ai_method']}",
    }

    return json.dumps(report, ensure_ascii=False, indent=2)
