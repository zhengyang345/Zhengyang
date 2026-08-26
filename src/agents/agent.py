"""
Biomarker Platform Agent (BPA) v3.0
基于 AIBIO-Pharm v5.0 架构的多组学生物标志物发现与验证全链路智能体

设计哲学: "生物学先验驱动的模块化交互建模"
五步流水线: 数据类型诊断 → 标准化质控 → 四模块构建 → GAM交互预测 → 帕累托优化+M-PSI
自改进架构: Prompt自进化 + 经验图谱 + 工具治理 → 闭环迭代优化
"""
import os
import json
import time
import logging
from typing import Annotated
from langchain.agents import create_agent
from langchain.agents.middleware import wrap_tool_call
from langchain_openai import ChatOpenAI
from langgraph.graph import MessagesState
from langgraph.graph.message import add_messages
from langchain_core.messages import AnyMessage, ToolMessage
from coze_coding_utils.runtime_ctx.context import default_headers
from storage.memory.memory_saver import get_memory_saver

# 自改进架构
from utils.self_improving import (
    SelfImprovementLoop,
    ExecutionSignal,
    SignalType,
)

# 工具导入
from tools.data_diagnosis_tool import diagnose_data_type
from tools.standardize_qc_tool import standardize_and_qc
from tools.module_design_tool import design_pathway_modules
from tools.gam_prediction_tool import build_interaction_prediction
from tools.phased_training_tool import phased_training
from tools.pareto_mpsi_tool import pareto_optimize_panel, compute_mpsi_score
from tools.validation_tool import four_layer_validation, cross_stage_validation, generalize_to_new_drug
from tools.pancancer_discovery_tool import discover_pancancer_biomarkers, validate_pancancer_biomarkers
from tools.format_report_tool import format_final_report, lookup_references, get_module_references, generate_audience_report, get_reference_links
from tools.verify_references_tool import verify_reference_integrity, query_reference_sources, search_and_verify_references
from tools.platform_skills_tool import ngs_preprocessing_pipeline, genomic_feature_selection, autoencoder_genomic_extraction, leakage_proof_training
from tools.decision_skills_tool import contrastive_constraint_optimization, ensemble_consensus_pruning, synthetic_control_arm, problem_redefinition, progressive_validation_complexity, parsimony_optimization, end_to_end_pipeline_orchestration
from tools.anti_hallucination_tool import verify_output_facts, ground_report_to_tools, detect_fabricated_references
from tools.principle_library_tool import check_principle_compliance, get_principle_library

logger = logging.getLogger(__name__)

LLM_CONFIG = "config/agent_llm_config.json"

# 默认保留最近 20 轮对话 (40 条消息)
MAX_MESSAGES = 20

# 全局自改进循环实例
_self_improvement_loop: SelfImprovementLoop = None


def _get_self_improvement_loop(initial_prompt: str = "") -> SelfImprovementLoop:
    """获取或创建全局自改进循环实例"""
    global _self_improvement_loop
    if _self_improvement_loop is None:
        _self_improvement_loop = SelfImprovementLoop(initial_prompt)
    return _self_improvement_loop


def _windowed_messages(old, new):
    """滑动窗口: 只保留最近 MAX_MESSAGES 条消息"""
    return add_messages(old, new)[-MAX_MESSAGES:]  # type: ignore


class AgentState(MessagesState):
    messages: Annotated[list[AnyMessage], _windowed_messages]


# 工具错误处理中间件 + 自改进信号收集
@wrap_tool_call
def handle_tool_errors_and_signals(request, handler):
    """工具错误处理 + 自改进信号收集"""
    tool_name = request.tool_call.get("name", "unknown")
    start_time = time.time()

    try:
        result = handler(request)
        execution_time_ms = (time.time() - start_time) * 1000

        # 记录成功的工具执行
        loop = _get_self_improvement_loop()
        loop.record_tool_execution(
            tool_name=tool_name,
            success=True,
            execution_time_ms=execution_time_ms,
            task_context="bpa_pipeline",
        )

        # 检查结果中是否有警告信号
        if isinstance(result, ToolMessage) and result.content:
            content_str = result.content if isinstance(result.content, str) else str(result.content)
            if "WARN" in content_str or "警告" in content_str:
                loop.collect_signal(ExecutionSignal(
                    signal_type=SignalType.DATA_QUALITY_WARNING,
                    source=tool_name,
                    content={"warning": content_str[:200]},
                    severity="low",
                ))

            # 截断过长的工具输出，防止token超限
            MAX_TOOL_OUTPUT = 6000
            if len(content_str) > MAX_TOOL_OUTPUT:
                truncated = content_str[:MAX_TOOL_OUTPUT] + "\n\n... [输出已截断，共 {} 字符]".format(len(content_str))
                result = ToolMessage(
                    content=truncated,
                    tool_call_id=result.tool_call_id,
                    name=result.name,
                )

        return result

    except Exception as e:
        execution_time_ms = (time.time() - start_time) * 1000
        error_msg = str(e)

        # 记录失败的工具执行
        loop = _get_self_improvement_loop()
        loop.record_tool_execution(
            tool_name=tool_name,
            success=False,
            execution_time_ms=execution_time_ms,
            task_context="bpa_pipeline",
            error_message=error_msg,
        )

        return ToolMessage(
            content=f"工具执行错误: {type(e).__name__}: {error_msg}。请检查输入参数后重试。",
            tool_call_id=request.tool_call["id"]
        )


def build_agent(ctx=None):
    """构建 BPA Agent 实例"""
    workspace_path = os.getenv("COZE_WORKSPACE_PATH", "/workspace/projects")
    config_path = os.path.join(workspace_path, LLM_CONFIG)

    with open(config_path, "r", encoding="utf-8") as f:
        cfg = json.load(f)

    api_key = os.getenv("COZE_WORKLOAD_IDENTITY_API_KEY")
    base_url = os.getenv("COZE_INTEGRATION_MODEL_BASE_URL")

    # 初始化自改进循环
    system_prompt = cfg.get("sp", "")
    loop = _get_self_improvement_loop(system_prompt)

    llm = ChatOpenAI(
        model=cfg["config"].get("model"),
        api_key=api_key,
        base_url=base_url,
        temperature=cfg["config"].get("temperature", 0.1),
        streaming=True,
        timeout=cfg["config"].get("timeout", 600),
        extra_body={
            "thinking": {
                "type": cfg["config"].get("thinking", "disabled")
            }
        },
        default_headers=default_headers(ctx) if ctx else {},
    )

    # BPA v4.1 完整工具集 (35个技能 + 反幻觉)
    bpa_tools = [
        # 数据层
        diagnose_data_type,
        standardize_and_qc,
        # 特征工程 + 建模层
        design_pathway_modules,
        build_interaction_prediction,
        phased_training,
        # 优化层
        pareto_optimize_panel,
        compute_mpsi_score,
        # 验证与推广层
        four_layer_validation,
        cross_stage_validation,
        generalize_to_new_drug,
        # 泛癌发现与验证层
        discover_pancancer_biomarkers,
        validate_pancancer_biomarkers,
        format_final_report,
        generate_audience_report,
        lookup_references,
        get_module_references,
        get_reference_links,
        verify_reference_integrity,
        search_and_verify_references,
        ngs_preprocessing_pipeline,
        genomic_feature_selection,
        autoencoder_genomic_extraction,
        leakage_proof_training,
        contrastive_constraint_optimization,
        ensemble_consensus_pruning,
        synthetic_control_arm,
        problem_redefinition,
        progressive_validation_complexity,
        parsimony_optimization,
        end_to_end_pipeline_orchestration,
        check_principle_compliance,
        get_principle_library,
        verify_output_facts,
        ground_report_to_tools,
        detect_fabricated_references,
        query_reference_sources,
        search_and_verify_references,
    ]

    agent = create_agent(
        model=llm,
        system_prompt=system_prompt,
        tools=bpa_tools,
        middleware=[handle_tool_errors_and_signals],
        checkpointer=get_memory_saver(),
        state_schema=AgentState,
    )

    return agent
