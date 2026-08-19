"""
Biomarker Platform Agent (BPA) v3.0
基于 AIBIO-Pharm v5.0 架构的多组学生物标志物发现与验证全链路智能体

设计哲学: "生物学先验驱动的模块化交互建模"
五步流水线: 数据类型诊断 → 标准化质控 → 四模块构建 → GAM交互预测 → 帕累托优化+M-PSI
"""
import os
import json
from typing import Annotated
from langchain.agents import create_agent
from langchain.agents.middleware import wrap_tool_call
from langchain_openai import ChatOpenAI
from langgraph.graph import MessagesState
from langgraph.graph.message import add_messages
from langchain_core.messages import AnyMessage, ToolMessage
from coze_coding_utils.runtime_ctx.context import default_headers
from storage.memory.memory_saver import get_memory_saver

# 工具导入
from tools.data_diagnosis_tool import diagnose_data_type
from tools.standardize_qc_tool import standardize_and_qc
from tools.module_design_tool import design_pathway_modules
from tools.gam_prediction_tool import build_interaction_prediction
from tools.phased_training_tool import phased_training
from tools.pareto_mpsi_tool import pareto_optimize_panel, compute_mpsi_score
from tools.validation_tool import four_layer_validation, cross_stage_validation, generalize_to_new_drug

LLM_CONFIG = "config/agent_llm_config.json"

# 默认保留最近 20 轮对话 (40 条消息)
MAX_MESSAGES = 40


def _windowed_messages(old, new):
    """滑动窗口: 只保留最近 MAX_MESSAGES 条消息"""
    return add_messages(old, new)[-MAX_MESSAGES:]  # type: ignore


class AgentState(MessagesState):
    messages: Annotated[list[AnyMessage], _windowed_messages]


# 工具错误处理中间件
@wrap_tool_call
def handle_tool_errors(request, handler):
    """Handle tool execution errors with custom messages."""
    try:
        return handler(request)
    except Exception as e:
        return ToolMessage(
            content=f"工具执行错误: {type(e).__name__}: {str(e)}。请检查输入参数后重试。",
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

    # BPA v3.0 完整工具集 (10个核心工具)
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
    ]

    agent = create_agent(
        model=llm,
        system_prompt=cfg.get("sp"),
        tools=bpa_tools,
        middleware=[handle_tool_errors],
        checkpointer=get_memory_saver(),
        state_schema=AgentState,
    )

    return agent
