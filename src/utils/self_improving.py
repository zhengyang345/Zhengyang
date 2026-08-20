"""
BPA v3.0 — 自改进架构 (Self-Improving Architecture)
对应论文 Section 6: Self-Improving Agent

三大组件:
1. PromptEvolver: Prompt 自进化 (p → p')
2. ExperienceGraph: 经验图谱记忆系统 (m → m')
3. ToolGovernance: 工具治理 (T → T')

设计哲学:
- Scaffolding Improvement: 在现有基础设施上渐进优化
- Self-Improvement Loop: 执行 → 信号收集 → 进化 → 验证 → 固化
- 安全优先: 所有变更需通过验证，否则回滚
"""
import json
import math
import hashlib
import logging
from datetime import datetime, timedelta
from typing import Optional, Callable, Any
from dataclasses import dataclass, field
from enum import Enum
from collections import defaultdict

logger = logging.getLogger(__name__)


# ═══════════════════════════════════════════════════════
# 1. 执行信号 (Execution Signal)
# ═══════════════════════════════════════════════════════

class SignalType(str, Enum):
    """信号类型"""
    TOOL_FAILURE = "tool_failure"
    VALIDATION_FAILED = "validation_failed"
    MODEL_SUCCESS = "model_success"
    DATA_QUALITY_WARNING = "data_quality_warning"
    USER_FEEDBACK = "user_feedback"
    PERFORMANCE_ANOMALY = "performance_anomaly"


@dataclass
class ExecutionSignal:
    """执行信号 — 自改进系统的输入

    对应论文 Section 6.1.2: Signal Collection
    """
    signal_type: SignalType
    timestamp: str = ""
    source: str = ""            # 信号来源 (工具名/步骤名)
    content: dict = field(default_factory=dict)
    severity: str = "medium"    # low / medium / high / critical

    def __post_init__(self):
        if not self.timestamp:
            self.timestamp = datetime.now().isoformat()


@dataclass
class TextGradient:
    """文本梯度 — 自然语言形式的改进建议

    对应论文 Section 6.1.3: Text Gradient Generation
    """
    target_component: str       # 改进目标 (prompt/memory/tool)
    direction: str              # 改进方向描述
    evidence: list[str] = field(default_factory=list)  # 支撑证据
    priority: float = 0.5       # 优先级 [0, 1]
    timestamp: str = ""

    def __post_init__(self):
        if not self.timestamp:
            self.timestamp = datetime.now().isoformat()


# ═══════════════════════════════════════════════════════
# 2. 信号收集器 (Signal Collector)
# ═══════════════════════════════════════════════════════

class SignalCollector:
    """执行信号收集器

    对应论文 Section 6.1.2: Signal Collection
    负责从执行轨迹中提取改进信号，缓冲后批量触发进化
    """

    def __init__(self, trigger_threshold: int = 5):
        self.buffer: list[ExecutionSignal] = []
        self.trigger_threshold = trigger_threshold
        self.signal_history: list[ExecutionSignal] = []

    def collect(self, signal: ExecutionSignal):
        """收集一个执行信号"""
        self.buffer.append(signal)
        self.signal_history.append(signal)
        logger.info(f"[SignalCollector] 收集信号: {signal.signal_type.value} from {signal.source}")

    def should_trigger(self) -> bool:
        """判断是否应触发进化"""
        return len(self.buffer) >= self.trigger_threshold

    def flush(self) -> list[ExecutionSignal]:
        """清空缓冲区，返回所有待处理信号"""
        signals = self.buffer.copy()
        self.buffer.clear()
        return signals

    def get_recent_signals(self, n: int = 10) -> list[ExecutionSignal]:
        """获取最近 n 个信号"""
        return self.signal_history[-n:]

    def get_failure_summary(self) -> dict:
        """获取失败信号汇总"""
        failures = [s for s in self.signal_history if s.signal_type in (
            SignalType.TOOL_FAILURE, SignalType.VALIDATION_FAILED
        )]
        summary = defaultdict(int)
        for f in failures:
            summary[f.source] += 1
        return dict(summary)


# ═══════════════════════════════════════════════════════
# 3. Prompt 自进化 (PromptEvolver)
# ═══════════════════════════════════════════════════════

class PromptEvolver:
    """Prompt 自进化器

    对应论文 Section 6.1: Prompt Self-Evolution
    核心流程:
    1. 从执行信号生成文本梯度 (Text Gradient)
    2. LLM 基于文本梯度修改 Prompt
    3. 验证修改效果
    4. 有效则固化，否则回滚
    """

    def __init__(self, initial_prompt: str, llm_fn: Callable = None):
        """
        Args:
            initial_prompt: 初始系统提示词
            llm_fn: LLM 调用函数，签名 (prompt: str) -> str
        """
        self.current_prompt = initial_prompt
        self.best_prompt = initial_prompt
        self.evolution_history: list[dict] = []
        self.llm_fn = llm_fn
        self.max_history = 20

    def generate_text_gradient(self, signals: list[ExecutionSignal]) -> TextGradient:
        """从执行信号生成文本梯度

        对应论文 Section 6.1.3: Text Gradient Generation
        """
        failure_summary = defaultdict(list)
        for s in signals:
            failure_summary[s.signal_type.value].append({
                "source": s.source,
                "content": s.content,
                "severity": s.severity,
            })

        # 规则提取文本梯度
        directions = []
        evidence = []

        if SignalType.TOOL_FAILURE.value in failure_summary:
            for item in failure_summary[SignalType.TOOL_FAILURE.value]:
                tool = item["source"]
                directions.append(f"增强对 {tool} 工具失败场景的处理指引")
                evidence.append(f"{tool} 失败: {json.dumps(item['content'], ensure_ascii=False)[:100]}")

        if SignalType.VALIDATION_FAILED.value in failure_summary:
            directions.append("强化验证步骤的质控标准描述")
            evidence.append("验证步骤出现失败")

        if SignalType.DATA_QUALITY_WARNING.value in failure_summary:
            directions.append("补充数据类型差异化路由的边界条件说明")
            evidence.append("数据类型路由出现警告")

        if SignalType.USER_FEEDBACK.value in failure_summary:
            for item in failure_summary[SignalType.USER_FEEDBACK.value]:
                directions.append(f"根据用户反馈调整: {item['content'].get('feedback', '')[:100]}")
                evidence.append(f"用户反馈: {item['content']}")

        direction_text = "; ".join(directions) if directions else "当前表现良好，无需调整"
        priority = min(1.0, len(directions) / 5.0)

        return TextGradient(
            target_component="prompt",
            direction=direction_text,
            evidence=evidence,
            priority=priority,
        )

    def evolve(self, gradient: TextGradient) -> str:
        """基于文本梯度进化 Prompt

        对应论文 Section 6.1.4: LLM-Based Prompt Modification
        """
        if self.llm_fn is None:
            logger.warning("[PromptEvolver] 未配置 LLM 函数，跳过进化")
            return self.current_prompt

        modification_prompt = f"""你是一个 Prompt 工程师。请根据以下改进建议，优化系统提示词。

## 当前系统提示词
{self.current_prompt[:2000]}

## 改进建议
{gradient.direction}

## 支撑证据
{json.dumps(gradient.evidence[:5], ensure_ascii=False)}

## 要求
1. 仅修改需要改进的部分，保持整体结构不变
2. 新增内容应与现有风格一致
3. 不要删除已有的有效指令
4. 输出完整的修改后系统提示词

请输出修改后的完整系统提示词:"""

        try:
            new_prompt = self.llm_fn(modification_prompt)
            if new_prompt and len(new_prompt) > 100:
                self.current_prompt = new_prompt
                self.evolution_history.append({
                    "timestamp": datetime.now().isoformat(),
                    "gradient_direction": gradient.direction,
                    "old_prompt_len": len(self.best_prompt),
                    "new_prompt_len": len(new_prompt),
                    "priority": gradient.priority,
                })
                # 保持历史长度
                if len(self.evolution_history) > self.max_history:
                    self.evolution_history = self.evolution_history[-self.max_history:]
                logger.info(f"[PromptEvolver] ✅ Prompt 进化完成，长度: {len(self.best_prompt)} → {len(new_prompt)}")
            else:
                logger.warning("[PromptEvolver] LLM 返回内容过短，保持原 Prompt")
        except Exception as e:
            logger.error(f"[PromptEvolver] 进化失败: {e}")

        return self.current_prompt

    def validate_and_commit(self, metrics: dict) -> bool:
        """验证进化效果并提交

        对应论文 Section 6.1.5: Validation & Rollback
        """
        # 简单验证: 检查关键指标是否改善
        current_score = metrics.get("overall_score", 0)
        threshold = metrics.get("threshold", 0.7)

        if current_score >= threshold:
            self.best_prompt = self.current_prompt
            logger.info(f"[PromptEvolver] ✅ 验证通过 (score={current_score:.3f}), 固化新 Prompt")
            return True
        else:
            # 回滚
            self.current_prompt = self.best_prompt
            logger.warning(f"[PromptEvolver] ⚠️ 验证未通过 (score={current_score:.3f} < {threshold}), 回滚到上一版本")
            return False

    def get_prompt(self) -> str:
        """获取当前 Prompt"""
        return self.current_prompt

    def get_evolution_summary(self) -> dict:
        """获取进化历史摘要"""
        return {
            "current_prompt_len": len(self.current_prompt),
            "best_prompt_len": len(self.best_prompt),
            "n_evolutions": len(self.evolution_history),
            "recent_evolutions": self.evolution_history[-3:] if self.evolution_history else [],
        }


# ═══════════════════════════════════════════════════════
# 4. 经验图谱 (Experience Graph)
# ═══════════════════════════════════════════════════════

class NodeType(str, Enum):
    TASK = "task"
    STRATEGY = "strategy"
    FAILURE = "failure_pattern"
    RESULT = "result"
    PARAMETER = "parameter"


class EdgeType(str, Enum):
    CAUSED = "caused"
    SOLVED_BY = "solved_by"
    BEATS = "beats"
    PRODUCES = "produces"
    SIMILAR_TO = "similar_to"
    USES_PARAM = "uses_param"


@dataclass
class MemoryNode:
    """记忆节点"""
    node_id: str
    node_type: NodeType
    content: dict
    created_at: str = ""
    last_accessed: str = ""
    access_count: int = 0
    decay_weight: float = 1.0
    embedding: Optional[list[float]] = None

    def __post_init__(self):
        if not self.created_at:
            self.created_at = datetime.now().isoformat()
        if not self.last_accessed:
            self.last_accessed = self.created_at


@dataclass
class MemoryEdge:
    """记忆边（关系）"""
    source_id: str
    target_id: str
    edge_type: EdgeType
    weight: float = 1.0
    metadata: dict = field(default_factory=dict)


class ExperienceGraph:
    """经验图谱 — BPA v3.0 核心记忆系统

    相比 v2.1 的 dict 存储，升级点:
    1. 图结构: 节点 + 边，支持因果链推理
    2. 信号驱动 CRUD: 根据执行信号自动 Create/Update/Delete
    3. 衰减机制: 长期未访问的记忆自动降权
    4. 压缩合并: 相似记忆自动合并
    """

    def __init__(self, embedding_fn: Callable = None):
        self.nodes: dict[str, MemoryNode] = {}
        self.edges: list[MemoryEdge] = []
        self.embedding_fn = embedding_fn

        # 衰减参数
        self.decay_half_life_days = 30
        self.min_decay_weight = 0.1
        self.merge_similarity_threshold = 0.85

    def create(self, node: MemoryNode) -> str:
        """Create: 添加新记忆节点"""
        if self.embedding_fn and not node.embedding:
            try:
                content_str = json.dumps(node.content, ensure_ascii=False)
                node.embedding = self.embedding_fn(content_str)
            except Exception:
                pass

        self.nodes[node.node_id] = node
        self._try_merge(node)
        return node.node_id

    def read(self, query: str = "", top_k: int = 5) -> list[dict]:
        """Read: 混合检索（衰减加权 + 关键词匹配）"""
        results = []
        for node_id, node in self.nodes.items():
            decay_score = self._compute_decay(node)

            # 简单关键词匹配分数
            keyword_score = 0.0
            if query:
                content_str = json.dumps(node.content, ensure_ascii=False).lower()
                query_lower = query.lower()
                keywords = query_lower.split()
                matched = sum(1 for kw in keywords if kw in content_str)
                keyword_score = matched / max(len(keywords), 1)

            # 综合分
            total_score = 0.6 * keyword_score + 0.4 * decay_score

            results.append({
                "node_id": node_id,
                "node_type": node.node_type.value,
                "content": node.content,
                "score": round(total_score, 3),
                "decay_weight": round(decay_score, 3),
                "access_count": node.access_count,
            })

        results.sort(key=lambda x: x["score"], reverse=True)
        return results[:top_k]

    def update(self, node_id: str, content_update: dict) -> bool:
        """Update: 更新节点内容"""
        if node_id in self.nodes:
            self.nodes[node_id].content.update(content_update)
            self.nodes[node_id].last_accessed = datetime.now().isoformat()
            self.nodes[node_id].access_count += 1
            return True
        return False

    def delete(self, node_id: str) -> bool:
        """Delete: 删除节点及其关联边"""
        if node_id in self.nodes:
            del self.nodes[node_id]
            self.edges = [
                e for e in self.edges
                if e.source_id != node_id and e.target_id != node_id
            ]
            return True
        return False

    def add_edge(self, edge: MemoryEdge):
        """添加边"""
        self.edges.append(edge)

    def process_signal(self, signal_type: str, signal_data: dict):
        """信号驱动的 CRUD 触发器

        根据执行信号自动决定 Create/Update/Delete
        """
        if signal_type == SignalType.TASK_COMPLETED.value if hasattr(SignalType, 'TASK_COMPLETED') else signal_type == "task_completed":
            self._on_task_completed(signal_data)
        elif signal_type == "validation_failed":
            self._on_validation_failed(signal_data)
        elif signal_type == "tool_failure":
            self._on_tool_failure(signal_data)
        elif signal_type == "decay_check":
            self._run_decay_cleanup()
        elif signal_type == "merge_check":
            self._run_merge_cleanup()

    def _on_task_completed(self, data: dict):
        """任务完成信号 → 创建经验节点"""
        task_id = data.get("task_id", hashlib.md5(str(data).encode()).hexdigest()[:8])

        task_node = MemoryNode(
            node_id=f"task_{task_id}",
            node_type=NodeType.TASK,
            content={
                "drug_target": data.get("drug_target", ""),
                "cancer_type": data.get("cancer_type", ""),
                "data_type": data.get("data_type", ""),
                "validation_pass_rate": data.get("validation_pass_rate", 0),
            },
        )
        self.create(task_node)

        result_node = MemoryNode(
            node_id=f"result_{task_id}",
            node_type=NodeType.RESULT,
            content={
                "auc": data.get("auc", 0),
                "panel_size": data.get("panel_size", 0),
                "key_modules": data.get("key_modules", []),
            },
        )
        self.create(result_node)

        self.edges.append(MemoryEdge(
            source_id=task_node.node_id,
            target_id=result_node.node_id,
            edge_type=EdgeType.PRODUCES,
        ))

    def _on_validation_failed(self, data: dict):
        """验证失败信号 → 创建失败模式"""
        failure_desc = data.get("failure_description", "")
        failure_node = MemoryNode(
            node_id=f"fail_{hashlib.md5(failure_desc.encode()).hexdigest()[:8]}",
            node_type=NodeType.FAILURE,
            content={
                "description": failure_desc,
                "step": data.get("failed_step", ""),
                "severity": data.get("severity", "high"),
            },
        )
        self.create(failure_node)

    def _on_tool_failure(self, data: dict):
        """工具失败信号 → 创建或更新失败模式"""
        tool_name = data.get("tool_name", "")
        error_msg = data.get("error", "")
        pattern_key = f"{tool_name}_{error_msg[:50]}"
        pattern_id = f"fail_{hashlib.md5(pattern_key.encode()).hexdigest()[:8]}"

        if pattern_id in self.nodes:
            node = self.nodes[pattern_id]
            node.content["occurrence_count"] = node.content.get("occurrence_count", 0) + 1
            node.content["last_occurrence"] = datetime.now().isoformat()
        else:
            failure_node = MemoryNode(
                node_id=pattern_id,
                node_type=NodeType.FAILURE,
                content={
                    "tool_name": tool_name,
                    "error_pattern": error_msg[:200],
                    "occurrence_count": 1,
                    "first_occurrence": datetime.now().isoformat(),
                },
            )
            self.create(failure_node)

    def _compute_decay(self, node: MemoryNode) -> float:
        """计算记忆节点的衰减权重"""
        try:
            last_accessed = datetime.fromisoformat(node.last_accessed)
            days_since_access = (datetime.now() - last_accessed).days
        except (ValueError, TypeError):
            days_since_access = self.decay_half_life_days

        decay = math.pow(2, -days_since_access / self.decay_half_life_days)
        decay = max(self.min_decay_weight, decay)
        access_boost = min(1.5, 1.0 + 0.05 * node.access_count)
        return min(1.0, decay * access_boost)

    def _run_decay_cleanup(self):
        """衰减清理"""
        to_delete = []
        for node_id, node in self.nodes.items():
            weight = self._compute_decay(node)
            node.decay_weight = weight
            if weight <= self.min_decay_weight and node.access_count < 2:
                to_delete.append(node_id)
        for node_id in to_delete:
            self.delete(node_id)
        if to_delete:
            logger.info(f"[ExperienceGraph] 衰减清理: 删除 {len(to_delete)} 个低权重节点")

    def _try_merge(self, new_node: MemoryNode):
        """尝试合并相似节点"""
        if not new_node.embedding:
            return
        for node_id, existing in self.nodes.items():
            if existing.node_type != new_node.node_type or not existing.embedding:
                continue
            sim = self._cosine_similarity(new_node.embedding, existing.embedding)
            if sim >= self.merge_similarity_threshold:
                existing.content.update({
                    k: v for k, v in new_node.content.items()
                    if k not in existing.content
                })
                existing.access_count += new_node.access_count
                if new_node.node_id != existing.node_id:
                    self.delete(new_node.node_id)
                return

    def _run_merge_cleanup(self):
        """全量合并检查"""
        merged = 0
        node_ids = list(self.nodes.keys())
        for i in range(len(node_ids)):
            if node_ids[i] not in self.nodes:
                continue
            for j in range(i + 1, len(node_ids)):
                if node_ids[j] not in self.nodes:
                    continue
                n1, n2 = self.nodes[node_ids[i]], self.nodes[node_ids[j]]
                if n1.node_type != n2.node_type or not n1.embedding or not n2.embedding:
                    continue
                if self._cosine_similarity(n1.embedding, n2.embedding) >= self.merge_similarity_threshold:
                    self._try_merge(n2)
                    merged += 1

    @staticmethod
    def _cosine_similarity(a: list[float], b: list[float]) -> float:
        """余弦相似度"""
        if len(a) != len(b) or not a:
            return 0.0
        dot = sum(x * y for x, y in zip(a, b))
        norm_a = math.sqrt(sum(x * x for x in a))
        norm_b = math.sqrt(sum(x * x for x in b))
        if norm_a == 0 or norm_b == 0:
            return 0.0
        return dot / (norm_a * norm_b)

    def get_summary(self) -> dict:
        """获取经验图谱摘要"""
        type_counts = defaultdict(int)
        for node in self.nodes.values():
            type_counts[node.node_type.value] += 1
        return {
            "total_nodes": len(self.nodes),
            "total_edges": len(self.edges),
            "node_types": dict(type_counts),
            "recent_nodes": list(self.nodes.keys())[-5:],
        }


# ═══════════════════════════════════════════════════════
# 5. 工具治理 (Tool Governance)
# ═══════════════════════════════════════════════════════

@dataclass
class ToolPerformanceRecord:
    """工具执行记录"""
    tool_name: str
    success: bool
    execution_time_ms: float
    task_context: str = ""
    error_message: str = ""
    timestamp: str = ""

    def __post_init__(self):
        if not self.timestamp:
            self.timestamp = datetime.now().isoformat()


class ToolGovernance:
    """工具治理模块

    对应论文 Section 6.3: Tool Governance
    功能:
    1. 性能感知工具路由
    2. 工具失败后自动修复建议
    3. 工具注册/废弃管理
    """

    def __init__(self):
        self.tool_registry: dict[str, dict] = {}
        self.performance_log: dict[str, list[ToolPerformanceRecord]] = defaultdict(list)
        self.deprecated_tools: set[str] = set()

        # 预置修复策略
        self.repair_strategies = {
            "data_leakage": [
                "切换为严格的 train/test 分离模式",
                "启用 nested CV 预筛",
            ],
            "overfitting": [
                "增加正则化强度 (alpha: 0.01 → 0.1)",
                "减少特征数量",
                "切换为更保守的模型",
            ],
            "convergence_failure": [
                "增加最大迭代次数",
                "降低学习率",
                "更换优化器",
            ],
            "memory_error": [
                "减少批量大小",
                "启用数据分块处理",
            ],
        }

    def register_tool(self, tool_name: str, metadata: dict = None):
        """注册工具"""
        self.tool_registry[tool_name] = {
            "metadata": metadata or {},
            "registered_at": datetime.now().isoformat(),
        }

    def record_execution(self, record: ToolPerformanceRecord):
        """记录工具执行结果"""
        self.performance_log[record.tool_name].append(record)
        # 保持日志长度
        if len(self.performance_log[record.tool_name]) > 100:
            self.performance_log[record.tool_name] = self.performance_log[record.tool_name][-100:]

    def get_tool_score(self, tool_name: str, task_context: str = "") -> dict:
        """获取工具综合评分

        score = 0.6 * success_rate + 0.2 * (1 - normalized_latency) + 0.2 * recency
        """
        records = self.performance_log.get(tool_name, [])
        if not records:
            return {"score": 0.5, "n_calls": 0, "success_rate": 0.0}

        if task_context:
            context_records = [
                r for r in records
                if task_context.lower() in r.task_context.lower()
            ]
            if context_records:
                records = context_records

        n_total = len(records)
        n_success = sum(1 for r in records if r.success)
        success_rate = n_success / n_total

        avg_latency = sum(r.execution_time_ms for r in records) / n_total
        latency_score = max(0, 1 - avg_latency / 60000)

        try:
            last_used = datetime.fromisoformat(records[-1].timestamp)
            days_ago = (datetime.now() - last_used).days
            recency_score = max(0, 1 - days_ago / 30)
        except (ValueError, IndexError):
            recency_score = 0.5

        total_score = 0.6 * success_rate + 0.2 * latency_score + 0.2 * recency_score

        return {
            "score": round(total_score, 3),
            "n_calls": n_total,
            "success_rate": round(success_rate, 3),
            "avg_latency_ms": round(avg_latency, 1),
            "recency": round(recency_score, 3),
        }

    def get_repair_suggestion(self, tool_name: str, error_msg: str) -> list[str]:
        """获取工具修复建议"""
        suggestions = []
        error_lower = error_msg.lower()

        for pattern, strategies in self.repair_strategies.items():
            if pattern in error_lower:
                suggestions.extend(strategies)

        if not suggestions:
            suggestions.append(f"检查 {tool_name} 的输入参数是否正确")
            suggestions.append("查看工具文档确认使用方式")

        return suggestions[:3]

    def get_all_scores(self) -> dict:
        """获取所有工具的评分"""
        return {
            name: self.get_tool_score(name)
            for name in self.tool_registry
        }

    def get_summary(self) -> dict:
        """获取工具治理摘要"""
        return {
            "total_tools": len(self.tool_registry),
            "deprecated_tools": len(self.deprecated_tools),
            "tool_scores": self.get_all_scores(),
            "total_executions": sum(len(v) for v in self.performance_log.values()),
        }


# ═══════════════════════════════════════════════════════
# 6. 自改进循环 (Self-Improvement Loop)
# ═══════════════════════════════════════════════════════

class SelfImprovementLoop:
    """自改进循环 — 整合三大进化机制

    对应论文 Section 6.4: Self-Improvement Loop
    流程: 执行 → 信号收集 → 梯度生成 → 进化 → 验证 → 固化
    """

    def __init__(self, initial_prompt: str, llm_fn: Callable = None):
        self.signal_collector = SignalCollector(trigger_threshold=5)
        self.prompt_evolver = PromptEvolver(initial_prompt, llm_fn)
        self.experience_graph = ExperienceGraph()
        self.tool_governance = ToolGovernance()

        self.loop_count = 0
        self.is_enabled = True

    def collect_signal(self, signal: ExecutionSignal):
        """收集执行信号"""
        if not self.is_enabled:
            return
        self.signal_collector.collect(signal)

        # 同步更新经验图谱
        self.experience_graph.process_signal(
            signal.signal_type.value,
            signal.content
        )

    def record_tool_execution(self, tool_name: str, success: bool,
                              execution_time_ms: float, task_context: str = "",
                              error_message: str = ""):
        """记录工具执行"""
        record = ToolPerformanceRecord(
            tool_name=tool_name,
            success=success,
            execution_time_ms=execution_time_ms,
            task_context=task_context,
            error_message=error_message,
        )
        self.tool_governance.record_execution(record)

        # 失败时收集信号
        if not success:
            self.collect_signal(ExecutionSignal(
                signal_type=SignalType.TOOL_FAILURE,
                source=tool_name,
                content={"error": error_message, "tool": tool_name},
                severity="high",
            ))

    def should_evolve(self) -> bool:
        """判断是否应触发进化"""
        return self.is_enabled and self.signal_collector.should_trigger()

    def run_evolution(self) -> dict:
        """执行一轮进化"""
        if not self.should_evolve():
            return {"status": "skipped", "reason": "信号不足"}

        self.loop_count += 1

        # 1. 收集信号
        signals = self.signal_collector.flush()

        # 2. 生成文本梯度
        gradient = self.prompt_evolver.generate_text_gradient(signals)

        # 3. 进化 Prompt
        new_prompt = self.prompt_evolver.evolve(gradient)

        # 4. 返回进化结果
        result = {
            "status": "evolved",
            "loop_count": self.loop_count,
            "n_signals_processed": len(signals),
            "gradient_direction": gradient.direction,
            "prompt_evolution": self.prompt_evolver.get_evolution_summary(),
            "experience_graph": self.experience_graph.get_summary(),
            "tool_governance": self.tool_governance.get_summary(),
        }

        logger.info(f"[SelfImprovementLoop] 🔄 第 {self.loop_count} 轮进化完成")
        return result

    def get_current_prompt(self) -> str:
        """获取当前最优 Prompt"""
        return self.prompt_evolver.get_prompt()

    def get_status(self) -> dict:
        """获取自改进系统状态"""
        return {
            "is_enabled": self.is_enabled,
            "loop_count": self.loop_count,
            "buffer_size": len(self.signal_collector.buffer),
            "prompt_evolver": self.prompt_evolver.get_evolution_summary(),
            "experience_graph": self.experience_graph.get_summary(),
            "tool_governance": self.tool_governance.get_summary(),
            "recent_signals": [
                {"type": s.signal_type.value, "source": s.source, "severity": s.severity}
                for s in self.signal_collector.get_recent_signals(5)
            ],
        }
