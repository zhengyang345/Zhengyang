"""BPA 输出管理器 — OutputManager

基于深化设计 VI 文档实现：
- 统一输出管理接口
- OQS 评分计算
- 输出物注册与溯源
- 四类报告生成
"""

from __future__ import annotations

import hashlib
import json
import uuid
from datetime import datetime
from typing import Any, Dict, List, Optional

from utils.output_schema import (
    OutputClass, OutputMetadata, OutputUnit, PipelineStep,
    OutputQualityScore, QualityGrade, ReportType,
)
from utils.output_validation import OutputValidationExecutor


class OutputManager:
    """输出管理器 — BPA 输出的统一管理接口

    职责:
    1. 创建和注册输出单元 (OutputUnit)
    2. 执行四层验证
    3. 计算 OQS 评分
    4. 管理输出物生命周期
    """

    def __init__(self, task_id: str = ""):
        self.task_id = task_id or str(uuid.uuid4())[:8]
        self.run_id = datetime.utcnow().strftime("%Y%m%d%H%M%S")
        self._outputs: Dict[str, OutputUnit] = {}
        self._validation_results: Dict[str, Dict] = {}
        self._validator = OutputValidationExecutor()

    # ----------------------------------------------------------
    # 输出单元创建
    # ----------------------------------------------------------

    def create_output(
        self,
        pipeline_step: PipelineStep,
        content: Dict[str, Any],
        output_class: OutputClass = OutputClass.SRO,
        description: str = "",
        references: Optional[List[str]] = None,
        upstream_ou_ids: Optional[List[str]] = None,
    ) -> OutputUnit:
        """创建输出单元"""
        ou_id = f"{self.task_id}.{pipeline_step.value}.{output_class.value}.{uuid.uuid4().hex[:6]}"

        # 计算输入数据哈希
        content_str = json.dumps(content, sort_keys=True, ensure_ascii=False)
        content_hash = hashlib.sha256(content_str.encode()).hexdigest()[:16]

        metadata = OutputMetadata(
            ou_id=ou_id,
            task_id=self.task_id,
            run_id=self.run_id,
            input_data_hashes={"content": f"sha256:{content_hash}"},
            upstream_ou_ids=upstream_ou_ids or [],
        )

        ou = OutputUnit(
            ou_id=ou_id,
            output_class=output_class,
            pipeline_step=pipeline_step,
            content=content,
            metadata=metadata,
            description=description,
            references=references or [],
        )

        # 注册
        self._outputs[ou_id] = ou
        return ou

    # ----------------------------------------------------------
    # 验证
    # ----------------------------------------------------------

    def validate_output(self, ou: OutputUnit) -> Dict[str, Any]:
        """验证输出单元"""
        result = self._validator.execute_all(ou)

        # 更新 OQS 到元数据
        oqs_data = result["oqs"]
        ou.metadata.oqs_score = oqs_data["oqs_score"]
        ou.metadata.oqs_grade = oqs_data["oqs_grade"]

        # 记录质量标记
        for flag in result["layer2_statistical"].get("flags", []):
            ou.metadata.quality_flags.append({
                "layer": "statistical",
                "severity": flag["severity"],
                "rule": flag["rule"],
                "message": flag["message"],
            })

        for note in result["layer3_clinical"].get("notes", []):
            ou.metadata.quality_flags.append({
                "layer": "clinical",
                "severity": "INFO",
                "message": note,
            })

        self._validation_results[ou.ou_id] = result
        return result

    def validate_all(self) -> Dict[str, Dict]:
        """验证所有已注册的输出单元"""
        results = {}
        for ou_id, ou in self._outputs.items():
            results[ou_id] = self.validate_output(ou)
        return results

    # ----------------------------------------------------------
    # OQS 汇总
    # ----------------------------------------------------------

    def get_oqs_summary(self) -> Dict[str, Any]:
        """获取 OQS 汇总"""
        if not self._validation_results:
            self.validate_all()

        scores = []
        grades = {"A": 0, "B": 0, "C": 0, "D": 0}
        for ou_id, result in self._validation_results.items():
            oqs = result["oqs"]
            scores.append(oqs["oqs_score"])
            grades[oqs["oqs_grade"]] += 1

        avg_oqs = sum(scores) / max(len(scores), 1)
        overall_grade = QualityGrade.A if avg_oqs >= 0.90 else (
            QualityGrade.B if avg_oqs >= 0.75 else (
                QualityGrade.C if avg_oqs >= 0.60 else QualityGrade.D
            )
        )

        return {
            "task_id": self.task_id,
            "n_outputs": len(self._outputs),
            "average_oqs": round(avg_oqs, 4),
            "overall_grade": overall_grade.value,
            "grade_distribution": grades,
            "submission_decision": "可以直接提交" if avg_oqs >= 0.90 else (
                "需要小幅修正" if avg_oqs >= 0.75 else (
                    "需要显著修正" if avg_oqs >= 0.60 else "需要重新分析"
                )
            ),
        }

    # ----------------------------------------------------------
    # 输出物查询
    # ----------------------------------------------------------

    def get_output(self, ou_id: str) -> Optional[OutputUnit]:
        """获取指定输出单元"""
        return self._outputs.get(ou_id)

    def get_outputs_by_step(self, step: PipelineStep) -> List[OutputUnit]:
        """获取指定步骤的所有输出"""
        return [ou for ou in self._outputs.values() if ou.pipeline_step == step]

    def get_outputs_by_class(self, output_class: OutputClass) -> List[OutputUnit]:
        """获取指定类别的所有输出"""
        return [ou for ou in self._outputs.values() if ou.output_class == output_class]

    def list_all(self) -> List[Dict[str, str]]:
        """列出所有输出单元摘要"""
        return [
            {
                "ou_id": ou.ou_id,
                "output_class": ou.output_class.value,
                "pipeline_step": ou.pipeline_step.value,
                "description": ou.description,
                "oqs_score": str(ou.metadata.oqs_score) if ou.metadata.oqs_score else "N/A",
                "oqs_grade": ou.metadata.oqs_grade or "N/A",
                "n_references": str(len(ou.references)),
            }
            for ou in self._outputs.values()
        ]

    # ----------------------------------------------------------
    # 溯源图
    # ----------------------------------------------------------

    def get_provenance_graph(self) -> Dict[str, Any]:
        """获取输出物溯源图"""
        nodes = []
        edges = []
        for ou in self._outputs.values():
            nodes.append({
                "id": ou.ou_id,
                "step": ou.pipeline_step.value,
                "class": ou.output_class.value,
                "oqs": ou.metadata.oqs_score,
            })
            for upstream_id in ou.metadata.upstream_ou_ids:
                edges.append({
                    "from": upstream_id,
                    "to": ou.ou_id,
                })
        return {"nodes": nodes, "edges": edges}
