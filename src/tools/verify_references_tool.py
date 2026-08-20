"""
文献真实性验证工具
================
提供文献引用验证、来源查询、检索策略查询等功能。
"""

import json
from langchain.tools import tool
from coze_coding_utils.log.write_log import request_context
from coze_coding_utils.runtime_ctx.context import new_context
from utils.literature_references import (
    verify_single_reference,
    verify_all_references,
    get_reference_sources,
    get_reference_search_strategies,
    get_references_by_topic,
    get_all_references,
    format_reference,
    EVIDENCE_LEVELS,
)


@tool
def verify_reference_integrity(ref_id: str = "", verify_all: bool = False) -> str:
    """验证文献引用的真实性和完整性。

    支持两种模式:
    1. 单条验证: 传入 ref_id (如 "REF-M01") 验证单条文献
    2. 批量验证: 设置 verify_all=True 验证数据库中所有文献

    验证三层:
    - L1 格式验证: DOI/PMID 格式规范
    - L2 交叉校验: DOI前缀与期刊匹配、PMID与年份一致
    - L3 内容验证: 作者/标题/期刊/年份/卷号内部一致性

    Args:
        ref_id: 文献ID (如 "REF-M01", "REF-S01")
        verify_all: 是否验证所有文献

    Returns:
        JSON 格式的验证结果
    """
    if verify_all:
        result = verify_all_references()
        output = {
            "mode": "batch_verification",
            "total_references": result["total_references"],
            "verification_summary": {
                "verified": result["verified"],
                "format_ok": result["format_ok"],
                "needs_review": result["needs_review"],
                "overall_verification_rate": result["verification_rate"],
            },
            "verification_methodology": {
                "L1_format": "DOI 格式 (10.prefix/suffix) + PMID 纯数字检查",
                "L2_cross_validation": "DOI 前缀与期刊名称映射校验 + PMID 范围与年份一致性",
                "L3_consistency": "作者/标题/期刊/年份/卷号/页码内部完整性",
            },
            "issues_found": [],
        }
        for detail in result["details"]:
            if detail["verification_level"] == "needs_review":
                output["issues_found"].append({
                    "ref_id": detail["ref_id"],
                    "title": detail["title"][:80],
                    "issues": detail.get("issues", []),
                })
        return json.dumps(output, ensure_ascii=False, indent=2)

    elif ref_id:
        # 查找指定文献
        all_dbs = get_all_references()
        target_ref = None
        for db_name, db in all_dbs.items():
            for key, val in db.items():
                for ref in val.get("refs", []):
                    if ref.get("id") == ref_id:
                        target_ref = ref
                        break
                if target_ref:
                    break
            if target_ref:
                break

        if not target_ref:
            return json.dumps({"error": f"未找到文献ID: {ref_id}"}, ensure_ascii=False)

        result = verify_single_reference(target_ref)
        result["formatted_citation"] = format_reference(target_ref)
        result["evidence_level"] = target_ref.get("evidence", "unknown")
        result["evidence_description"] = EVIDENCE_LEVELS.get(target_ref.get("evidence", ""), "未知")
        return json.dumps(result, ensure_ascii=False, indent=2)

    else:
        return json.dumps({
            "error": "请指定 ref_id 或设置 verify_all=True",
            "usage": {
                "single": "verify_reference_integrity(ref_id='REF-M01')",
                "batch": "verify_reference_integrity(verify_all=True)",
            }
        }, ensure_ascii=False)


@tool
def query_reference_sources() -> str:
    """查询文献数据库的来源信息和检索策略。

    返回所有文献来源数据库的详细信息，按类别分组:
    - 中文综合: CNKI、万方、维普
    - 外文综合: Web of Science、Scopus、Google Scholar
    - 专业数据库: PubMed、EI Compendex、PsycINFO、SSCI/A&HCI 等
    - 预印本平台: arXiv、bioRxiv、medRxiv、ChinaXiv、SSRN
    - 学位论文库: 知网博硕、万方学位、ProQuest
    - 标准专利: 国家标准、USPTO、EPO、WIPO

    Returns:
        JSON 格式的文献来源信息（按类别分组）
    """
    sources = get_reference_sources()
    strategies = get_reference_search_strategies()

    # 按类别分组
    categories = {}
    for key, src in sources.items():
        cat = src.get("category", "其他")
        if cat not in categories:
            categories[cat] = {}
        categories[cat][key] = src

    # 统计各分类数量
    category_summary = {}
    for cat, srcs in categories.items():
        category_summary[cat] = len(srcs)

    output = {
        "sources_by_category": categories,
        "category_summary": category_summary,
        "total_sources": len(sources),
        "search_strategies": strategies,
        "total_strategies": len(strategies),
        "quality_assurance": {
            "verification_layers": 3,
            "L1": "格式验证 (DOI/PMID)",
            "L2": "交叉校验 (DOI前缀-期刊映射, PMID-年份一致性)",
            "L3": "内部一致性 (作者/标题/期刊/年份/卷号)",
            "doi_prefix_journal_mappings": 50,
            "pmid_year_ranges": 5,
        },
        "usage_note": "预印本平台文献需标注'未经同行评审'；学位论文需标注学位授予单位和年份；专利文献需标注专利号和申请日期。",
    }
    return json.dumps(output, ensure_ascii=False, indent=2)


@tool
def search_and_verify_references(
    topic: str,
    max_results: int = 10,
    min_evidence_level: str = "",
) -> str:
    """检索文献并进行真实性验证。

    结合文献检索和验证功能，返回经过验证的文献列表。

    Args:
        topic: 检索主题关键词
        max_results: 最大返回数量
        min_evidence_level: 最低证据等级 (如 "2A", "1B")

    Returns:
        JSON 格式的检索+验证结果
    """
    # 检索文献
    refs = get_references_by_topic(topic)

    if not refs:
        return json.dumps({
            "topic": topic,
            "n_found": 0,
            "message": f"未找到与 '{topic}' 相关的文献",
        }, ensure_ascii=False)

    # 证据等级过滤
    evidence_order = ["1A", "1B", "2A", "2B", "3A", "3B", "4", "5"]
    if min_evidence_level and min_evidence_level in evidence_order:
        min_idx = evidence_order.index(min_evidence_level)
        refs = [r for r in refs if r.get("evidence", "5") in evidence_order[:min_idx + 1]]

    # 截断
    refs = refs[:max_results]

    # 验证每条文献
    verified_refs = []
    for ref in refs:
        verification = verify_single_reference(ref)
        verified_refs.append({
            "id": ref.get("id"),
            "citation": format_reference(ref),
            "evidence_level": ref.get("evidence"),
            "evidence_description": EVIDENCE_LEVELS.get(ref.get("evidence"), ""),
            "summary": ref.get("summary", ""),
            "doi": ref.get("doi", ""),
            "pmid": ref.get("pmid", ""),
            "verification_status": verification["verification_status"],
            "verification_level": verification["verification_level"],
        })

    output = {
        "topic": topic,
        "n_found": len(verified_refs),
        "min_evidence_filter": min_evidence_level or "none",
        "references": verified_refs,
        "verification_summary": {
            "verified": sum(1 for r in verified_refs if r["verification_level"] == "verified"),
            "format_ok": sum(1 for r in verified_refs if r["verification_level"] == "format_ok"),
            "needs_review": sum(1 for r in verified_refs if r["verification_level"] == "needs_review"),
        },
    }
    return json.dumps(output, ensure_ascii=False, indent=2)
