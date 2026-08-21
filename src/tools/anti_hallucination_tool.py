"""
Anti-Hallucination Validation Tools for BPA Agent.

Provides fact-checking, statistical consistency validation, reference verification,
and claim grounding to prevent AI hallucination in biomarker analysis outputs.
"""
import json
import re
from typing import Optional
from langchain.tools import tool
from coze_coding_utils.log.write_log import request_context
from coze_coding_utils.runtime_ctx.context import new_context
from utils.literature_references import get_all_references


# ============================================================
# Known gene/protein database for biomarker validation
# ============================================================
KNOWN_GENES = {
    # Driver genes
    "EGFR", "ALK", "ROS1", "BRAF", "KRAS", "NRAS", "PIK3CA", "PTEN", "TP53",
    "MYC", "ERBB2", "HER2", "MET", "RET", "NTRK1", "NTRK2", "NTRK3", "FGFR1",
    "FGFR2", "FGFR3", "IDH1", "IDH2", "FLT3", "JAK2", "ABL1", "KIT", "PDGFRA",
    # Cell cycle
    "CCNE1", "CCND1", "CCNA2", "CDK4", "CDK6", "CDK2", "RB1", "E2F1",
    "CDC25A", "CDC25B", "CDC25C", "WEE1", "WEE2", "PKMYT1", "CHEK1", "CHEK2",
    "ATM", "ATR", "CHK1", "CHK2", "MDM2", "MDM4",
    # DNA repair / Synthetic lethality
    "BRCA1", "BRCA2", "PARP1", "PARP2", "WRN", "BLM", "RAD51", "RAD52",
    "PALB2", "BARD1", "RAD51C", "RAD51D", "XRCC2", "XRCC3",
    # Immune
    "PD1", "PDCD1", "PDL1", "CD274", "CTLA4", "LAG3", "TIGIT", "TIM3",
    "MSH2", "MSH6", "MLH1", "PMS2", "EPCAM",
    # Proliferation / Stress
    "MKI67", "PCNA", "TOP2A", "BIRC5", "AURKA", "AURKB", "BUB1", "BUBR1",
    "MAD2L1", "TTK", "PLK1",
    # Escape / EMT
    "AXL", "MET", "IGF1R", "FGFR1", "ERBB3", "NF1", "NF2", "STK11", "KEAP1",
    "VIM", "CDH1", "CDH2", "ZEB1", "SNAI1", "SNAI2", "TWIST1",
    # Other common biomarkers
    "TMB", "MSI", "HRD", "LOH", "TAI", "LST",
    "ABCB1", "ABCC1", "ABCG2",
    "AR", "ESR1", "PGR", "HER2",
}

# Known drug-target pairs for cross-validation
KNOWN_DRUG_TARGETS = {
    "PARP": ["BRCA1", "BRCA2", "PALB2", "RAD51", "ATM", "CHEK2", "WRN"],
    "PKMYT1": ["CCNE1", "CDC25B", "WRN", "MKI67", "WEE1", "CHEK1", "TP53"],
    "WEE1": ["TP53", "CCNE1", "MKI67", "CDK4", "CDK6"],
    "BRAF": ["BRAF", "KRAS", "NRAS", "EGFR", "MEK1", "MEK2"],
    "EGFR": ["EGFR", "ALK", "ROS1", "MET", "KRAS", "NRAS", "BRAF"],
    "PD1_PDL1": ["PD1", "PDL1", "TMB", "MSI", "MSH2", "MSH6", "MLH1", "PMS2"],
    "HER2": ["ERBB2", "HER2", "PIK3CA", "PTEN", "AKT1"],
    "CDK4_6": ["CCND1", "CDK4", "CDK6", "RB1", "CDKN2A", "CDKN1A"],
}

# Valid statistical ranges
STAT_RANGES = {
    "auc": (0.5, 1.0),
    "accuracy": (0.0, 1.0),
    "sensitivity": (0.0, 1.0),
    "specificity": (0.0, 1.0),
    "ppv": (0.0, 1.0),
    "npv": (0.0, 1.0),
    "f1_score": (0.0, 1.0),
    "r2": (-1.0, 1.0),
    "p_value": (0.0, 1.0),
    "mpsi_score": (0.0, 1.0),
    "response_rate": (0.0, 1.0),
    "missing_rate": (0.0, 1.0),
    "sparsity": (0.0, 1.0),
    "q30": (0.0, 1.0),
    "alignment_rate": (0.0, 1.0),
}


def _check_statistical_consistency(claims: dict) -> list:
    """Check statistical claims for internal consistency."""
    issues = []

    # Check ranges
    for key, value in claims.items():
        if not isinstance(value, (int, float)):
            continue
        key_lower = key.lower()
        for range_key, (lo, hi) in STAT_RANGES.items():
            if range_key in key_lower:
                if not (lo <= value <= hi):
                    issues.append({
                        "type": "range_violation",
                        "claim": f"{key}={value}",
                        "expected": f"[{lo}, {hi}]",
                        "severity": "CRITICAL",
                    })
                break

    # AUC must be >= accuracy for balanced datasets
    auc = claims.get("auc") or claims.get("AUC")
    acc = claims.get("accuracy") or claims.get("Accuracy")
    if auc and acc and isinstance(auc, (int, float)) and isinstance(acc, (int, float)):
        if auc < acc - 0.15:
            issues.append({
                "type": "auc_accuracy_inconsistency",
                "claim": f"AUC={auc} < Accuracy={acc}",
                "expected": "AUC should be >= accuracy for balanced datasets",
                "severity": "HIGH",
            })

    # CI must contain the point estimate
    score = claims.get("mpsi_score") or claims.get("score")
    ci_lower = claims.get("ci_lower") or claims.get("lower_95")
    ci_upper = claims.get("ci_upper") or claims.get("upper_95")
    if score and ci_lower and ci_upper:
        try:
            if not (float(ci_lower) <= float(score) <= float(ci_upper)):
                issues.append({
                    "type": "ci_mismatch",
                    "claim": f"score={score} not in CI [{ci_lower}, {ci_upper}]",
                    "expected": "Point estimate must lie within confidence interval",
                    "severity": "CRITICAL",
                })
        except (ValueError, TypeError):
            pass

    # Weights must sum to ~1
    weights = {k: v for k, v in claims.items() if "weight" in k.lower() and isinstance(v, (int, float))}
    if weights:
        total = sum(weights.values())
        if abs(total - 1.0) > 0.05:
            issues.append({
                "type": "weight_normalization",
                "claim": f"weights sum to {total:.4f}",
                "expected": "weights should sum to 1.0",
                "severity": "HIGH",
            })

    return issues


def _check_biomarker_grounding(biomarkers: list) -> list:
    """Check that biomarker names are known genes/proteins."""
    issues = []
    for bm in biomarkers:
        bm_upper = bm.strip().upper()
        # Check if it's a known gene
        if bm_upper not in KNOWN_GENES:
            # Check if it contains a known gene name
            found = False
            for gene in KNOWN_GENES:
                if gene in bm_upper or bm_upper in gene:
                    found = True
                    break
            if not found:
                issues.append({
                    "type": "unknown_biomarker",
                    "claim": f"'{bm}' not found in gene database",
                    "expected": "Biomarker should be a known gene/protein/signature",
                    "severity": "MEDIUM",
                })
    return issues


def _check_drug_target_consistency(drug_target: str, biomarkers: list) -> list:
    """Check that biomarkers are biologically plausible for the drug target."""
    issues = []
    drug_upper = drug_target.upper()

    # Find matching drug category
    matched_targets = []
    for key, genes in KNOWN_DRUG_TARGETS.items():
        if key in drug_upper or any(g in drug_upper for g in genes[:2]):
            matched_targets = genes
            break

    if not matched_targets:
        return issues  # Unknown drug, skip check

    # Check if biomarkers are in the expected set
    bm_genes = set()
    for bm in biomarkers:
        bm_upper = bm.strip().upper()
        for gene in KNOWN_GENES:
            if gene == bm_upper or gene in bm_upper:
                bm_genes.add(gene)
                break

    unexpected = bm_genes - set(matched_targets) - {"TMB", "MSI", "HRD"}
    if unexpected and len(unexpected) > len(bm_genes) * 0.5:
        issues.append({
            "type": "drug_target_mismatch",
            "claim": f"Biomarkers {unexpected} not biologically linked to {drug_target}",
            "expected": f"Expected biomarkers from: {matched_targets}",
            "severity": "HIGH",
        })

    return issues


def _check_reference_grounding(ref_ids: list, valid_refs: set) -> list:
    """Check that all cited references exist in the database."""
    issues = []
    for ref_id in ref_ids:
        ref_clean = ref_id.strip().upper()
        if ref_clean not in valid_refs:
            issues.append({
                "type": "fabricated_reference",
                "claim": f"Reference '{ref_id}' not found in database",
                "expected": "All references must exist in the curated literature database",
                "severity": "CRITICAL",
            })
    return issues


def _extract_claims_from_text(text: str) -> dict:
    """Extract numerical claims from text for validation."""
    claims = {}

    # Extract AUC
    auc_match = re.search(r'AUC[=:]\s*(0?\.\d+)', text, re.IGNORECASE)
    if auc_match:
        claims["auc"] = float(auc_match.group(1))

    # Extract accuracy
    acc_match = re.search(r'(?:accuracy|准确率)[=:]\s*(0?\.\d+)', text, re.IGNORECASE)
    if acc_match:
        claims["accuracy"] = float(acc_match.group(1))

    # Extract M-PSI score
    mpsi_match = re.search(r'M-?PSI[=:]\s*(0?\.\d+)', text, re.IGNORECASE)
    if mpsi_match:
        claims["mpsi_score"] = float(mpsi_match.group(1))

    # Extract percentages
    for pattern, key in [
        (r'(?:response|响应)率[=:]\s*(\d+)%', "response_rate_pct"),
        (r'(?:missing|缺失)率[=:]\s*(0?\.\d+)', "missing_rate"),
        (r'(?:sparsity|稀疏度)[=:]\s*(0?\.\d+)', "sparsity"),
    ]:
        match = re.search(pattern, text, re.IGNORECASE)
        if match:
            val = match.group(1)
            if "pct" in key:
                claims[key] = float(val) / 100.0
            else:
                claims[key] = float(val)

    return claims


def _extract_biomarkers_from_text(text: str) -> list:
    """Extract biomarker/gene names from text."""
    biomarkers = []
    # First remove REF-xxx patterns to avoid matching M01, Z99 etc.
    text_no_refs = re.sub(r'REF-[A-Z0-9]+', '', text)
    # Match gene-like patterns (2-10 uppercase letters/numbers)
    # Use lookahead to handle Chinese characters after gene names
    gene_pattern = r'\b([A-Z][A-Z0-9]{1,9})(?=[^A-Za-z0-9]|$)'
    matches = re.findall(gene_pattern, text_no_refs)
    for m in matches:
        # Filter out common non-gene terms
        if m not in {"DNA", "RNA", "NGS", "WES", "CNV", "PCR", "FDA", "NMPA",
                      "AUC", "MSE", "GAM", "LASSO", "SVM", "GAT", "VAE", "DAE",
                      "CV", "CI", "OR", "HR", "PFS", "OS", "ORR", "DCR",
                      "CCLE", "PDX", "TCGA", "NSCLC", "BRCA", "HRD", "TMB",
                      "PASS", "FAIL", "REF", "DOI", "PMID", "AIC", "BIC",
                      "M_Driver", "M_SynLethal", "M_Stress", "M_Escape",
                      "G2", "G1", "ATP", "LOF", "PSI", "MPSI",
                      "SMOTE", "DESEQ", "EDGER", "COMBAT", "HISAT", "STAR",
                      "BWA", "GATK", "FISH", "IHC", "FFPE", "FFPE",
                      "IVDR", "PMA", "TRIPOD", "CONSORT", "DCA",
                      "NEJM", "NATURE", "SCIENCE", "CELL", "LANCET", "JAMA",
                      "JSON", "API", "HTTP", "URL", "UUID"}:
            # Also skip patterns that look like reference IDs (e.g., M01, Z99)
            if not re.match(r'^[A-Z]\d{2,}$', m):
                biomarkers.append(m)
    return list(set(biomarkers))


def _extract_ref_ids_from_text(text: str) -> list:
    """Extract reference IDs from text."""
    return re.findall(r'REF-[A-Z]\d+', text)


# ============================================================
# Tool 1: Comprehensive hallucination check
# ============================================================

# Known reference ID mapping (REF-xxx -> topic key)
_REF_ID_MAP = {
    "REF-M01": "driver_dependency", "REF-M02": "synthetic_lethality",
    "REF-M03": "cellular_stress", "REF-M04": "bypass_escape",
    "REF-M05": "gam", "REF-M06": "pareto", "REF-M07": "combat",
    "REF-M08": "transfer_learning", "REF-M09": "group_lasso",
    "REF-M10": "mpsi", "REF-M11": "phased_training",
    "REF-S01": "wes_processing", "REF-S02": "rna_processing",
    "REF-S03": "panel_processing", "REF-S04": "feature_selection",
    "REF-S05": "autoencoder", "REF-S06": "leakage_prevention",
    "REF-F01": "tcga_pan_cancer", "REF-F02": "depmap",
    "REF-F03": "basket_trial", "REF-F04": "dca",
    "REF-P01": "msi_dmmr", "REF-P02": "tmb", "REF-P03": "ntrk",
    "REF-P04": "brca_hrd", "REF-P05": "braf_v600e",
    "REF-P06": "prompt_evolution", "REF-P07": "experience_graph",
}

def _get_ref_database():
    """Build reference database with REF-xxx IDs."""
    _all_refs = get_all_references()
    _ref_db = {}
    # Build a flat lookup of all references by their topic key
    _flat_refs = {}
    for _category, _refs in _all_refs.items():
        if isinstance(_refs, dict):
            for _topic_key, _ref_data in _refs.items():
                _flat_refs[_topic_key] = _ref_data
    # Map REF-xxx IDs to reference data using _REF_ID_MAP
    for _ref_id, _topic_key in _REF_ID_MAP.items():
        if _topic_key in _flat_refs:
            _ref_db[_ref_id] = _flat_refs[_topic_key]
    # Also keep original topic keys for backward compatibility
    _ref_db.update(_flat_refs)
    return _ref_db


@tool
def verify_output_facts(
    agent_output: str,
    tool_outputs: str = "",
    drug_target: str = "",
) -> str:
    """对Agent输出进行全面事实核查，检测潜在幻觉。

    检查项包括：
    1. 统计一致性：AUC/准确率/CI等数值是否在合理范围内
    2. 生物标志物验证：基因名是否为已知基因/蛋白
    3. 药物-靶点一致性：标志物是否与药物靶点生物学关联
    4. 引用验证：所有REF-xxx引用是否存在于文献数据库
    5. 声明溯源：每个数值声明是否可追溯到工具输出

    Args:
        agent_output: Agent生成的文本输出（报告/结论）
        tool_outputs: 工具返回的原始输出（JSON字符串），用于交叉验证
        drug_target: 药物靶点名称（用于靶点一致性检查）

    Returns:
        JSON格式的核查报告
    """
    ctx = request_context.get() or new_context(method="verify_output_facts")

    issues = []
    claims = {}

    # 1. Extract and validate statistical claims
    claims = _extract_claims_from_text(agent_output)
    if tool_outputs:
        try:
            tool_data = json.loads(tool_outputs) if isinstance(tool_outputs, str) else tool_outputs
            if isinstance(tool_data, dict):
                claims.update({k: v for k, v in tool_data.items() if isinstance(v, (int, float))})
        except (json.JSONDecodeError, TypeError):
            pass

    stat_issues = _check_statistical_consistency(claims)
    issues.extend(stat_issues)

    # 2. Extract and validate biomarkers
    biomarkers = _extract_biomarkers_from_text(agent_output)
    bm_issues = _check_biomarker_grounding(biomarkers)
    issues.extend(bm_issues)

    # 3. Drug-target consistency
    if drug_target:
        dt_issues = _check_drug_target_consistency(drug_target, biomarkers)
        issues.extend(dt_issues)

    # 4. Reference verification
    ref_ids = _extract_ref_ids_from_text(agent_output)

    valid_refs = set(_get_ref_database().keys())
    ref_issues = _check_reference_grounding(ref_ids, valid_refs)
    issues.extend(ref_issues)

    # 5. Cross-validate agent claims against tool outputs
    cross_validation_issues = []
    if tool_outputs:
        try:
            tool_data = json.loads(tool_outputs) if isinstance(tool_outputs, str) else tool_outputs
            if isinstance(tool_data, dict):
                # Check if agent-reported AUC matches tool output
                agent_auc = claims.get("auc")
                tool_auc = tool_data.get("auc") or tool_data.get("AUC")
                if agent_auc and tool_auc and abs(float(agent_auc) - float(tool_auc)) > 0.01:
                    cross_validation_issues.append({
                        "type": "auc_mismatch",
                        "claim": f"Agent reports AUC={agent_auc}, tool output AUC={tool_auc}",
                        "expected": "Agent output must match tool output exactly",
                        "severity": "CRITICAL",
                    })

                # Check M-PSI score
                agent_mpsi = claims.get("mpsi_score")
                tool_mpsi = tool_data.get("mpsi_score")
                if agent_mpsi and tool_mpsi and abs(float(agent_mpsi) - float(tool_mpsi)) > 0.01:
                    cross_validation_issues.append({
                        "type": "mpsi_mismatch",
                        "claim": f"Agent reports M-PSI={agent_mpsi}, tool output M-PSI={tool_mpsi}",
                        "expected": "Agent output must match tool output exactly",
                        "severity": "CRITICAL",
                    })
        except (json.JSONDecodeError, TypeError):
            pass
    issues.extend(cross_validation_issues)

    # Summary
    critical_count = sum(1 for i in issues if i.get("severity") == "CRITICAL")
    high_count = sum(1 for i in issues if i.get("severity") == "HIGH")
    medium_count = sum(1 for i in issues if i.get("severity") == "MEDIUM")

    if critical_count > 0:
        verdict = "FAIL"
        quality_gate = "BLOCKED"
    elif high_count > 2:
        verdict = "WARNING"
        quality_gate = "REVIEW"
    else:
        verdict = "PASS"
        quality_gate = "PASS"

    result = {
        "verification_mode": "anti_hallucination",
        "quality_gate": quality_gate,
        "verdict": verdict,
        "summary": {
            "total_issues": len(issues),
            "critical": critical_count,
            "high": high_count,
            "medium": medium_count,
        },
        "checks_performed": {
            "statistical_consistency": len(stat_issues),
            "biomarker_grounding": len(bm_issues),
            "drug_target_consistency": len([i for i in issues if i["type"] == "drug_target_mismatch"]),
            "reference_verification": len(ref_issues),
            "cross_validation": len(cross_validation_issues),
        },
        "extracted_claims": claims,
        "extracted_biomarkers": biomarkers[:20],
        "extracted_references": ref_ids,
        "issues": issues,
        "anti_hallucination_guidelines": {
            "rule_1": "所有数值必须来自工具输出，禁止编造",
            "rule_2": "所有参考文献必须使用REF-xxx格式，禁止编造不存在的引用",
            "rule_3": "基因名必须是已知基因/蛋白，禁止编造不存在的基因",
            "rule_4": "统计指标必须在合理范围内（AUC: 0.5-1.0, P值: 0-1）",
            "rule_5": "置信区间必须包含点估计值",
            "rule_6": "权重必须归一化（总和=1.0）",
            "rule_7": "药物-标志物关联必须有生物学依据",
        },
    }

    return json.dumps(result, ensure_ascii=False, indent=2)


# ============================================================
# Tool 2: Anti-hallucination guard for report generation
# ============================================================
@tool
def ground_report_to_tools(
    report_text: str,
    step_results: str = "{}",
) -> str:
    """将报告文本与工具输出进行锚定，标记无法溯源的声明。

    对报告中的每个数值声明，检查是否能在工具输出中找到对应来源。
    无法溯源的声明会被标记为[UNVERIFIED]。

    Args:
        report_text: Agent生成的报告文本
        step_results: 各步骤工具输出的JSON字典

    Returns:
        锚定后的报告（含溯源标记）+ 溯源报告
    """
    ctx = request_context.get() or new_context(method="ground_report_to_tools")

    # Parse tool results
    try:
        results = json.loads(step_results) if isinstance(step_results, str) else step_results
    except (json.JSONDecodeError, TypeError):
        results = {}

    # Build a flat set of all values from tool outputs
    tool_values = set()
    tool_strings = []

    def _extract_values(obj, prefix=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                _extract_values(v, f"{prefix}.{k}")
        elif isinstance(obj, list):
            for item in obj:
                _extract_values(item, prefix)
        elif isinstance(obj, (int, float)):
            tool_values.add(round(float(obj), 4))
            tool_strings.append(f"{prefix}={obj}")
        elif isinstance(obj, str):
            tool_strings.append(f"{prefix}={obj}")

    _extract_values(results)

    # Find numerical claims in report
    numerical_claims = re.findall(r'[\d]+\.[\d]+', report_text)
    verified_count = 0
    unverified_count = 0
    unverified_claims = []

    for claim in numerical_claims:
        try:
            val = float(claim)
            # Check if this value exists in tool outputs (within tolerance)
            found = any(abs(val - tv) < 0.001 for tv in tool_values)
            if found:
                verified_count += 1
            else:
                unverified_count += 1
                unverified_claims.append(claim)
        except ValueError:
            pass

    # Generate grounding report
    total_claims = verified_count + unverified_count
    grounding_rate = verified_count / total_claims if total_claims > 0 else 1.0

    result = {
        "grounding_analysis": {
            "total_numerical_claims": total_claims,
            "verified_claims": verified_count,
            "unverified_claims": unverified_count,
            "grounding_rate": f"{grounding_rate:.1%}",
            "quality_gate": "PASS" if grounding_rate >= 0.8 else "REVIEW",
        },
        "unverified_values": unverified_claims[:20],
        "anti_hallucination_recommendations": [
            "所有数值必须直接引用自工具输出，格式: '根据[工具名]结果，AUC=0.85'",
            "禁止在报告中出现工具未返回的数值",
            "对于推导计算的数值，必须展示计算过程",
            "参考文献必须使用数据库中的REF-xxx编号",
        ] if unverified_count > 0 else [
            "报告数值与工具输出完全一致，无幻觉风险",
        ],
    }

    return json.dumps(result, ensure_ascii=False, indent=2)


# ============================================================
# Tool 3: Reference fabrication detector
# ============================================================
@tool
def detect_fabricated_references(
    text: str,
) -> str:
    """检测文本中是否存在编造的参考文献。

    检查所有REF-xxx引用是否存在于文献数据库中，
    同时检测文本中是否存在看起来像引用但不是标准REF格式的伪引用。

    Args:
        text: 待检查的文本

    Returns:
        JSON格式的检测结果
    """
    ctx = request_context.get() or new_context(method="detect_fabricated_references")


    valid_refs = set(_get_ref_database().keys())

    # 1. Check standard REF-xxx references
    ref_ids = re.findall(r'REF-[A-Z]\d+', text)
    fabricated = []
    valid_found = []
    for ref_id in ref_ids:
        if ref_id in valid_refs:
            valid_found.append(ref_id)
        else:
            fabricated.append(ref_id)

    # 2. Detect potential fake citation patterns
    fake_patterns = []
    # Pattern: "et al. (YEAR)" without REF prefix
    year_refs = re.findall(r'(?:et al\.?\s*\(?(\d{4})\)?|et al\.,\s*(\d{4}))', text)
    for match in year_refs:
        year = match[0] or match[1]
        if int(year) < 1990 or int(year) > 2026:
            fake_patterns.append(f"Suspicious year: {year}")

    # Pattern: DOI-like strings that don't match known DOIs
    doi_patterns = re.findall(r'10\.\d{4,}/[^\s,]+', text)
    known_dois = {ref.get("doi", "") for ref in _get_ref_database().values() if ref.get("doi")}
    for doi in doi_patterns:
        if doi not in known_dois:
            fake_patterns.append(f"Unverified DOI: {doi}")

    # Pattern: PMID-like numbers
    pmid_patterns = re.findall(r'PMID:\s*(\d+)', text, re.IGNORECASE)
    known_pmids = {ref.get("pmid", "") for ref in _get_ref_database().values() if ref.get("pmid")}
    for pmid in pmid_patterns:
        if pmid not in known_pmids:
            fake_patterns.append(f"Unverified PMID: {pmid}")

    result = {
        "reference_check": {
            "total_refs_cited": len(ref_ids),
            "valid_refs": len(valid_found),
            "fabricated_refs": len(fabricated),
            "quality_gate": "PASS" if len(fabricated) == 0 else "FAIL",
        },
        "fabricated_references": fabricated,
        "valid_references": valid_found,
        "suspicious_patterns": fake_patterns,
        "anti_hallucination_rules": {
            "rule_1": "所有引用必须使用REF-xxx格式（如REF-M01, REF-P06）",
            "rule_2": "禁止编造DOI或PMID",
            "rule_3": "禁止使用'et al. (YEAR)'格式引用而不提供REF编号",
            "rule_4": "引用必须来自文献数据库中的46条核心文献",
        },
    }

    return json.dumps(result, ensure_ascii=False, indent=2)
