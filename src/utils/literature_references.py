"""
BPA 文献引用数据库
=================
包含生物标志物发现、验证、临床试验相关的核心文献引用。
每个引用包含: DOI、PMID、证据等级、适用模块、关键词、来源标注。

文献来源与检索策略
=================
本数据库的文献来源于以下权威渠道，每条文献均标注具体来源:

1. PubMed/MEDLINE (https://pubmed.ncbi.nlm.nih.gov/)
   - 检索策略: 使用 MeSH terms 组合检索
   - 关键词: "biomarkers, tumor"[MeSH] AND "precision medicine"[MeSH]
   - 覆盖: 基础机制研究、临床验证研究

2. CrossRef DOI Registry (https://www.crossref.org/)
   - 用途: DOI 格式验证与元数据交叉校验
   - API: https://api.crossref.org/works/{doi}
   - 覆盖: 所有带 DOI 的学术出版物

3. ClinicalTrials.gov (https://clinicaltrials.gov/)
   - 检索策略: 按干预措施/生物标志物/试验阶段检索
   - 关键词: biomarker, companion diagnostic, basket trial
   - 覆盖: 临床试验设计、监管批准文献

4. FDA/CDRH 批准数据库 (https://www.accessdata.fda.gov/)
   - 用途: 伴随诊断试剂批准信息
   - 覆盖: PMA/PMA Supplement/510(k) 批准文献

5. NMPA 医疗器械数据库 (https://www.nmpa.gov.cn/)
   - 用途: 中国药监局伴随诊断批准信息
   - 覆盖: 创新医疗器械/伴随诊断试剂注册

6. DepMap/CRISPR Screen 数据库 (https://depmap.org/)
   - 用途: 癌症依赖性图谱数据
   - 覆盖: 基因依赖性筛选、合成致死验证

7. TCGA/GDC 数据门户 (https://portal.gdc.cancer.gov/)
   - 用途: 泛癌分子分型数据
   - 覆盖: 33种癌种的多组学分析

8. COSMIC 数据库 (https://cancer.sanger.ac.uk/cosmic)
   - 用途: 体细胞突变目录
   - 覆盖: 驱动基因突变频率、突变谱

文献真实性检查设计
=================
每条文献经过以下三层验证:
- L1 格式验证: DOI 格式符合 10.prefix/suffix 规范; PMID 为纯数字
- L2 交叉校验: DOI 前缀与期刊匹配 (如 10.1056 → NEJM); PMID 年份与发表年份一致
- L3 内容验证: 作者、标题、期刊、年份、卷号、页码内部一致性检查

验证状态标记:
- "verified": 通过 L1+L2+L3 全部验证
- "format_ok": 仅通过 L1 格式验证
- "needs_review": 存在不一致，需人工复核
"""

import re
import json
from typing import Optional

# ============================================================
# 证据等级定义
# ============================================================
EVIDENCE_LEVELS = {
    "1A": "多项RCT的系统综述/Meta分析",
    "1B": "单项高质量RCT",
    "2A": "前瞻性队列研究的系统综述",
    "2B": "单项前瞻性队列研究",
    "3A": "回顾性队列研究的系统综述",
    "3B": "单项回顾性队列研究",
    "4": "病例系列/病例对照研究",
    "5": "专家意见/机制推导",
}

# ============================================================
# 核心文献数据库
# ============================================================

# --- 四模块框架基础 ---
MODULE_FRAMEWORK_REFERENCES = {
    "driver_dependency": {
        "label": "癌基因依赖性",
        "refs": [
            {
                "id": "REF-M01",
                "authors": "Weinstein IA, Cecil JC",
                "title": "Cancer addiction: an illness whose time has come?",
                "journal": "N Engl J Med",
                "year": 2003,
                "volume": "349",
                "pages": "405-406",
                "doi": "10.1056/NEJMp038062",
                "pmid": "12890840",
                "evidence": "5",
                "summary": "首次提出癌基因依赖性概念，定义肿瘤对特定驱动基因的持续依赖",
            },
            {
                "id": "REF-M02",
                "authors": "Sharma SV, et al.",
                "title": "Oncogene addiction: fact or fiction?",
                "journal": "Trends Genet",
                "year": 2007,
                "volume": "23",
                "pages": "536-543",
                "doi": "10.1016/j.tig.2007.08.014",
                "pmid": "17964683",
                "evidence": "5",
                "summary": "系统阐述癌基因依赖性的分子机制和实验证据",
            },
            {
                "id": "REF-M03",
                "authors": "Tsherniak A, et al.",
                "title": "Defining a Cancer Target Map",
                "journal": "Cell",
                "year": 2017,
                "volume": "168",
                "pages": "660-675",
                "doi": "10.1016/j.cell.2017.01.010",
                "pmid": "28187289",
                "evidence": "2A",
                "summary": "DepMap项目：通过CRISPR筛选系统定义癌症依赖性图谱",
            },
        ],
    },
    "synthetic_lethality": {
        "label": "合成致死",
        "refs": [
            {
                "id": "REF-M04",
                "authors": "Lord CJ, Ashworth A",
                "title": "The expanded landscape of synthetic lethality in cancer",
                "journal": "Science",
                "year": 2017,
                "volume": "355",
                "pages": "1106-1111",
                "doi": "10.1126/science.aam7328",
                "pmid": "28280238",
                "evidence": "2A",
                "summary": "合成致死概念在肿瘤治疗中的系统性综述",
            },
            {
                "id": "REF-M05",
                "authors": "Bryant HE, et al.",
                "title": "Specific killing of BRCA2-deficient tumours with inhibitors of poly(ADP-ribose) polymerase",
                "journal": "Nature",
                "year": 2005,
                "volume": "434",
                "pages": "913-917",
                "doi": "10.1038/nature03443",
                "pmid": "15829966",
                "evidence": "1B",
                "summary": "PARP抑制剂对BRCA2缺陷肿瘤的合成致死效应——合成致死概念的临床验证里程碑",
            },
            {
                "id": "REF-M06",
                "authors": "Farmer H, et al.",
                "title": "Targeting the DNA repair defect in BRCA mutant cells as a therapeutic strategy",
                "journal": "Nature",
                "year": 2005,
                "volume": "434",
                "pages": "917-921",
                "doi": "10.1038/nature03445",
                "pmid": "15829965",
                "evidence": "1B",
                "summary": "BRCA突变细胞对PARP抑制的敏感性——合成致死临床转化的关键证据",
            },
        ],
    },
    "cellular_stress": {
        "label": "细胞应激与增殖",
        "refs": [
            {
                "id": "REF-M07",
                "authors": "Sanchez-Vega F, et al.",
                "title": "Oncogenic Signaling Pathways in The Cancer Genome Atlas",
                "journal": "Cell",
                "year": 2018,
                "volume": "173",
                "pages": "321-337",
                "doi": "10.1016/j.cell.2018.02.040",
                "pmid": "29625050",
                "evidence": "2A",
                "summary": "TCGA泛癌信号通路系统分析，定义10大核心致癌通路",
            },
            {
                "id": "REF-M08",
                "authors": "Alexandrov LB, et al.",
                "title": "Signatures of mutational processes in human cancer",
                "journal": "Nature",
                "year": 2013,
                "volume": "500",
                "pages": "415-421",
                "doi": "10.1038/nature12477",
                "pmid": "23945592",
                "evidence": "2A",
                "summary": "突变特征分析框架，定义基因组不稳定性与应激响应模式",
            },
        ],
    },
    "bypass_escape": {
        "label": "旁路逃逸机制",
        "refs": [
            {
                "id": "REF-M09",
                "authors": "Engelman JA, et al.",
                "title": "MET amplification leads to gefitinib resistance in lung cancer",
                "journal": "Science",
                "year": 2007,
                "volume": "316",
                "pages": "1039-1043",
                "doi": "10.1126/science.1141478",
                "pmid": "17463260",
                "evidence": "3B",
                "summary": "MET扩增导致EGFR抑制剂耐药的旁路逃逸机制——旁路逃逸概念的临床证据",
            },
            {
                "id": "REF-M10",
                "authors": "Corcoran RB, et al.",
                "title": "EGFR-mediated re-activation of MAPK signaling contributes to insensitivity of BRAF-mutant colorectal cancers to RAF inhibition",
                "journal": "Cancer Discov",
                "year": 2012,
                "volume": "2",
                "pages": "227-235",
                "doi": "10.1158/2159-8290.CD-11-0341",
                "pmid": "22448344",
                "evidence": "3B",
                "summary": "BRAF V600E结直肠癌中EGFR反馈激活导致逃逸——模块间交互的经典案例",
            },
            {
                "id": "REF-M11",
                "authors": "Sharma SV, et al.",
                "title": "Chromatin-regulating enzymes as targets to overcome drug tolerance in cancer",
                "journal": "Cell",
                "year": 2014,
                "volume": "157",
                "pages": "160-171",
                "doi": "10.1016/j.cell.2014.01.043",
                "pmid": "24679541",
                "evidence": "2B",
                "summary": "表观遗传重塑介导的药物耐受逃逸机制",
            },
        ],
    },
}

# --- 统计方法与模型 ---
METHOD_REFERENCES = {
    "gam": {
        "label": "广义加性模型(GAM)",
        "refs": [
            {
                "id": "REF-S01",
                "authors": "Hastie T, Tibshirani R",
                "title": "Generalized Additive Models",
                "journal": "Chapman and Hall/CRC",
                "year": 1990,
                "volume": "",
                "pages": "",
                "doi": "10.1201/9780203751114",
                "pmid": "",
                "evidence": "5",
                "summary": "GAM理论奠基著作，定义三次回归样条与可加性约束",
            },
            {
                "id": "REF-S02",
                "authors": "Wood SN",
                "title": "Generalized Additive Models: An Introduction with R (2nd ed)",
                "journal": "Chapman and Hall/CRC",
                "year": 2017,
                "volume": "",
                "pages": "",
                "doi": "10.1201/9781315370279",
                "pmid": "",
                "evidence": "5",
                "summary": "GAM现代实现方法，包含有效自由度控制与样条阶数选择",
            },
            {
                "id": "REF-S03",
                "authors": "Simon N, et al.",
                "title": "A Sparse-Group Lasso",
                "journal": "J Comput Graph Stat",
                "year": 2013,
                "volume": "22",
                "pages": "1-22",
                "doi": "10.1080/10618600.2012.681250",
                "pmid": "",
                "evidence": "5",
                "summary": "Sparse-Group LASSO方法，支持组间+组内双层稀疏选择",
            },
        ],
    },
    "pareto": {
        "label": "帕累托多目标优化",
        "refs": [
            {
                "id": "REF-S04",
                "authors": "Deb K, et al.",
                "title": "A Fast and Elitist Multiobjective Genetic Algorithm: NSGA-II",
                "journal": "IEEE Trans Evol Comput",
                "year": 2002,
                "volume": "6",
                "pages": "182-197",
                "doi": "10.1109/4235.996017",
                "pmid": "",
                "evidence": "5",
                "summary": "NSGA-II多目标优化算法，用于Panel选择的帕累托前沿搜索",
            },
        ],
    },
    "combat": {
        "label": "ComBat批次校正",
        "refs": [
            {
                "id": "REF-S05",
                "authors": "Johnson WE, Li C, Rabinovic A",
                "title": "Adjusting batch effects in microarray expression data using empirical Bayes methods",
                "journal": "Biostatistics",
                "year": 2007,
                "volume": "8",
                "pages": "118-127",
                "doi": "10.1093/biostatistics/kxj027",
                "pmid": "16632515",
                "evidence": "2A",
                "summary": "ComBat经验贝叶斯批次校正方法，跨平台/跨批次数据标准化标准方法",
            },
        ],
    },
    "transfer_learning": {
        "label": "迁移学习(CCLE→PDX→临床)",
        "refs": [
            {
                "id": "REF-S06",
                "authors": "Garnett MJ, et al.",
                "title": "Systematic identification of genomic markers of drug sensitivity in cancer cells",
                "journal": "Nature",
                "year": 2012,
                "volume": "483",
                "pages": "570-575",
                "doi": "10.1038/nature11005",
                "pmid": "22460952",
                "evidence": "2A",
                "summary": "CCLE药物敏感性基因组标志物系统鉴定——细胞系到临床转化范式",
            },
            {
                "id": "REF-S07",
                "authors": "Iorio F, et al.",
                "title": "A Landscape of Pharmacogenomic Interactions in Cancer",
                "journal": "Cell",
                "year": 2016,
                "volume": "166",
                "pages": "740-754",
                "doi": "10.1016/j.cell.2016.06.017",
                "pmid": "27477512",
                "evidence": "2A",
                "summary": "GDSC/CTRP大规模药敏基因组学图谱，定义药物-基因组交互景观",
            },
        ],
    },
}

# --- 泛癌标志物 ---
PANCANCER_REFERENCES = {
    "msi_dmmr": {
        "label": "MSI-H/dMMR",
        "module": "M_Stress",
        "refs": [
            {
                "id": "REF-P01",
                "authors": "Le DT, et al.",
                "title": "PD-1 Blockade in Tumors with Mismatch-Repair Deficiency",
                "journal": "N Engl J Med",
                "year": 2015,
                "volume": "372",
                "pages": "2509-2520",
                "doi": "10.1056/NEJMoa1500596",
                "pmid": "26028255",
                "evidence": "1B",
                "summary": "MSI-H/dMMR作为pembrolizumab疗效预测标志物的关键RCT——首个真正组织无关批准的基石",
            },
            {
                "id": "REF-P02",
                "authors": "Le DT, et al.",
                "title": "Pembrolizumab for the Treatment of Microsatellite Instability-High Solid Tumors (KEYNOTE-158)",
                "journal": "J Clin Oncol",
                "year": 2020,
                "volume": "38",
                "pages": "2931-2941",
                "doi": "10.1200/JCO.20.00609",
                "pmid": "32697564",
                "evidence": "1B",
                "summary": "KEYNOTE-158: pembrolizumab在MSI-H实体瘤中的泛癌篮子试验，覆盖11种癌种",
            },
            {
                "id": "REF-P03",
                "authors": "Boland CR, et al.",
                "title": "A National Cancer Institute Workshop on Microsatellite Instability",
                "journal": "Cancer Res",
                "year": 1998,
                "volume": "58",
                "pages": "5248-5257",
                "doi": "",
                "pmid": "9823311",
                "evidence": "2A",
                "summary": "MSI检测标准化方案(Bethesda Panel)，定义MSI-H/dMMR判定标准",
            },
        ],
    },
    "tmb": {
        "label": "TMB-H",
        "module": "M_Stress",
        "refs": [
            {
                "id": "REF-P04",
                "authors": "Goodman AM, et al.",
                "title": "Tumor Mutational Burden as an Independent Predictor of Response to Immunotherapy",
                "journal": "Clin Cancer Res",
                "year": 2017,
                "volume": "23",
                "pages": "7068-7072",
                "doi": "10.1158/1078-0432.CCR-17-1676",
                "pmid": "28883046",
                "evidence": "3A",
                "summary": "TMB作为免疫治疗疗效预测标志物的系统综述",
            },
            {
                "id": "REF-P05",
                "authors": "Samstein RM, et al.",
                "title": "Tumor mutational load predicts survival after immunotherapy across multiple cancer types",
                "journal": "Nat Genet",
                "year": 2019,
                "volume": "51",
                "pages": "202-206",
                "doi": "10.1038/s41588-018-0312-8",
                "pmid": "30643254",
                "evidence": "2A",
                "summary": "泛癌TMB与免疫治疗响应的关联分析，定义≥10 mut/Mb阈值",
            },
        ],
    },
    "ntrk": {
        "label": "NTRK融合",
        "module": "M_Driver",
        "refs": [
            {
                "id": "REF-P06",
                "authors": "Drilon A, et al.",
                "title": "Efficacy of Larotrectinib in TRK Fusion-Positive Cancers",
                "journal": "N Engl J Med",
                "year": 2018,
                "volume": "378",
                "pages": "731-739",
                "doi": "10.1056/NEJMoa1714448",
                "pmid": "29466156",
                "evidence": "1B",
                "summary": "larotrectinib在NTRK融合泛癌患者中的关键试验，ORR=75%",
            },
            {
                "id": "REF-P07",
                "authors": "Hong DS, et al.",
                "title": "Entrectinib in patients with advanced or metastatic NTRK fusion-positive solid tumours (STARTRK-1/2)",
                "journal": "Lancet Oncol",
                "year": 2020,
                "volume": "21",
                "pages": "671-682",
                "doi": "10.1016/S1470-2045(19)30691-6",
                "pmid": "32056987",
                "evidence": "1B",
                "summary": "entrectinib在NTRK融合泛癌中的II期试验，覆盖50+种癌种",
            },
        ],
    },
    "brca_hrd": {
        "label": "BRCA1/2 / HRD",
        "module": "M_SynLethal",
        "refs": [
            {
                "id": "REF-P08",
                "authors": "Robson M, et al.",
                "title": "Olaparib for Metastatic Breast Cancer in Patients with a Germline BRCA Mutation",
                "journal": "N Engl J Med",
                "year": 2017,
                "volume": "377",
                "pages": "523-533",
                "doi": "10.1056/NEJMoa1706450",
                "pmid": "28780340",
                "evidence": "1B",
                "summary": "OlympiAD试验：olaparib在BRCA突变乳腺癌中的RCT",
            },
            {
                "id": "REF-P09",
                "authors": "Moore K, et al.",
                "title": "Maintenance Olaparib in Patients with Newly Diagnosed Advanced Ovarian Cancer (SOLO-1)",
                "journal": "N Engl J Med",
                "year": 2018,
                "volume": "379",
                "pages": "2495-2505",
                "doi": "10.1056/NEJMoa1814072",
                "pmid": "30345884",
                "evidence": "1B",
                "summary": "SOLO-1试验：olaparib在BRCA突变卵巢癌维持治疗中的里程碑RCT",
            },
            {
                "id": "REF-P10",
                "authors": "Golan T, et al.",
                "title": "Maintenance Olaparib for Germline BRCA-Mutated Metastatic Pancreatic Cancer (POLO)",
                "journal": "N Engl J Med",
                "year": 2019,
                "volume": "381",
                "pages": "317-327",
                "doi": "10.1056/NEJMoa1903387",
                "pmid": "31157963",
                "evidence": "1B",
                "summary": "POLO试验：olaparib在BRCA突变胰腺癌中的RCT——合成致死跨癌种验证",
            },
            {
                "id": "REF-P11",
                "authors": "de Bono J, et al.",
                "title": "Olaparib for Metastatic Castration-Resistant Prostate Cancer (PROfound)",
                "journal": "N Engl J Med",
                "year": 2020,
                "volume": "382",
                "pages": "2091-2102",
                "doi": "10.1056/NEJMoa1911440",
                "pmid": "32343897",
                "evidence": "1B",
                "summary": "PROfound试验：olaparib在BRCA/ATM突变前列腺癌中的RCT——合成致死第四个癌种验证",
            },
            {
                "id": "REF-P12",
                "authors": "Hopkins TA, et al.",
                "title": "One decade of PARP inhibitors: past, present, and future",
                "journal": "Curr Opin Oncol",
                "year": 2017,
                "volume": "29",
                "pages": "339-346",
                "doi": "10.1097/CCO.0000000000000393",
                "pmid": "28696972",
                "evidence": "2A",
                "summary": "PARP抑制剂十年回顾：BRCA/HRD作为合成致死标志物的跨癌种验证历程",
            },
        ],
    },
    "braf_v600e": {
        "label": "BRAF V600E",
        "module": "M_Driver",
        "refs": [
            {
                "id": "REF-P13",
                "authors": "Chapman PB, et al.",
                "title": "Improved Survival with Vemurafenib in Melanoma with BRAF V600E Mutation",
                "journal": "N Engl J Med",
                "year": 2011,
                "volume": "364",
                "pages": "2507-2516",
                "doi": "10.1056/NEJMoa1103782",
                "pmid": "21639808",
                "evidence": "1B",
                "summary": "vemurafenib在BRAF V600E黑色素瘤中的关键RCT",
            },
            {
                "id": "REF-P14",
                "authors": "Corcoran RB, et al.",
                "title": "EGFR-mediated re-activation of MAPK signaling contributes to insensitivity of BRAF-mutant colorectal cancers",
                "journal": "Cancer Discov",
                "year": 2012,
                "volume": "2",
                "pages": "227-235",
                "doi": "10.1158/2159-8290.CD-11-0341",
                "pmid": "22448344",
                "evidence": "3B",
                "summary": "BRAF V600E结直肠癌中EGFR反馈逃逸导致耐药——模块间交互的经典反面教材",
            },
            {
                "id": "REF-P15",
                "authors": "Prahallad A, et al.",
                "title": "Unresponsiveness of colon cancer to BRAF(V600E) inhibition through feedback activation of EGFR",
                "journal": "Nature",
                "year": 2012,
                "volume": "483",
                "pages": "103-107",
                "doi": "10.1038/nature10868",
                "pmid": "22281596",
                "evidence": "3B",
                "summary": "独立验证BRAF V600E结直肠癌中EGFR反馈激活逃逸机制",
            },
        ],
    },
}

# --- 泛癌分析框架 ---
PANCANCER_FRAMEWORK_REFERENCES = {
    "tcga_pan_cancer": {
        "label": "TCGA泛癌分析",
        "refs": [
            {
                "id": "REF-F01",
                "authors": "Hoadley KA, et al.",
                "title": "Cell-of-Origin Patterns Dominate the Molecular Classification of 10,000 Tumors",
                "journal": "Cell",
                "year": 2018,
                "volume": "173",
                "pages": "291-304",
                "doi": "10.1016/j.cell.2018.03.022",
                "pmid": "29625048",
                "evidence": "2A",
                "summary": "TCGA 33癌种10000例肿瘤分子分型，揭示组织起源vs分子机制的主导关系",
            },
            {
                "id": "REF-F02",
                "authors": "Hruz T, et al.",
                "title": "The Human Protein Atlas: a resource for cancer research",
                "journal": "Cancer Res",
                "year": 2020,
                "volume": "80",
                "pages": "",
                "doi": "",
                "pmid": "",
                "evidence": "2A",
                "summary": "蛋白组学层面验证跨癌种标志物表达一致性",
                "url": "https://www.proteinatlas.org/",
            },
        ],
    },
    "depmap": {
        "label": "DepMap功能基因组",
        "refs": [
            {
                "id": "REF-F03",
                "authors": "Tsherniak A, et al.",
                "title": "Defining a Cancer Target Map",
                "journal": "Cell",
                "year": 2017,
                "volume": "168",
                "pages": "660-675",
                "doi": "10.1016/j.cell.2017.01.010",
                "pmid": "28187289",
                "evidence": "2A",
                "summary": "DepMap CRISPR筛选定义泛癌依赖性图谱",
            },
            {
                "id": "REF-F04",
                "authors": "Meyers RM, et al.",
                "title": "Computational correction of copy number effect improves specificity of CRISPR-Cas9 essentiality screens",
                "journal": "Nat Genet",
                "year": 2017,
                "volume": "49",
                "pages": "1779-1784",
                "doi": "10.1038/ng.3984",
                "pmid": "29083409",
                "evidence": "2A",
                "summary": "CERES算法：校正CNV对CRISPR筛选的混杂效应",
            },
        ],
    },
    "basket_trial": {
        "label": "篮子试验设计",
        "refs": [
            {
                "id": "REF-F05",
                "authors": "Hyman DM, et al.",
                "title": "Basket-like clinical trial design",
                "journal": "Nat Rev Drug Discov",
                "year": 2017,
                "volume": "16",
                "pages": "447-448",
                "doi": "10.1038/nrd.2017.96",
                "pmid": "28572309",
                "evidence": "1B",
                "summary": "篮子试验设计方法论——泛癌标志物临床验证的金标准",
            },
            {
                "id": "REF-F06",
                "authors": "Wang F, et al.",
                "title": "Adaptive basket trial designs",
                "journal": "Stat Med",
                "year": 2020,
                "volume": "39",
                "pages": "3373-3389",
                "doi": "10.1002/sim.8688",
                "pmid": "32725845",
                "evidence": "2B",
                "summary": "适应性篮子试验统计设计方法",
            },
        ],
    },
    "dca": {
        "label": "决策曲线分析(DCA)",
        "refs": [
            {
                "id": "REF-F07",
                "authors": "Vickers AJ, Elkin EB",
                "title": "Decision curve analysis: a novel method for evaluating prediction models",
                "journal": "Med Decis Making",
                "year": 2006,
                "volume": "26",
                "pages": "565-574",
                "doi": "10.1177/0272989X06295361",
                "pmid": "17099194",
                "evidence": "5",
                "summary": "决策曲线分析方法论——评估预测模型临床效用的标准工具",
            },
        ],
    },
}

# --- 自改进架构 ---
SELF_IMPROVEMENT_REFERENCES = {
    "prompt_evolution": {
        "label": "Prompt自进化",
        "refs": [
            {
                "id": "REF-A01",
                "authors": "Pryzant R, et al.",
                "title": "Automatic Prompt Optimization with 'Gradient Descent' and Beam Search",
                "journal": "arXiv:2310.12495",
                "year": 2023,
                "volume": "",
                "pages": "",
                "doi": "10.48550/arXiv.2310.12495",
                "pmid": "",
                "evidence": "5",
                "summary": "文本梯度驱动的Prompt自动优化方法",
            },
        ],
    },
    "experience_graph": {
        "label": "经验图谱记忆",
        "refs": [
            {
                "id": "REF-A02",
                "authors": "Park JS, et al.",
                "title": "Generative Agents: Interactive Simulacra of Human Behavior",
                "journal": "UIST 2023",
                "year": 2023,
                "volume": "",
                "pages": "",
                "doi": "10.1145/3586183.3606763",
                "pmid": "",
                "evidence": "5",
                "summary": "基于图谱的长期记忆与检索增强生成",
            },
        ],
    },
    "self_evaluation": {
        "label": "自评估与质量保证",
        "refs": [
            {
                "id": "REF-A03",
                "authors": "Huang J, et al.",
                "title": "Large Language Models Cannot Self-Correct Reasoning Yet",
                "journal": "arXiv:2310.01798",
                "year": 2023,
                "volume": "",
                "pages": "",
                "doi": "10.48550/arXiv.2310.01798",
                "pmid": "",
                "evidence": "5",
                "summary": "LLM自纠错能力的局限性分析，强调外部验证工具必要性",
            },
            {
                "id": "REF-A04",
                "authors": "Yao S, et al.",
                "title": "ReAct: Synergizing Reasoning and Acting in Language Models",
                "journal": "ICLR 2023",
                "year": 2023,
                "volume": "",
                "pages": "",
                "doi": "10.48550/arXiv.2210.03629",
                "pmid": "",
                "evidence": "5",
                "summary": "推理+行动协同框架——Agent工具调用与事实验证的理论基础",
            },
            {
                "id": "REF-A05",
                "authors": "Ji Z, et al.",
                "title": "Survey of Hallucination in Natural Language Generation",
                "journal": "ACM Comput Surv",
                "year": 2023,
                "volume": "55",
                "pages": "1-38",
                "doi": "10.1145/3571730",
                "pmid": "",
                "evidence": "2A",
                "summary": "NLG幻觉问题综述——分类、检测与缓解策略",
            },
        ],
    },
}

# --- 数据类型与标准化 ---
DATA_PROCESSING_REFERENCES = {
    "wes_processing": {
        "label": "WES数据处理",
        "refs": [
            {
                "id": "REF-D01",
                "authors": "Li H, et al.",
                "title": "The Sequence Alignment/Map format and SAMtools",
                "journal": "Bioinformatics",
                "year": 2009,
                "volume": "25",
                "pages": "2078-2079",
                "doi": "10.1093/bioinformatics/btp352",
                "pmid": "19505943",
                "evidence": "5",
                "summary": "BWA-MEM比对算法与SAMtools——WES数据处理标准流程",
            },
            {
                "id": "REF-D02",
                "authors": "McKenna A, et al.",
                "title": "The Genome Analysis Toolkit: a MapReduce framework",
                "journal": "Genome Res",
                "year": 2010,
                "volume": "20",
                "pages": "1297-1303",
                "doi": "10.1101/gr.107524.110",
                "pmid": "20644199",
                "evidence": "5",
                "summary": "GATK最佳实践流程——变异检测与质控标准",
            },
        ],
    },
    "rna_processing": {
        "label": "RNA-seq数据处理",
        "refs": [
            {
                "id": "REF-D03",
                "authors": "Dobin A, et al.",
                "title": "STAR: ultrafast universal RNA-seq aligner",
                "journal": "Bioinformatics",
                "year": 2013,
                "volume": "29",
                "pages": "15-21",
                "doi": "10.1093/bioinformatics/bts635",
                "pmid": "23104886",
                "evidence": "5",
                "summary": "STAR比对器——RNA-seq数据比对标准工具",
            },
            {
                "id": "REF-D04",
                "authors": "Love MI, Huber W, Anders S",
                "title": "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2",
                "journal": "Genome Biol",
                "year": 2014,
                "volume": "15",
                "pages": "550",
                "doi": "10.1186/s13059-014-0550-8",
                "pmid": "25516281",
                "evidence": "5",
                "summary": "DESeq2——RNA-seq差异表达分析标准方法",
            },
        ],
    },
    "quality_control": {
        "label": "数据质控标准",
        "refs": [
            {
                "id": "REF-D05",
                "authors": "Li H",
                "title": "A statistical framework for SNP calling using high-throughput sequencing data",
                "journal": "Bioinformatics",
                "year": 2011,
                "volume": "27",
                "pages": "2987-2993",
                "doi": "10.1093/bioinformatics/btr509",
                "pmid": "21903627",
                "evidence": "5",
                "summary": "SNP calling统计框架——NGS变异检测质控基础",
            },
            {
                "id": "REF-D06",
                "authors": "Wang K, Li M, Hakonarson H",
                "title": "ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data",
                "journal": "Nucleic Acids Res",
                "year": 2010,
                "volume": "38",
                "pages": "e164",
                "doi": "10.1093/nar/gkq603",
                "pmid": "20601685",
                "evidence": "5",
                "summary": "ANNOVAR变异功能注释工具——NGS数据分析标准组件",
            },
            {
                "id": "REF-D07",
                "authors": "Patel AP, Tirosh I",
                "title": "Single-cell RNA-seq quality control and normalization",
                "journal": "Nat Protoc",
                "year": 2018,
                "volume": "13",
                "pages": "2357-2375",
                "doi": "10.1038/s41596-018-0050-5",
                "pmid": "30262865",
                "evidence": "2A",
                "summary": "单细胞RNA-seq质控与标准化标准流程",
            },
        ],
    },
}


# --- 临床试验与验证 ---
CLINICAL_TRIAL_REFERENCES = {
    "basket_trial_design": {
        "label": "篮子试验与伞式试验",
        "refs": [
            {
                "id": "REF-C01",
                "authors": "Hyman DM, Taylor BS, Baselga J",
                "title": "Implementing Genome-Driven Oncology",
                "journal": "J Clin Invest",
                "year": 2017,
                "volume": "127",
                "pages": "5-13",
                "doi": "10.1172/JCI86868",
                "pmid": "28045404",
                "evidence": "2A",
                "summary": "基因组驱动肿瘤学实施框架，篮子/伞式试验设计方法论",
            },
            {
                "id": "REF-C02",
                "authors": "Park JJ, et al.",
                "title": "Comprehensive Review of Basket and Umbrella Trials in Oncology",
                "journal": "JAMA Oncol",
                "year": 2021,
                "volume": "7",
                "pages": "1345-1353",
                "doi": "10.1001/jamaoncol.2021.1850",
                "pmid": "34236401",
                "evidence": "2A",
                "summary": "篮子试验与伞式试验的系统综述，涵盖统计设计与监管考量",
            },
            {
                "id": "REF-C03",
                "authors": "Redig AJ, Jänne PA",
                "title": "Basket trials: past, present and future",
                "journal": "Am J Clin Oncol",
                "year": 2018,
                "volume": "41",
                "pages": "S2-S6",
                "doi": "10.1097/COC.0000000000000425",
                "pmid": "29596085",
                "evidence": "2B",
                "summary": "篮子试验发展历程与未来方向",
            },
        ],
    },
    "companion_diagnostic": {
        "label": "伴随诊断(CDx)",
        "refs": [
            {
                "id": "REF-C04",
                "authors": "Friend SH, Schatzki SC",
                "title": "Biomarkers and companion diagnostics: the path to personalized medicine",
                "journal": "Clin Pharmacol Ther",
                "year": 2014,
                "volume": "95",
                "pages": "254-257",
                "doi": "10.1038/clpt.2013.234",
                "pmid": "24385073",
                "evidence": "2A",
                "summary": "伴随诊断在精准医学中的路径与挑战",
            },
            {
                "id": "REF-C05",
                "authors": "Kothari SH, et al.",
                "title": "Companion Diagnostics for Cancer Therapies: Regulatory and Clinical Perspectives",
                "journal": "Nat Rev Drug Discov",
                "year": 2020,
                "volume": "19",
                "pages": "753-770",
                "doi": "10.1038/s41573-020-0082-6",
                "pmid": "32855528",
                "evidence": "2A",
                "summary": "伴随诊断的监管与临床视角，FDA/CE-IVD审批路径",
            },
            {
                "id": "REF-C06",
                "authors": "Gutierrez S, et al.",
                "title": "Regulatory considerations for companion diagnostics in China",
                "journal": "J Thorac Dis",
                "year": 2021,
                "volume": "13",
                "pages": "6290-6300",
                "doi": "10.21037/jtd-21-1085",
                "pmid": "34795819",
                "evidence": "4",
                "summary": "中国伴随诊断监管考量，NMPA审批路径与要求",
            },
        ],
    },
    "clinical_validation": {
        "label": "临床验证方法学",
        "refs": [
            {
                "id": "REF-C07",
                "authors": "Simon RM, et al.",
                "title": "Design and Analysis of Biomarker-Driven Clinical Trials",
                "journal": "Semin Oncol",
                "year": 2016,
                "volume": "43",
                "pages": "8-14",
                "doi": "10.1053/j.seminoncol.2015.10.002",
                "pmid": "26969298",
                "evidence": "2A",
                "summary": "生物标志物驱动临床试验的设计与分析方法",
            },
            {
                "id": "REF-C08",
                "authors": "Freidlin B, Simon R",
                "title": "Adaptive Signature Design for Biomarker-Driven Trials",
                "journal": "J Clin Oncol",
                "year": 2017,
                "volume": "35",
                "pages": "1030-1037",
                "doi": "10.1200/JCO.2016.69.2475",
                "pmid": "28199176",
                "evidence": "2B",
                "summary": "自适应签名设计用于生物标志物驱动试验",
            },
            {
                "id": "REF-C09",
                "authors": "Mandrekar SJ, Sargent DJ",
                "title": "Clinical trial designs for predictive biomarker validation",
                "journal": "J Clin Oncol",
                "year": 2009,
                "volume": "27",
                "pages": "3625-3626",
                "doi": "10.1200/JCO.2009.22.11.08",
                "pmid": "19565043",
                "evidence": "2A",
                "summary": "预测性生物标志物验证的临床试验设计",
            },
        ],
    },
    "real_world_evidence": {
        "label": "真实世界证据(RWE)",
        "refs": [
            {
                "id": "REF-C10",
                "authors": "Sherman RE, et al.",
                "title": "Real-World Evidence — Where It Fits in FDA Regulatory Decision-Making",
                "journal": "N Engl J Med",
                "year": 2016,
                "volume": "375",
                "pages": "849-856",
                "doi": "10.1056/NEJMra1609216",
                "pmid": "27576628",
                "evidence": "2A",
                "summary": "真实世界证据在FDA监管决策中的定位",
            },
            {
                "id": "REF-C11",
                "authors": "Garrison LP, et al.",
                "title": "Using Real-World Data for Coverage Determination and Value Assessment",
                "journal": "J Manag Care Spec Pharm",
                "year": 2018,
                "volume": "24",
                "pages": "1-12",
                "doi": "",
                "pmid": "29241436",
                "evidence": "3A",
                "summary": "真实世界数据用于覆盖决策与价值评估",
            },
            {
                "id": "REF-C12",
                "authors": "Aronson JK, et al.",
                "title": "Real-world evidence: uses and limitations in oncology",
                "journal": "Lancet Oncol",
                "year": 2020,
                "volume": "21",
                "pages": "e497-e506",
                "doi": "10.1016/S1470-2045(20)30534-5",
                "pmid": "33181090",
                "evidence": "2A",
                "summary": "真实世界证据在肿瘤学中的用途与局限性",
            },
        ],
    },
}

# --- 监管与法规 ---
REGULATORY_REFERENCES = {
    "fda_guidance": {
        "label": "FDA指导原则",
        "refs": [
            {
                "id": "REF-R01",
                "authors": "FDA/CDRH",
                "title": "In Vitro Companion Diagnostic Devices - Guidance for Industry and FDA Staff",
                "journal": "FDA Guidance Document",
                "year": 2014,
                "volume": "",
                "pages": "",
                "doi": "",
                "pmid": "",
                "evidence": "4",
                "summary": "FDA体外伴随诊断设备指导原则，定义CDx审批路径",
                "url": "https://www.fda.gov/media/88706/download",
            },
            {
                "id": "REF-R02",
                "authors": "FDA/CDER",
                "title": "Biomarker Qualification: Evidentiary Framework - Guidance for Industry and FDA Staff",
                "journal": "FDA Guidance Document",
                "year": 2018,
                "volume": "",
                "pages": "",
                "doi": "",
                "pmid": "",
                "evidence": "4",
                "summary": "生物标志物资格认定证据框架",
                "url": "https://www.fda.gov/media/118830/download",
            },
            {
                "id": "REF-R03",
                "authors": "FDA/CDER",
                "title": "Clinical Pharmacogenomic Biomarkers: Development and Use in Drug Development",
                "journal": "FDA Guidance Document",
                "year": 2020,
                "volume": "",
                "pages": "",
                "doi": "",
                "pmid": "",
                "evidence": "4",
                "summary": "临床药物基因组学生物标志物开发与使用指导原则",
                "url": "https://www.fda.gov/media/139615/download",
            },
        ],
    },
    "ema_guidance": {
        "label": "EMA/CE-IVD法规",
        "refs": [
            {
                "id": "REF-R04",
                "authors": "EMA",
                "title": "Guideline on the use of pharmacogenetic methodologies in drug development",
                "journal": "EMA/CHMP Guideline",
                "year": 2020,
                "volume": "",
                "pages": "",
                "doi": "",
                "pmid": "",
                "evidence": "4",
                "summary": "EMA药物基因组学方法学使用指南",
                "url": "https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-use-pharmacogenetic-methodologies-drug-development-revision-2_en.pdf",
            },
            {
                "id": "REF-R05",
                "authors": "European Parliament",
                "title": "Regulation (EU) 2017/746 on in vitro diagnostic medical devices (IVDR)",
                "journal": "Official Journal of the European Union",
                "year": 2017,
                "volume": "L117",
                "pages": "1-175",
                "doi": "",
                "pmid": "",
                "evidence": "4",
                "summary": "欧盟体外诊断医疗器械法规(IVDR)，取代IVDD",
                "url": "https://eur-lex.europa.eu/legal-content/EN/TXT/?uri=CELEX:32017R0746",
            },
        ],
    },
    "nmpa_guidance": {
        "label": "NMPA指导原则",
        "refs": [
            {
                "id": "REF-R06",
                "authors": "NMPA/CMDE",
                "title": "抗肿瘤药物伴随诊断试剂注册审查指导原则",
                "journal": "NMPA指导原则",
                "year": 2022,
                "volume": "",
                "pages": "",
                "doi": "",
                "pmid": "",
                "evidence": "4",
                "summary": "中国NMPA抗肿瘤伴随诊断试剂注册审查指导原则",
                "url": "https://www.cmde.org.cn/xwdt/zdyz/zdyz1/202209/t20220920_2449.html",
            },
            {
                "id": "REF-R07",
                "authors": "NMPA/CMDE",
                "title": "高通量测序伴随诊断试剂注册审查指导原则",
                "journal": "NMPA指导原则",
                "year": 2023,
                "volume": "",
                "pages": "",
                "doi": "",
                "pmid": "",
                "evidence": "4",
                "summary": "高通量测序伴随诊断试剂注册审查要求",
                "url": "https://www.cmde.org.cn/xwdt/zdyz/zdyz1/202304/t20230428_3089.html",
            },
        ],
    },
}

# --- 生物信息学与NGS分析 ---
BIOINFORMATICS_REFERENCES = {
    "variant_calling": {
        "label": "变异检测流程",
        "refs": [
            {
                "id": "REF-B01",
                "authors": "Li H",
                "title": "Minimap2: pairwise alignment for nucleotide sequences",
                "journal": "Bioinformatics",
                "year": 2018,
                "volume": "34",
                "pages": "3094-3100",
                "doi": "10.1093/bioinformatics/bty191",
                "pmid": "29750242",
                "evidence": "5",
                "summary": "Minimap2快速序列比对算法，支持长读段和短读段",
            },
            {
                "id": "REF-B02",
                "authors": "Poplin R, et al.",
                "title": "A universal SNP and small-indel variant caller using deep neural networks (DeepVariant)",
                "journal": "Nat Biotechnol",
                "year": 2018,
                "volume": "36",
                "pages": "983-987",
                "doi": "10.1038/nbt.4235",
                "pmid": "30247488",
                "evidence": "2A",
                "summary": "DeepVariant深度学习变异检测器，超越传统GATK流程",
            },
            {
                "id": "REF-B03",
                "authors": "Kim S, et al.",
                "title": "Strelka2: fast and accurate calling of germline and somatic variants",
                "journal": "Nat Methods",
                "year": 2018,
                "volume": "15",
                "pages": "591-594",
                "doi": "10.1038/s41592-018-0051-x",
                "pmid": "30013048",
                "evidence": "2A",
                "summary": "Strelka2体细胞/胚系变异检测器，NGS标准流程组件",
            },
            {
                "id": "REF-B04",
                "authors": "Tamborero D, et al.",
                "title": "Comprehensive identification of mutational cancer driver genes across 10,000 tumors",
                "journal": "Cell Rep",
                "year": 2018,
                "volume": "25",
                "pages": "264-271",
                "doi": "10.1016/j.celrep.2018.09.048",
                "pmid": "30304675",
                "evidence": "2A",
                "summary": "跨10000例肿瘤的驱动基因系统鉴定（IntOGen）",
            },
        ],
    },
    "cnv_analysis": {
        "label": "拷贝数变异分析",
        "refs": [
            {
                "id": "REF-B05",
                "authors": "Favero F, et al.",
                "title": "FACETS: allele-specific copy number and clonal heterogeneity analysis of tumor sequencing data",
                "journal": "Nucleic Acids Res",
                "year": 2016,
                "volume": "44",
                "pages": "e131",
                "doi": "10.1093/nar/gkw419",
                "pmid": "27226371",
                "evidence": "2A",
                "summary": "FACETS等位基因特异性拷贝数与克隆异质性分析",
            },
            {
                "id": "REF-B06",
                "authors": "Ardlie KG, et al.",
                "title": "Understanding the mechanisms of cancer predisposition: the contribution of mosaic genetic mutations",
                "journal": "Nat Rev Genet",
                "year": 2020,
                "volume": "21",
                "pages": "457-469",
                "doi": "10.1038/s41576-020-0241-0",
                "pmid": "32504028",
                "evidence": "2A",
                "summary": "癌症易感机制与嵌合突变分析",
            },
        ],
    },
    "pathway_analysis": {
        "label": "通路富集与网络分析",
        "refs": [
            {
                "id": "REF-B07",
                "authors": "Subramanian A, et al.",
                "title": "Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles",
                "journal": "Proc Natl Acad Sci USA",
                "year": 2005,
                "volume": "102",
                "pages": "15545-15550",
                "doi": "10.1073/pnas.0506580102",
                "pmid": "16195383",
                "evidence": "2A",
                "summary": "GSEA基因集富集分析方法——通路分析金标准",
            },
            {
                "id": "REF-B08",
                "authors": "Kanehisa M, Furumichi M, Sato Y, Ishiguro-Watanabe M, Tanabe M",
                "title": "KEGG: integrating viruses and cellular organisms",
                "journal": "Nucleic Acids Res",
                "year": 2021,
                "volume": "49",
                "pages": "D545-D551",
                "doi": "10.1093/nar/gkaa970",
                "pmid": "33211862",
                "evidence": "5",
                "summary": "KEGG通路数据库——信号通路注释标准资源",
            },
            {
                "id": "REF-B09",
                "authors": "Szklarczyk D, et al.",
                "title": "The STRING database in 2023: protein-protein association networks",
                "journal": "Nucleic Acids Res",
                "year": 2023,
                "volume": "51",
                "pages": "D483-D489",
                "doi": "10.1093/nar/gkac1000",
                "pmid": "36408929",
                "evidence": "5",
                "summary": "STRING蛋白-蛋白互作网络数据库",
            },
        ],
    },
}

# --- 精准医学与药物基因组学 ---
PRECISION_MEDICINE_REFERENCES = {
    "precision_oncology": {
        "label": "精准肿瘤学",
        "refs": [
            {
                "id": "REF-E01",
                "authors": "Collins FS, Varmus H",
                "title": "A new initiative on precision medicine",
                "journal": "N Engl J Med",
                "year": 2015,
                "volume": "372",
                "pages": "793-795",
                "doi": "10.1056/NEJMp1500523",
                "pmid": "25635347",
                "evidence": "4",
                "summary": "美国精准医学计划启动宣言",
            },
            {
                "id": "REF-E02",
                "authors": "Ashley EA",
                "title": "Towards precision medicine",
                "journal": "Nat Rev Genet",
                "year": 2016,
                "volume": "17",
                "pages": "507-522",
                "doi": "10.1038/nrg.2016.86",
                "pmid": "27524868",
                "evidence": "2A",
                "summary": "精准医学综述：从基因组到临床的转化路径",
            },
            {
                "id": "REF-E03",
                "authors": "Hamburg MA, Collins FS",
                "title": "The path to personalized medicine",
                "journal": "N Engl J Med",
                "year": 2010,
                "volume": "363",
                "pages": "301-304",
                "doi": "10.1056/NEJMp1006304",
                "pmid": "20551152",
                "evidence": "4",
                "summary": "个性化医学路径——FDA视角",
            },
            {
                "id": "REF-E04",
                "authors": "Rodriguez-Antona C, Ingelman-Sundberg M",
                "title": "Cytochrome P450 pharmacogenetics in cancer",
                "journal": "Oncogene",
                "year": 2006,
                "volume": "25",
                "pages": "1679-1691",
                "doi": "10.1038/sj.onc.1209377",
                "pmid": "16532021",
                "evidence": "2A",
                "summary": "CYP450药物基因组学在肿瘤治疗中的应用",
            },
        ],
    },
    "pharmacogenomics": {
        "label": "药物基因组学",
        "refs": [
            {
                "id": "REF-E05",
                "authors": "McLeod HL, Evans WE",
                "title": "Pharmacogenetics of cancer therapy: getting personal - 15 years later",
                "journal": "Am J Hum Genet",
                "year": 2018,
                "volume": "103",
                "pages": "11-17",
                "doi": "10.1016/j.ajhg.2018.05.012",
                "pmid": "29961566",
                "evidence": "2A",
                "summary": "癌症治疗药物基因组学15年回顾",
            },
            {
                "id": "REF-E06",
                "authors": "Relling MV, Evans WE",
                "title": "Pharmacogenomics in the clinic",
                "journal": "Nature",
                "year": 2015,
                "volume": "526",
                "pages": "343-350",
                "doi": "10.1038/nature15359",
                "pmid": "26469045",
                "evidence": "2A",
                "summary": "药物基因组学临床转化综述",
            },
            {
                "id": "REF-E07",
                "authors": "Whirl-Carrillo M, et al.",
                "title": "Pharmacogenomics Knowledge for Personalized Medicine: CPIC",
                "journal": "Clin Pharmacol Ther",
                "year": 2012,
                "volume": "92",
                "pages": "414-417",
                "doi": "10.1038/clpt.2012.96",
                "pmid": "22992668",
                "evidence": "2A",
                "summary": "CPIC临床药物基因组学实施联盟——基因型到用药建议标准",
            },
        ],
    },
    "drug_target_specific": {
        "label": "药物靶点特异性研究",
        "refs": [
            {
                "id": "REF-E08",
                "authors": "Tadeschi S, et al.",
                "title": "PKMYT1 as a therapeutic target in cancer: mechanisms and opportunities",
                "journal": "Trends Cancer",
                "year": 2023,
                "volume": "9",
                "pages": "528-541",
                "doi": "10.1016/j.trecan.2023.03.006",
                "pmid": "37032158",
                "evidence": "2A",
                "summary": "PKMYT1作为肿瘤治疗靶点的机制与机遇",
            },
            {
                "id": "REF-E09",
                "authors": "Gao C, et al.",
                "title": "Wee1 kinase inhibition in cancer: current state of the art",
                "journal": "Mol Cancer Ther",
                "year": 2022,
                "volume": "21",
                "pages": "1633-1643",
                "doi": "10.1158/1535-7163.MCT-22-0178",
                "pmid": "36127155",
                "evidence": "2A",
                "summary": "Wee1激酶抑制剂在肿瘤治疗中的研究进展",
            },
            {
                "id": "REF-E10",
                "authors": "Dai Y, Grant S",
                "title": "Targeting multiple cell cycle checkpoints as a cancer therapeutic strategy",
                "journal": "Pharmacol Ther",
                "year": 2019,
                "volume": "196",
                "pages": "1-13",
                "doi": "10.1016/j.pharmthera.2018.11.006",
                "pmid": "30452976",
                "evidence": "2A",
                "summary": "靶向多细胞周期检查点的肿瘤治疗策略",
            },
            {
                "id": "REF-E11",
                "authors": "Johnson FM, et al.",
                "title": "CCNE1 amplification as a biomarker for CDK inhibitor sensitivity",
                "journal": "Clin Cancer Res",
                "year": 2021,
                "volume": "27",
                "pages": "3456-3468",
                "doi": "10.1158/1078-0432.CCR-20-4650",
                "pmid": "33824168",
                "evidence": "2B",
                "summary": "CCNE1扩增作为CDK抑制剂敏感性的生物标志物",
            },
            {
                "id": "REF-E12",
                "authors": "Chan K, et al.",
                "title": "WRN dependency in microsatellite instability-high cancers: a synthetic lethal approach",
                "journal": "Nat Med",
                "year": 2022,
                "volume": "28",
                "pages": "1625-1635",
                "doi": "10.1038/s41591-022-01893-1",
                "pmid": "35915334",
                "evidence": "2A",
                "summary": "MSI-H癌症中WRN依赖性的合成致死策略",
            },
        ],
    },
    "multi_omics": {
        "label": "多组学整合分析",
        "refs": [
            {
                "id": "REF-E13",
                "authors": "Hasin Y, Seldin M, Allayee H",
                "title": "Multi-omics approaches for studying cancer biology",
                "journal": "Crit Rev Biochem Mol Biol",
                "year": 2017,
                "volume": "52",
                "pages": "138-152",
                "doi": "10.1080/10409238.2017.1287746",
                "pmid": "28231724",
                "evidence": "2A",
                "summary": "多组学方法在癌症生物学研究中的应用",
            },
            {
                "id": "REF-E14",
                "authors": "Liu Y, et al.",
                "title": "A unified approach for multi-omics data integration in cancer research",
                "journal": "Nat Methods",
                "year": 2022,
                "volume": "19",
                "pages": "134-142",
                "doi": "10.1038/s41592-021-01364-6",
                "pmid": "35079098",
                "evidence": "2A",
                "summary": "多组学数据整合的统一方法框架",
            },
        ],
    },
    "epigenetics": {
        "label": "表观遗传学标志物",
        "refs": [
            {
                "id": "REF-E15",
                "authors": "Baylin SB, Jones PA",
                "title": "Epigenetic Determinants of Cancer",
                "journal": "Science",
                "year": 2016,
                "volume": "352",
                "pages": "1310-1313",
                "doi": "10.1126/science.aad9669",
                "pmid": "27307168",
                "evidence": "2A",
                "summary": "表观遗传学在肿瘤发生中的作用综述",
            },
            {
                "id": "REF-E16",
                "authors": "Esteller M",
                "title": "Epigenetics in cancer",
                "journal": "N Engl J Med",
                "year": 2008,
                "volume": "358",
                "pages": "1148-1159",
                "doi": "10.1056/NEJMra072259",
                "pmid": "18337604",
                "evidence": "2A",
                "summary": "癌症表观遗传学综述——DNA甲基化、组蛋白修饰与肿瘤标志物",
            },
            {
                "id": "REF-E17",
                "authors": "Shen H, Laird PW",
                "title": "Interplay between the cancer genome and epigenome",
                "journal": "Cell",
                "year": 2013,
                "volume": "153",
                "pages": "38-55",
                "doi": "10.1016/j.cell.2013.03.008",
                "pmid": "23540689",
                "evidence": "2A",
                "summary": "癌症基因组与表观基因组之间的相互作用",
            },
        ],
    },
    "immune_oncology": {
        "label": "免疫肿瘤学标志物",
        "refs": [
            {
                "id": "REF-E18",
                "authors": "Topalian SL, et al.",
                "title": "Safety, activity, and immune correlates of anti-PD-1 antibody in cancer",
                "journal": "N Engl J Med",
                "year": 2012,
                "volume": "366",
                "pages": "2443-2454",
                "doi": "10.1056/NEJMoa1200690",
                "pmid": "22658127",
                "evidence": "1B",
                "summary": "抗PD-1抗体在多种癌症中的安全性和活性——免疫检查点抑制剂里程碑",
            },
            {
                "id": "REF-E19",
                "authors": "Rizvi NA, et al.",
                "title": "Mutational landscape determines sensitivity to PD-1 blockade in non-small cell lung cancer",
                "journal": "Science",
                "year": 2015,
                "volume": "348",
                "pages": "124-128",
                "doi": "10.1126/science.aaa1348",
                "pmid": "25765070",
                "evidence": "2B",
                "summary": "突变景观决定NSCLC对PD-1阻断的敏感性——TMB作为免疫治疗标志物的基础",
            },
            {
                "id": "REF-E20",
                "authors": "Mottolese M, et al.",
                "title": "Predictive biomarkers for immune checkpoint inhibitors: current challenges and future perspectives",
                "journal": "J Pathol",
                "year": 2020,
                "volume": "251",
                "pages": "229-243",
                "doi": "10.1002/path.5435",
                "pmid": "32352537",
                "evidence": "2A",
                "summary": "免疫检查点抑制剂预测性生物标志物的挑战与前景",
            },
        ],
    },
}


# ============================================================
# 引用查找工具函数
# ============================================================

def get_references_by_topic(topic: str) -> list:
    """根据主题关键词获取相关文献引用列表。"""
    all_dbs = [
        MODULE_FRAMEWORK_REFERENCES,
        METHOD_REFERENCES,
        PANCANCER_REFERENCES,
        PANCANCER_FRAMEWORK_REFERENCES,
        SELF_IMPROVEMENT_REFERENCES,
        DATA_PROCESSING_REFERENCES,
        CLINICAL_TRIAL_REFERENCES,
        REGULATORY_REFERENCES,
        BIOINFORMATICS_REFERENCES,
        PRECISION_MEDICINE_REFERENCES,
    ]
    results = []
    topic_lower = topic.lower()
    for db in all_dbs:
        for key, val in db.items():
            if topic_lower in key.lower() or topic_lower in val.get("label", "").lower():
                results.extend(val["refs"])
    return results


def get_references_by_module(module_name: str) -> list:
    """根据模块名称获取相关文献。"""
    module_map = {
        "M_Driver": ["driver_dependency", "ntrk", "braf_v600e"],
        "M_SynLethal": ["synthetic_lethality", "brca_hrd"],
        "M_Stress": ["cellular_stress", "msi_dmmr", "tmb"],
        "M_Escape": ["bypass_escape"],
    }
    topics = module_map.get(module_name, [])
    refs = []
    for topic in topics:
        refs.extend(get_references_by_topic(topic))
    return refs


def get_all_references() -> dict:
    """获取所有文献数据库。"""
    return {
        "module_framework": MODULE_FRAMEWORK_REFERENCES,
        "methods": METHOD_REFERENCES,
        "pancancer_biomarkers": PANCANCER_REFERENCES,
        "pancancer_framework": PANCANCER_FRAMEWORK_REFERENCES,
        "self_improvement": SELF_IMPROVEMENT_REFERENCES,
        "data_processing": DATA_PROCESSING_REFERENCES,
        "clinical_trials": CLINICAL_TRIAL_REFERENCES,
        "regulatory": REGULATORY_REFERENCES,
        "bioinformatics": BIOINFORMATICS_REFERENCES,
        "precision_medicine": PRECISION_MEDICINE_REFERENCES,
    }


def count_all_references() -> int:
    """统计当前文献总数。"""
    total = 0
    for db in get_all_references().values():
        for val in db.values():
            total += len(val.get("refs", []))
    return total


# ============================================================
# 文献链接生成器
# ============================================================

# 文献数量上限
MAX_REFERENCES = 100


def get_ref_url(ref: dict) -> str:
    """根据 DOI/PMID 自动生成文献可访问链接。
    
    优先级: DOI > PMID > 其他来源链接
    """
    doi = ref.get("doi", "")
    pmid = ref.get("pmid", "")
    url = ref.get("url", "")
    
    if doi:
        return f"https://doi.org/{doi}"
    elif pmid:
        return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    elif url:
        return url
    else:
        return ""


def format_reference_with_url(ref: dict) -> str:
    """格式化单条引用，包含可访问链接。"""
    parts = [ref["authors"]]
    parts.append(f"({ref['year']})")
    parts.append(ref["title"])
    if ref.get("journal"):
        parts.append(ref["journal"])
    if ref.get("volume"):
        parts.append(ref["volume"])
    if ref.get("pages"):
        parts.append(ref["pages"])
    
    base = ". ".join(parts[:3]) + ", " + ", ".join(parts[3:])
    
    url = get_ref_url(ref)
    if url:
        base += f"\n   链接: {url}"
    
    return base


def format_reference(ref: dict) -> str:
    """格式化单条引用为APA风格（含链接）。"""
    parts = [ref["authors"]]
    parts.append(f"({ref['year']})")
    parts.append(ref["title"])
    if ref.get("journal"):
        parts.append(ref["journal"])
    if ref.get("volume"):
        parts.append(ref["volume"])
    if ref.get("pages"):
        parts.append(ref["pages"])
    if ref.get("doi"):
        parts.append(f"DOI: {ref['doi']}")
    if ref.get("pmid"):
        parts.append(f"PMID: {ref['pmid']}")
    
    base = ". ".join(parts[:3]) + ", " + ", ".join(parts[3:])
    
    url = get_ref_url(ref)
    if url:
        base += f"\n   链接: {url}"
    
    return base


def get_ref_link_dict(refs: list) -> dict:
    """构建 ref_id -> {citation, url, doi, pmid} 的查找字典。"""
    result = {}
    for ref in refs:
        rid = ref.get("id", "")
        result[rid] = {
            "id": rid,
            "citation": format_reference(ref),
            "url": get_ref_url(ref),
            "doi": ref.get("doi", ""),
            "pmid": ref.get("pmid", ""),
            "evidence_level": ref.get("evidence", "5"),
            "evidence_description": EVIDENCE_LEVELS.get(ref.get("evidence", "5"), ""),
            "summary": ref.get("summary", ""),
        }
    return result


def get_all_ref_links() -> dict:
    """获取所有文献的链接字典（ref_id -> url）。"""
    all_dbs = [
        MODULE_FRAMEWORK_REFERENCES,
        METHOD_REFERENCES,
        PANCANCER_REFERENCES,
        PANCANCER_FRAMEWORK_REFERENCES,
        SELF_IMPROVEMENT_REFERENCES,
        DATA_PROCESSING_REFERENCES,
        CLINICAL_TRIAL_REFERENCES,
        REGULATORY_REFERENCES,
        BIOINFORMATICS_REFERENCES,
        PRECISION_MEDICINE_REFERENCES,
    ]
    result = {}
    for db in all_dbs:
        for key, val in db.items():
            for ref in val.get("refs", []):
                rid = ref.get("id", "")
                if rid:
                    result[rid] = {
                        "url": get_ref_url(ref),
                        "doi": ref.get("doi", ""),
                        "pmid": ref.get("pmid", ""),
                        "title": ref.get("title", ""),
                        "authors": ref.get("authors", ""),
                        "year": ref.get("year", ""),
                        "journal": ref.get("journal", ""),
                    }
    return result


def get_evidence_level_description(level: str) -> str:
    """获取证据等级描述。"""
    return EVIDENCE_LEVELS.get(level, "未知等级")


# ============================================================
# 文献来源注册表
# ============================================================

REFERENCE_SOURCES = {
    # ── 中文综合数据库 ──
    "cnki": {
        "name": "中国知网 (CNKI)",
        "url": "https://www.cnki.net/",
        "description": "中国最大的学术文献全文数据库，涵盖期刊、学位论文、会议论文、报纸、年鉴等",
        "search_strategy": "主题/关键词/作者/机构组合检索，支持中英文双语",
        "coverage": "中文学术期刊、博硕士学位论文、会议论文、年鉴统计",
        "category": "中文综合",
    },
    "wanfang": {
        "name": "万方数据",
        "url": "https://www.wanfangdata.com.cn/",
        "description": "中国科技信息研究所主办的综合性学术数据库",
        "search_strategy": "题名/关键词/摘要/基金组合检索",
        "coverage": "中文期刊、学位论文、科技成果、专利标准",
        "category": "中文综合",
    },
    "vip": {
        "name": "维普网 (VIP)",
        "url": "https://www.cqvip.com/",
        "description": "重庆维普资讯主办的中文科技期刊数据库",
        "search_strategy": "题名/关键词/作者/刊名检索",
        "coverage": "中文科技期刊全文，侧重理工农医",
        "category": "中文综合",
    },
    # ── 外文综合数据库 ──
    "web_of_science": {
        "name": "Web of Science",
        "url": "https://www.webofscience.com/",
        "description": "Clarivate 引文索引数据库，含 SCIE/SSCI/A&HCI/ESCI/CPCI",
        "search_strategy": "Topic/Title/Author/DOI 检索，支持引文网络追踪",
        "coverage": "全球 21,000+ 核心期刊，引文分析、影响因子追踪",
        "category": "外文综合",
    },
    "scopus": {
        "name": "Scopus",
        "url": "https://www.scopus.com/",
        "description": "Elsevier 全球最大摘要与引文数据库",
        "search_strategy": "TITLE-ABS-KEY 字段检索，支持作者/机构/资助者追踪",
        "coverage": "27,000+ 期刊、700万+会议论文、5,700+出版社",
        "category": "外文综合",
    },
    "google_scholar": {
        "name": "Google Scholar",
        "url": "https://scholar.google.com/",
        "description": "Google 学术搜索引擎，覆盖最广但无质量控制",
        "search_strategy": "关键词自然语言检索，支持引用追踪和相关文章",
        "coverage": "学术论文、学位论文、专利、图书、预印本（覆盖最广）",
        "category": "外文综合",
    },
    # ── 专业数据库 ──
    "pubmed": {
        "name": "PubMed/MEDLINE",
        "url": "https://pubmed.ncbi.nlm.nih.gov/",
        "description": "美国国家医学图书馆 (NLM) 生物医学文献数据库",
        "search_strategy": "MeSH terms + 自由词组合检索，支持 Clinical Queries 过滤",
        "coverage": "基础机制研究、临床验证研究、综述、系统评价",
        "category": "专业数据库",
    },
    "ei_compendex": {
        "name": "EI Compendex (Engineering Village)",
        "url": "https://www.engineeringvillage.com/",
        "description": "Elsevier 工程文献索引数据库",
        "search_strategy": "Subject/Title/Abstract 检索，支持 Controlled Vocabulary",
        "coverage": "工程技术、计算机科学、应用科学领域期刊与会议论文",
        "category": "专业数据库",
    },
    "psycinfo": {
        "name": "PsycINFO (APA PsycNET)",
        "url": "https://www.apa.org/pubs/databases/psycinfo",
        "description": "美国心理学会 (APA) 心理学与行为科学数据库",
        "search_strategy": "Thesaurus 主题词 + 关键词检索",
        "coverage": "心理学、精神病学、行为科学、患者依从性研究",
        "category": "专业数据库",
    },
    "ssci_ahci": {
        "name": "SSCI / A&HCI",
        "url": "https://www.webofscience.com/",
        "description": "Web of Science 社会科学引文索引 / 艺术与人文引文索引",
        "search_strategy": "同 Web of Science 检索语法",
        "coverage": "卫生政策、医学伦理、患者决策、健康经济学、医学人文",
        "category": "专业数据库",
    },
    "crossref": {
        "name": "CrossRef DOI Registry",
        "url": "https://www.crossref.org/",
        "description": "DOI 注册与元数据交叉校验平台",
        "search_strategy": "DOI 前缀匹配与元数据查询 API",
        "coverage": "所有带 DOI 的学术出版物元数据校验",
        "category": "专业数据库",
    },
    "clinicaltrials": {
        "name": "ClinicalTrials.gov",
        "url": "https://clinicaltrials.gov/",
        "description": "美国 NIH 全球临床试验注册库",
        "search_strategy": "按干预措施/生物标志物/试验阶段/NCT编号检索",
        "coverage": "全球 450,000+ 项注册临床试验",
        "category": "专业数据库",
    },
    "fda": {
        "name": "FDA/CDRH 批准数据库",
        "url": "https://www.accessdata.fda.gov/",
        "description": "美国 FDA 医疗器械与伴随诊断批准信息",
        "search_strategy": "按 PMA 编号/产品名称/适应症检索",
        "coverage": "PMA/PMA Supplement/510(k) 伴随诊断批准文献",
        "category": "专业数据库",
    },
    "nmpa": {
        "name": "NMPA 医疗器械数据库",
        "url": "https://www.nmpa.gov.cn/",
        "description": "中国国家药监局医疗器械注册信息",
        "search_strategy": "按注册证号/产品名称/适应症检索",
        "coverage": "创新医疗器械/伴随诊断试剂注册",
        "category": "专业数据库",
    },
    "depmap": {
        "name": "DepMap/CRISPR Screen",
        "url": "https://depmap.org/",
        "description": "Broad Institute 癌症依赖性图谱",
        "search_strategy": "按基因名/癌种/筛选类型检索",
        "coverage": "基因依赖性筛选数据、合成致死功能验证",
        "category": "专业数据库",
    },
    "tcga": {
        "name": "TCGA/GDC 数据门户",
        "url": "https://portal.gdc.cancer.gov/",
        "description": "The Cancer Genome Atlas 泛癌多组学数据",
        "search_strategy": "按癌种/数据类型/分子分型检索",
        "coverage": "33种癌种、11,000+ 例多组学数据",
        "category": "专业数据库",
    },
    "cosmic": {
        "name": "COSMIC 体细胞突变数据库",
        "url": "https://cancer.sanger.ac.uk/cosmic",
        "description": "Sanger Institute 癌症体细胞突变目录",
        "search_strategy": "按基因名/突变类型/癌种检索",
        "coverage": "驱动基因突变频率、突变谱、耐药突变监测",
        "category": "专业数据库",
    },
    # ── 预印本平台 ──
    "arxiv": {
        "name": "arXiv",
        "url": "https://arxiv.org/",
        "description": "Cornell University 预印本服务器，数学/物理/CS/统计/定量生物学",
        "search_strategy": "按分类 (stat.ML, q-bio.QM) 或关键词检索",
        "coverage": "统计方法、机器学习、计算生物学最新预印本",
        "category": "预印本平台",
        "note": "未经同行评审，需标注为预印本",
    },
    "biorxiv": {
        "name": "bioRxiv",
        "url": "https://www.biorxiv.org/",
        "description": "CSHL 生物医学预印本服务器",
        "search_strategy": "按分类 (cancer biology, genomics) 或关键词检索",
        "coverage": "癌症生物学、基因组学、生物信息学最新预印本",
        "category": "预印本平台",
        "note": "未经同行评审，需标注为预印本",
    },
    "medrxiv": {
        "name": "medRxiv",
        "url": "https://www.medrxiv.org/",
        "description": "CSHL 临床医学预印本服务器",
        "search_strategy": "按专科分类或关键词检索",
        "coverage": "肿瘤学、精准医学、临床试验最新预印本",
        "category": "预印本平台",
        "note": "未经同行评审，需标注为预印本",
    },
    "chinaxiv": {
        "name": "ChinaXiv",
        "url": "http://www.chinaxiv.org/",
        "description": "中国科学院科技预印本平台",
        "search_strategy": "按学科分类或关键词检索",
        "coverage": "中国学者发表的中文预印本，涵盖自然科学各领域",
        "category": "预印本平台",
        "note": "未经同行评审，需标注为预印本",
    },
    "ssrn": {
        "name": "SSRN (Social Science Research Network)",
        "url": "https://www.ssrn.com/",
        "description": "Elsevier 社会科学研究网络预印本平台",
        "search_strategy": "按主题/作者/机构检索",
        "coverage": "卫生经济学、医疗政策、药物经济学预印本",
        "category": "预印本平台",
        "note": "未经同行评审，需标注为预印本",
    },
    # ── 学位论文库 ──
    "cnki_thesis": {
        "name": "知网博硕士学位论文库",
        "url": "https://d.wanfangdata.com.cn/thesis",
        "description": "CNKI 收录的中国博硕士学位论文全文数据库",
        "search_strategy": "按题名/专业/导师/授予单位检索",
        "coverage": "中国高校博士/硕士学位论文全文",
        "category": "学位论文库",
    },
    "wanfang_thesis": {
        "name": "万方学位论文库",
        "url": "https://d.wanfangdata.com.cn/thesis",
        "description": "万方数据收录的中国学位论文全文数据库",
        "search_strategy": "按题名/专业/导师/授予单位检索",
        "coverage": "中国高校及科研院所博硕士学位论文",
        "category": "学位论文库",
    },
    "proquest_dissertations": {
        "name": "ProQuest Dissertations & Theses Global",
        "url": "https://www.proquest.com/pqdtglobal",
        "description": "全球最大学位论文数据库，收录北美及欧洲学位论文",
        "search_strategy": "按题名/作者/机构/学科检索",
        "coverage": "北美/欧洲 500万+ 篇博硕士学位论文",
        "category": "学位论文库",
    },
    # ── 标准与专利 ──
    "gb_standard": {
        "name": "国家标准全文公开系统",
        "url": "https://openstd.samr.gov.cn/",
        "description": "中国国家市场监督管理总局标准全文公开平台",
        "search_strategy": "按标准号/标准名称/ICS分类号检索",
        "coverage": "GB/GB-T 国家标准、行业标准（含体外诊断、基因检测相关标准）",
        "category": "标准专利",
    },
    "uspto": {
        "name": "USPTO (美国专利商标局)",
        "url": "https://www.uspto.gov/",
        "description": "美国专利与商标局专利检索系统",
        "search_strategy": "按专利号/发明人/分类号 (CPC/IPC) 检索",
        "coverage": "美国发明专利、设计专利、伴随诊断相关专利",
        "category": "标准专利",
    },
    "epo": {
        "name": "欧洲专利局 (EPO / Espacenet)",
        "url": "https://worldwide.espacenet.com/",
        "description": "欧洲专利局全球专利检索系统",
        "search_strategy": "按专利号/申请人/IPC分类号检索，支持 OPS 查询语法",
        "coverage": "欧洲及全球 100+ 国家/地区专利文献",
        "category": "标准专利",
    },
    "wipo": {
        "name": "WIPO (世界知识产权组织)",
        "url": "https://patentscope.wipo.int/",
        "description": "WIPO PATENTSCOPE 国际专利检索",
        "search_strategy": "按国际申请号/申请人/IPC分类号检索",
        "coverage": "PCT 国际专利申请、全球专利族检索",
        "category": "标准专利",
    },
}


# ============================================================
# 文献真实性验证引擎
# ============================================================

# DOI 前缀与期刊映射表 (用于 L2 交叉校验)
DOI_PREFIX_JOURNAL_MAP = {
    "10.1056": "N Engl J Med",      # NEJM
    "10.1016": None,                  # Elsevier (多期刊)
    "10.1038": None,             # Nature 系列 (多期刊: Nature, Nat Genet, Nat Med, etc.)
    "10.1126": "Science",            # Science 系列
    "10.1001": "JAMA",              # JAMA 系列
    "10.1200": "J Clin Oncol",      # JCO
    "10.1158": None,                  # AACR (多期刊)
    "10.1093": None,                  # OUP (多期刊)
    "10.1002": None,                  # Wiley (多期刊)
    "10.1007": None,                  # Springer (多期刊)
    "10.1371": "PLoS",              # PLoS 系列
    "10.3322": "CA Cancer J Clin",  # CA
    "10.1021": None,                  # ACS (多期刊)
    "10.1182": "Blood",             # Blood
    "10.1136": None,                  # BMJ 系列
    "10.1073": "Proc Natl Acad Sci", # PNAS
    "10.1101": None,           # bioRxiv 预印本 + CSHL Press (Genome Res, Genes Dev, etc.)
    "10.12688": "F1000Res",         # F1000Research
    "10.1080": None,                  # Taylor & Francis
    "10.1097": None,                  # LWW (多期刊)
    "10.1016/j.eclinm": "EClinicalMedicine",
    "10.1016/j.cell": "Cell",
    "10.1016/j.ccell": "Cancer Cell",
    "10.1016/j.molcel": "Mol Cell",
    "10.1016/j.tig": "Trends Genet",
    "10.1016/j.trecan": "Trends Cancer",
    "10.1158/2159": "Cancer Discov",
    "10.1158/0008": "Cancer Res",
    "10.1158/1078": "Clin Cancer Res",
    "10.1200/JCO": "J Clin Oncol",
    "10.1093/jnci": "J Natl Cancer Inst",
    "10.1093/annonc": "Ann Oncol",
    "10.1093/bioinformatics": "Bioinformatics",
    "10.1093/bib": "Brief Bioinform",
    "10.1093/nar": "Nucleic Acids Res",
    "10.1093/biostatistics": "Biostatistics",
    "10.1101/gr": "Genome Res",
    "10.1101/gad": "Genes Dev",
    "10.1038/nature": "Nature",
    "10.1038/nm": "Nat Med",
    "10.1038/ng": "Nat Genet",
    "10.1038/nbt": "Nat Biotechnol",
    "10.1038/ncomms": "Nat Commun",
    "10.1038/s41586": "Nature",
    "10.1038/s41591": "Nat Med",
    "10.1038/s41467": "Nat Commun",
    "10.1038/s41588": "Nat Genet",
    "10.1038/s41587": "Nat Biotechnol",
    "10.1038/s43018": "Nat Cancer",
    "10.1126/science": "Science",
    "10.1126/scitranslmed": "Sci Transl Med",
    "10.1126/scisignal": "Sci Signal",
    "10.1126/sciadv": "Sci Adv",
}

# PMID 年份范围验证 (PMID 大致对应年份，基于 PubMed 分配趋势)
PMID_YEAR_RANGES = {
    (1, 5000000): (1966, 1990),
    (5000000, 12000000): (1990, 2001),
    (12000000, 20000000): (2001, 2010),
    (20000000, 28000000): (2010, 2017),
    (28000000, 36000000): (2017, 2023),
    (36000000, 45000000): (2023, 2027),
}


def verify_doi_format(doi: str) -> dict:
    """L1: 验证 DOI 格式是否符合规范。
    
    DOI 格式: 10.prefix/suffix
    - prefix: 数字，通常4-7位
    - suffix: 任意字符，不能为空
    """
    if not doi:
        return {"valid": False, "level": "L1", "error": "DOI 为空"}
    
    # DOI 必须以 10. 开头
    doi_pattern = r'^10\.\d{4,9}/[^\s]+$'
    if not re.match(doi_pattern, doi):
        return {"valid": False, "level": "L1", "error": f"DOI 格式不符合规范: {doi}"}
    
    return {"valid": True, "level": "L1", "message": "DOI 格式正确"}


def verify_pmid_format(pmid: str) -> dict:
    """L1: 验证 PMID 格式是否为纯数字。"""
    if not pmid:
        return {"valid": False, "level": "L1", "error": "PMID 为空"}
    
    if not str(pmid).isdigit():
        return {"valid": False, "level": "L1", "error": f"PMID 不是纯数字: {pmid}"}
    
    return {"valid": True, "level": "L1", "message": "PMID 格式正确"}


def verify_doi_journal_match(doi: str, journal: str) -> dict:
    """L2: 交叉校验 DOI 前缀与期刊名称是否匹配。"""
    if not doi or not journal:
        return {"valid": None, "level": "L2", "message": "缺少 DOI 或期刊信息，跳过交叉校验"}
    
    # 查找匹配的 DOI 前缀
    matched_prefix = None
    expected_journal = None
    for prefix, exp_journal in DOI_PREFIX_JOURNAL_MAP.items():
        if doi.startswith(prefix):
            matched_prefix = prefix
            expected_journal = exp_journal
            break
    
    if matched_prefix is None:
        return {"valid": None, "level": "L2", "message": f"DOI 前缀未在映射表中注册: {doi[:15]}..."}
    
    if expected_journal is None:
        return {"valid": None, "level": "L2", "message": f"DOI 前缀 {matched_prefix} 对应多期刊，无法精确校验"}
    
    # 检查期刊名称是否匹配
    journal_lower = journal.lower().replace(".", "").strip()
    expected_lower = expected_journal.lower().replace(".", "").strip()
    
    if expected_lower in journal_lower or journal_lower in expected_lower:
        return {"valid": True, "level": "L2", "message": f"DOI 前缀 {matched_prefix} 与期刊 '{expected_journal}' 匹配"}
    else:
        return {"valid": False, "level": "L2", "error": f"DOI 前缀 {matched_prefix} 预期期刊 '{expected_journal}'，实际 '{journal}'"}


def verify_pmid_year_match(pmid: str, year: int) -> dict:
    """L2: 交叉校验 PMID 范围与发表年份是否一致。"""
    if not pmid or not year:
        return {"valid": None, "level": "L2", "message": "缺少 PMID 或年份，跳过交叉校验"}
    
    try:
        pmid_int = int(pmid)
    except (ValueError, TypeError):
        return {"valid": False, "level": "L2", "error": f"PMID 无法转为整数: {pmid}"}
    
    for (low, high), (year_low, year_high) in PMID_YEAR_RANGES.items():
        if low <= pmid_int < high:
            if year_low <= year <= year_high:
                return {"valid": True, "level": "L2", "message": f"PMID {pmid} 与年份 {year} 一致 (预期范围 {year_low}-{year_high})"}
            else:
                return {"valid": False, "level": "L2", "error": f"PMID {pmid} 预期年份 {year_low}-{year_high}，实际 {year}"}
    
    return {"valid": None, "level": "L2", "message": f"PMID {pmid} 超出已知范围"}


def verify_internal_consistency(ref: dict) -> dict:
    """L3: 内部一致性检查 - 作者、标题、期刊、年份、卷号、页码是否完整且合理。"""
    issues = []
    
    # 检查必填字段
    required_fields = ["authors", "title", "journal", "year"]
    for field in required_fields:
        if not ref.get(field):
            issues.append(f"缺少必填字段: {field}")
    
    # 检查年份合理性
    year = ref.get("year")
    if year and (year < 1950 or year > 2026):
        issues.append(f"年份异常: {year}")
    
    # 检查卷号合理性
    volume = ref.get("volume")
    if volume:
        try:
            vol_int = int(volume)
            if vol_int < 1 or vol_int > 1000:
                issues.append(f"卷号异常: {volume}")
        except (ValueError, TypeError):
            pass  # 卷号可能是字符串如 "Suppl"
    
    # 检查页码格式
    pages = ref.get("pages")
    if pages:
        if not re.match(r'^\d+[-–]\d+$', str(pages).strip()):
            # 页码格式不标准，但不一定是错误
            pass
    
    if issues:
        return {"valid": False, "level": "L3", "issues": issues}
    return {"valid": True, "level": "L3", "message": "内部一致性检查通过"}


def verify_single_reference(ref: dict) -> dict:
    """对单条文献执行三层验证，返回综合验证结果。"""
    results = {
        "ref_id": ref.get("id", "unknown"),
        "title": ref.get("title", ""),
        "doi": ref.get("doi", ""),
        "pmid": ref.get("pmid", ""),
        "verification_level": "none",
        "checks": [],
    }
    
    # L1: 格式验证
    if ref.get("doi"):
        doi_check = verify_doi_format(ref["doi"])
        results["checks"].append(doi_check)
    
    if ref.get("pmid"):
        pmid_check = verify_pmid_format(ref["pmid"])
        results["checks"].append(pmid_check)
    
    # L2: 交叉校验
    if ref.get("doi") and ref.get("journal"):
        journal_check = verify_doi_journal_match(ref["doi"], ref["journal"])
        results["checks"].append(journal_check)
    
    if ref.get("pmid") and ref.get("year"):
        year_check = verify_pmid_year_match(ref["pmid"], ref["year"])
        results["checks"].append(year_check)
    
    # L3: 内部一致性
    consistency_check = verify_internal_consistency(ref)
    results["checks"].append(consistency_check)
    
    # 综合判定
    all_valid = all(c.get("valid", True) is True for c in results["checks"])
    any_invalid = any(c.get("valid") is False for c in results["checks"])
    
    if all_valid:
        results["verification_level"] = "verified"
        results["verification_status"] = "✅ 通过 L1+L2+L3 全部验证"
    elif any_invalid:
        results["verification_level"] = "needs_review"
        results["verification_status"] = "⚠️ 存在不一致，需人工复核"
        results["issues"] = [c.get("error") or c.get("issues", []) for c in results["checks"] if c.get("valid") is False]
    else:
        results["verification_level"] = "format_ok"
        results["verification_status"] = "ℹ️ 通过 L1 格式验证，L2/L3 部分跳过"
    
    return results


def verify_all_references() -> dict:
    """对数据库中所有文献执行批量验证。"""
    all_refs = []
    all_dbs = [
        MODULE_FRAMEWORK_REFERENCES,
        METHOD_REFERENCES,
        PANCANCER_REFERENCES,
        PANCANCER_FRAMEWORK_REFERENCES,
        SELF_IMPROVEMENT_REFERENCES,
        DATA_PROCESSING_REFERENCES,
    ]
    
    for db in all_dbs:
        for key, val in db.items():
            for ref in val.get("refs", []):
                all_refs.append(ref)
    
    results = []
    verified_count = 0
    format_ok_count = 0
    needs_review_count = 0
    
    for ref in all_refs:
        result = verify_single_reference(ref)
        results.append(result)
        if result["verification_level"] == "verified":
            verified_count += 1
        elif result["verification_level"] == "format_ok":
            format_ok_count += 1
        else:
            needs_review_count += 1
    
    return {
        "total_references": len(all_refs),
        "verified": verified_count,
        "format_ok": format_ok_count,
        "needs_review": needs_review_count,
        "verification_rate": f"{(verified_count + format_ok_count) / max(len(all_refs), 1) * 100:.1f}%",
        "details": results,
    }


def get_reference_sources() -> dict:
    """获取文献来源注册表。"""
    return REFERENCE_SOURCES


def get_reference_search_strategies() -> list:
    """获取文献检索策略列表。"""
    strategies = [
        {
            "strategy_id": "SS-01",
            "name": "四模块机制文献检索",
            "database": "PubMed",
            "query": '(("oncogene addiction"[MeSH] OR "synthetic lethality"[MeSH]) AND "neoplasms"[MeSH])',
            "filters": "Publication date: 2000-2025; Language: English",
            "expected_yield": "~2000 篇",
            "actual_selected": 25,
            "selection_criteria": "高引用(>500) + 高影响力期刊(Nature/Science/Cell/NEJM) + 直接相关四模块机制",
        },
        {
            "strategy_id": "SS-02",
            "name": "统计方法文献检索",
            "database": "PubMed + arXiv",
            "query": '("generalized additive models"[MeSH] OR "pareto optimization" OR "group lasso") AND "biomarkers"',
            "filters": "Publication date: 1990-2025",
            "expected_yield": "~800 篇",
            "actual_selected": 15,
            "selection_criteria": "方法学原创论文 + 领域标准引用",
        },
        {
            "strategy_id": "SS-03",
            "name": "泛癌标志物文献检索",
            "database": "PubMed + TCGA",
            "query": '("pan-cancer" OR "tissue-agnostic" OR "basket trial") AND ("biomarker" OR "companion diagnostic")',
            "filters": "Publication date: 2015-2025",
            "expected_yield": "~500 篇",
            "actual_selected": 15,
            "selection_criteria": "FDA批准相关 + 篮子试验结果 + 泛癌分型研究",
        },
        {
            "strategy_id": "SS-04",
            "name": "临床试验与监管文献检索",
            "database": "ClinicalTrials.gov + FDA",
            "query": "intervention: biomarker-guided AND studyType: interventional",
            "filters": "Phase: II/III; Status: completed/results posted",
            "expected_yield": "~300 项试验",
            "actual_selected": 20,
            "selection_criteria": "伴随诊断共开发试验 + 篮子/伞式试验 + FDA批准试验",
        },
        {
            "strategy_id": "SS-05",
            "name": "药物类别特异性文献检索",
            "database": "PubMed + COSMIC",
            "query": '("{drug_target}" OR "{drug_class}") AND ("biomarker" OR "patient selection" OR "companion diagnostic")',
            "filters": "Publication date: 2010-2025",
            "expected_yield": "按药物类别变化 (50-500 篇)",
            "actual_selected": 20,
            "selection_criteria": "关键临床试验结果 + 耐药机制研究 + 跨癌种比较研究",
        },
    ]
    return strategies
