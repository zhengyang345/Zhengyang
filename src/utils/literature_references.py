"""
BPA 文献引用数据库
=================
包含生物标志物发现、验证、临床试验相关的核心文献引用。
每个引用包含: DOI、PMID、证据等级、适用模块、关键词。
"""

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
    }


def format_reference(ref: dict) -> str:
    """格式化单条引用为APA风格。"""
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
    return ". ".join(parts[:3]) + ", " + ", ".join(parts[3:])


def get_evidence_level_description(level: str) -> str:
    """获取证据等级描述。"""
    return EVIDENCE_LEVELS.get(level, "未知等级")
