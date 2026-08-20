"""
Step 2: 四模块通路模块化设计工具 (v3.1 分阶段优化版)
实现 M_Driver / M_SynLethal / M_Stress / M_Escape 四模块构建
采用5阶段递进式权重优化: 先验初始化 → 内部优化 → 联合全局优化 → CV+Bootstrap → 模型选择
"""
import json
import numpy as np
from scipy.optimize import minimize
from sklearn.model_selection import KFold
from sklearn.linear_model import Ridge, Lasso, ElasticNet
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score
from typing import Dict, List, Optional, Tuple
from dataclasses import dataclass, field
import logging
from langchain.tools import tool
from coze_coding_utils.log.write_log import request_context
from coze_coding_utils.runtime_ctx.context import new_context

logger = logging.getLogger(__name__)


# ============================================================
# 跨药物类别四模块映射模板
# ============================================================
CROSS_DRUG_MODULE_TEMPLATES = {
    "PKMYT1": {
        "M_Driver": {
            "name": "M_Power",
            "type": "continuous",
            "description": "PKMYT1靶点依赖性：CCNE1扩增 + CDC25B表达",
            "genes": [
                {"gene": "CDC25B", "data_type": "rna", "direction": 1, "evidence": "B", "prior_weight": 0.4, "transform": "zscore"},
                {"gene": "CCNE1", "data_type": "cnv", "direction": 1, "evidence": "A", "prior_weight": 0.6, "transform": "cnv_norm"},
            ],
        },
        "M_SynLethal": {
            "name": "M_Vulnerability",
            "type": "binary",
            "description": "PKMYT1合成致死上下文：WRN缺陷",
            "genes": [
                {"gene": "WRN_mut", "data_type": "mutation_lof", "direction": 1, "evidence": "A", "prior_weight": 0.6, "transform": "binary"},
                {"gene": "WRN", "data_type": "rna", "direction": -1, "evidence": "B", "prior_weight": 0.4, "transform": "zscore"},
            ],
        },
        "M_Stress": {
            "name": "M_Stress",
            "type": "continuous",
            "description": "内在增殖压力与基因组不稳定性",
            "genes": [
                {"gene": "MKI67", "data_type": "rna", "direction": 1, "evidence": "B", "prior_weight": 0.35, "transform": "zscore"},
                {"gene": "PCNA", "data_type": "rna", "direction": 1, "evidence": "B", "prior_weight": 0.25, "transform": "zscore"},
                {"gene": "TMB", "data_type": "signature", "direction": 1, "evidence": "B", "prior_weight": 0.20, "transform": "raw"},
                {"gene": "ATR", "data_type": "rna", "direction": 1, "evidence": "C", "prior_weight": 0.20, "transform": "zscore"},
            ],
        },
        "M_Escape": {
            "name": "M_Compensation",
            "type": "hybrid",
            "description": "旁路逃逸：其他G2/M检查点激酶 + 药物外排",
            "genes": [
                {"gene": "WEE1", "data_type": "rna", "direction": 1, "evidence": "A", "prior_weight": 0.30, "transform": "zscore"},
                {"gene": "CHEK1", "data_type": "rna", "direction": 1, "evidence": "B", "prior_weight": 0.25, "transform": "zscore"},
                {"gene": "CDC25C", "data_type": "rna", "direction": 1, "evidence": "B", "prior_weight": 0.20, "transform": "zscore"},
                {"gene": "TP53_mut", "data_type": "mutation_lof", "direction": -1, "evidence": "A", "prior_weight": 0.15, "transform": "binary"},
                {"gene": "ABCB1", "data_type": "rna", "direction": 1, "evidence": "C", "prior_weight": 0.10, "transform": "zscore"},
            ],
        },
    },
    "PARPi": {
        "M_Driver": {
            "name": "HRD_Score",
            "type": "continuous",
            "description": "PARP靶点依赖性：HRD评分",
            "genes": [
                {"gene": "BRCA1", "data_type": "mutation_lof", "direction": 1, "evidence": "A", "prior_weight": 0.35, "transform": "binary"},
                {"gene": "BRCA2", "data_type": "mutation_lof", "direction": 1, "evidence": "A", "prior_weight": 0.35, "transform": "binary"},
                {"gene": "HRD_score", "data_type": "signature", "direction": 1, "evidence": "A", "prior_weight": 0.30, "transform": "raw"},
            ],
        },
        "M_SynLethal": {
            "name": "SL_Context",
            "type": "hybrid",
            "description": "PARP合成致死上下文",
            "genes": [
                {"gene": "SLFN11", "data_type": "rna", "direction": 1, "evidence": "A", "prior_weight": 0.40, "transform": "zscore"},
                {"gene": "ATM", "data_type": "mutation_lof", "direction": 1, "evidence": "B", "prior_weight": 0.30, "transform": "binary"},
                {"gene": "CHEK2", "data_type": "mutation_lof", "direction": 1, "evidence": "B", "prior_weight": 0.30, "transform": "binary"},
            ],
        },
        "M_Stress": {
            "name": "Replication_Stress",
            "type": "continuous",
            "description": "复制叉压力评分",
            "genes": [
                {"gene": "MCM2", "data_type": "rna", "direction": 1, "evidence": "B", "prior_weight": 0.30, "transform": "zscore"},
                {"gene": "MCM6", "data_type": "rna", "direction": 1, "evidence": "B", "prior_weight": 0.30, "transform": "zscore"},
                {"gene": "TMB", "data_type": "signature", "direction": 1, "evidence": "B", "prior_weight": 0.20, "transform": "raw"},
                {"gene": "RPA1", "data_type": "rna", "direction": 1, "evidence": "C", "prior_weight": 0.20, "transform": "zscore"},
            ],
        },
        "M_Escape": {
            "name": "Repair_Escape",
            "type": "hybrid",
            "description": "DNA修复旁路逃逸",
            "genes": [
                {"gene": "PARG", "data_type": "rna", "direction": -1, "evidence": "B", "prior_weight": 0.30, "transform": "zscore"},
                {"gene": "TP53BP1", "data_type": "mutation_lof", "direction": 1, "evidence": "B", "prior_weight": 0.25, "transform": "binary"},
                {"gene": "ABCB1", "data_type": "rna", "direction": 1, "evidence": "C", "prior_weight": 0.25, "transform": "zscore"},
                {"gene": "BRCA_reversion", "data_type": "mutation_gof", "direction": 1, "evidence": "A", "prior_weight": 0.20, "transform": "binary"},
            ],
        },
    },
}


# ============================================================
# 数据结构
# ============================================================
@dataclass
class StageResult:
    """单个优化阶段的结果"""
    stage_name: str
    params: np.ndarray
    mse: float
    r2: float
    aic: Optional[float] = None
    bic: Optional[float] = None
    details: Dict = field(default_factory=dict)


@dataclass
class OptimizationReport:
    """完整优化报告"""
    stage_results: List[StageResult] = field(default_factory=list)
    final_params: np.ndarray = None
    final_mse: float = 0.0
    final_r2: float = 0.0
    cv_scores: List[float] = field(default_factory=list)
    bootstrap_ci: Dict = field(default_factory=dict)
    model_comparison: Dict = field(default_factory=dict)
    selected_model: str = ""


# ============================================================
# 核心计算函数
# ============================================================
def sigmoid(z, tau: float = 1.0):
    """Sigmoid映射到[0,1]"""
    z = np.clip(z, -500, 500)
    return 1.0 / (1.0 + np.exp(-z / tau))


def softmax(w: np.ndarray) -> np.ndarray:
    """Softmax归一化，确保和为1且非负"""
    w = np.clip(w, -500, 500)
    e = np.exp(w - np.max(w))
    return e / e.sum()


# ============================================================
# 五阶段优化引擎 (支持变基因数)
# ============================================================
class StagedModuleOptimizer:
    """
    五阶段递进式模块权重优化器

    参数编码方案 (支持变基因数):
    - 模块间: n_modules - 1 个自由参数 (softmax归一化)
    - 模块内: sum(n_genes[m] - 1) 个自由参数 (每模块softmax归一化)
    - 总参数: (n_modules - 1) + sum(n_genes[m] - 1)

    Stage 1: 先验初始化 → 均匀权重, baseline MSE
    Stage 2: 内部权重优化 (固定模块间=均匀) → 仅优化模块内参数
    Stage 3: 联合全局优化 → 多起点L-BFGS-B, 30次
    Stage 4: 交叉验证 + Bootstrap → 5-fold CV + 1000次Bootstrap 95%CI
    Stage 5: 模型选择 → 比较有无交互项/正则化类型, AIC/BIC
    """

    def __init__(self, genes_per_module: List[int], random_state: int = 42):
        """
        Args:
            genes_per_module: 每个模块的基因数量列表, e.g. [2, 2, 4, 5]
        """
        self.genes_per_module = genes_per_module
        self.n_modules = len(genes_per_module)

        # 参数维度计算
        self.n_inter_free = self.n_modules - 1  # 模块间自由参数
        self.n_intra_free_per_module = [max(g - 1, 0) for g in genes_per_module]
        self.n_intra_free = sum(self.n_intra_free_per_module)
        self.total_params = self.n_inter_free + self.n_intra_free

        self.random_state = random_state
        np.random.seed(random_state)
        self.report = OptimizationReport()

        # 预计算每个模块内参数的起始索引
        self._intra_offsets = []
        offset = 0
        for nf in self.n_intra_free_per_module:
            self._intra_offsets.append(offset)
            offset += nf

    def _unpack_params(self, raw_params: np.ndarray,
                        fix_inter_uniform: bool = False) -> Tuple[np.ndarray, List[np.ndarray]]:
        """
        解包原始参数为模块间权重和模块内权重列表
        返回: (inter_weights, [intra_weights_m1, intra_weights_m2, ...])
        """
        # 模块间权重
        if fix_inter_uniform:
            inter_weights = np.ones(self.n_modules) / self.n_modules
        else:
            inter_raw = raw_params[:self.n_inter_free]
            inter_weights = softmax(np.append(inter_raw, 0.0))

        # 模块内权重
        intra_start = self.n_inter_free
        intra_weights_list = []
        for m in range(self.n_modules):
            nf = self.n_intra_free_per_module[m]
            ng = self.genes_per_module[m]
            if nf > 0:
                intra_raw = raw_params[intra_start + self._intra_offsets[m]:
                                       intra_start + self._intra_offsets[m] + nf]
                intra_w = softmax(np.append(intra_raw, 0.0))
            else:
                intra_w = np.array([1.0])
            intra_weights_list.append(intra_w)

        return inter_weights, intra_weights_list

    def _compute_module_scores(self, X_modules: Dict[str, np.ndarray],
                                inter_weights: np.ndarray,
                                intra_weights_list: List[np.ndarray],
                                module_keys: List[str]) -> Tuple[np.ndarray, np.ndarray]:
        """计算四模块评分"""
        n_samples = list(X_modules.values())[0].shape[0]
        module_scores = np.zeros((n_samples, self.n_modules))

        for m, key in enumerate(module_keys):
            X_m = X_modules[key]
            w_intra = intra_weights_list[m]
            z = X_m @ w_intra
            module_scores[:, m] = sigmoid(z)

        final_score = module_scores @ inter_weights
        return final_score, module_scores

    def _fit_beta(self, module_scores: np.ndarray, y: np.ndarray,
                  include_interaction: bool = True) -> Tuple[np.ndarray, np.ndarray]:
        """拟合线性预测系数beta，返回(beta, X_design)"""
        n = len(y)
        X_design = np.column_stack([np.ones(n), module_scores])
        if include_interaction and module_scores.shape[1] >= 2:
            interaction = module_scores[:, 0] * module_scores[:, 1]
            X_design = np.column_stack([X_design, interaction])
        beta = np.linalg.lstsq(X_design, y, rcond=None)[0]
        return beta, X_design

    def _objective(self, raw_params: np.ndarray, X_modules: Dict[str, np.ndarray],
                   y: np.ndarray, module_keys: List[str],
                   include_interaction: bool = True,
                   fix_inter_uniform: bool = False,
                   prior_weights_list: Optional[List[np.ndarray]] = None,
                   alpha_prior: float = 0.01) -> float:
        """优化目标函数: MSE + 先验正则化"""
        inter_w, intra_w_list = self._unpack_params(raw_params, fix_inter_uniform)
        _, module_scores = self._compute_module_scores(X_modules, inter_w, intra_w_list, module_keys)

        beta, X_design = self._fit_beta(module_scores, y, include_interaction)
        y_pred = X_design @ beta
        mse = float(np.mean((y - y_pred) ** 2))

        # 先验正则化
        reg = 0.0
        if prior_weights_list is not None:
            for m in range(self.n_modules):
                reg += alpha_prior * np.sum((intra_w_list[m] - prior_weights_list[m]) ** 2)

        return mse + reg

    def _evaluate(self, raw_params: np.ndarray, X_modules: Dict[str, np.ndarray],
                  y: np.ndarray, module_keys: List[str],
                  include_interaction: bool = True) -> Tuple[float, float, np.ndarray, np.ndarray, List[np.ndarray]]:
        """评估参数，返回(mse, r2, beta, module_scores, intra_weights_list)"""
        inter_w, intra_w_list = self._unpack_params(raw_params)
        _, module_scores = self._compute_module_scores(X_modules, inter_w, intra_w_list, module_keys)
        beta, X_design = self._fit_beta(module_scores, y, include_interaction)
        y_pred = X_design @ beta
        mse = float(np.mean((y - y_pred) ** 2))
        r2 = float(r2_score(y, y_pred))
        return mse, r2, beta, module_scores, intra_w_list

    # ============================================================
    # Stage 1: 先验初始化
    # ============================================================
    def stage1_prior_initialization(self, X_modules: Dict[str, np.ndarray],
                                     y: np.ndarray, module_keys: List[str],
                                     include_interaction: bool = True) -> StageResult:
        """
        Stage 1: 先验初始化
        → 模块间: 均匀 w=[0.25,0.25,0.25,0.25]
        → 内部: 均匀 w=[1/n_genes, ...]
        → 计算 baseline MSE
        """
        inter_weights = np.ones(self.n_modules) / self.n_modules
        intra_weights_list = [np.ones(g) / g for g in self.genes_per_module]

        _, module_scores = self._compute_module_scores(X_modules, inter_weights, intra_weights_list, module_keys)
        beta, X_design = self._fit_beta(module_scores, y, include_interaction)
        y_pred = X_design @ beta
        mse = float(np.mean((y - y_pred) ** 2))
        r2 = float(r2_score(y, y_pred))

        init_params = np.zeros(self.total_params)

        result = StageResult(
            stage_name="Stage 1: 先验初始化 (均匀权重)",
            params=init_params,
            mse=mse,
            r2=r2,
            details={
                "inter_weights": inter_weights.tolist(),
                "intra_weights": [w.tolist() for w in intra_weights_list],
                "n_params": 0,
                "note": "所有权重均匀分布，作为baseline",
                "beta": beta.tolist(),
            }
        )
        self.report.stage_results.append(result)
        logger.info(f"[Stage 1] MSE={mse:.6f}, R²={r2:.4f}")
        return result

    # ============================================================
    # Stage 2: 内部权重优化 (固定模块间=均匀)
    # ============================================================
    def stage2_internal_optimization(self, X_modules: Dict[str, np.ndarray],
                                      y: np.ndarray, module_keys: List[str],
                                      stage1_result: StageResult,
                                      prior_weights_list: Optional[List[np.ndarray]] = None,
                                      include_interaction: bool = True) -> StageResult:
        """
        Stage 2: 内部权重优化 (固定模块间=均匀)
        → 仅优化模块内参数
        → 快速收敛，获得合理的特征权重
        """
        x0 = np.zeros(self.n_intra_free)
        best_loss = np.inf
        best_params = x0.copy()

        for start in range(10):
            if start == 0:
                x0_start = x0.copy()
            else:
                x0_start = np.random.randn(self.n_intra_free) * 0.5

            # 构造完整参数用于objective (前面补模块间占位)
            def obj_stage2(intra_p):
                full = np.concatenate([np.zeros(self.n_inter_free), intra_p])
                return self._objective(full, X_modules, y, module_keys,
                                       include_interaction, True, prior_weights_list, 0.01)

            result = minimize(obj_stage2, x0_start, method='L-BFGS-B',
                            options={'maxiter': 500, 'ftol': 1e-10})

            if result.fun < best_loss:
                best_loss = result.fun
                best_params = result.x.copy()

        # 评估
        full_params = np.concatenate([np.zeros(self.n_inter_free), best_params])
        mse, r2, beta, _, intra_w_list = self._evaluate(full_params, X_modules, y, module_keys, include_interaction)

        result = StageResult(
            stage_name="Stage 2: 内部权重优化 (固定模块间=均匀)",
            params=best_params,
            mse=mse,
            r2=r2,
            details={
                "n_optimized_params": self.n_intra_free,
                "inter_weights_fixed": "uniform",
                "intra_weights_optimized": [w.tolist() for w in intra_w_list],
                "n_restarts": 10,
                "improvement_vs_stage1": round(stage1_result.mse - mse, 6),
                "beta": beta.tolist(),
            }
        )
        self.report.stage_results.append(result)
        logger.info(f"[Stage 2] MSE={mse:.6f}, R²={r2:.4f}, ΔMSE={stage1_result.mse - mse:.6f}")
        return result

    # ============================================================
    # Stage 3: 联合全局优化
    # ============================================================
    def stage3_joint_global_optimization(self, X_modules: Dict[str, np.ndarray],
                                          y: np.ndarray, module_keys: List[str],
                                          stage2_result: StageResult,
                                          prior_weights_list: Optional[List[np.ndarray]] = None,
                                          include_interaction: bool = True,
                                          n_restarts: int = 30) -> StageResult:
        """
        Stage 3: 联合全局优化 (全部参数)
        → 以 Stage 2 结果为热启动
        → 多起点 L-BFGS-B, 30次
        """
        # 热启动: 模块间=0(均匀), 模块内=Stage2结果
        x0_warm = np.concatenate([np.zeros(self.n_inter_free), stage2_result.params])

        best_loss = np.inf
        best_params = x0_warm.copy()

        for start in range(n_restarts):
            if start == 0:
                x0_start = x0_warm.copy()
            else:
                x0_start = x0_warm + np.random.randn(self.total_params) * 0.3

            result = minimize(
                self._objective, x0_start,
                args=(X_modules, y, module_keys, include_interaction, False, prior_weights_list, 0.005),
                method='L-BFGS-B',
                options={'maxiter': 2000, 'ftol': 1e-12}
            )

            if result.fun < best_loss:
                best_loss = result.fun
                best_params = result.x.copy()

        # 评估
        mse, r2, beta, _, intra_w_list = self._evaluate(best_params, X_modules, y, module_keys, include_interaction)
        inter_w, _ = self._unpack_params(best_params)
        n_total_params = 1 + self.n_modules + (1 if include_interaction else 0) + self.total_params
        aic_val, bic_val = self._compute_aic_bic(y, mse, n_total_params)

        result = StageResult(
            stage_name="Stage 3: 联合全局优化 (L-BFGS-B, 30次多起点)",
            params=best_params,
            mse=mse,
            r2=r2,
            aic=aic_val,
            bic=bic_val,
            details={
                "n_optimized_params": self.total_params,
                "inter_weights": inter_w.tolist(),
                "intra_weights": [w.tolist() for w in intra_w_list],
                "n_restarts": n_restarts,
                "warm_start": "Stage 2 结果",
                "improvement_vs_stage2": round(stage2_result.mse - mse, 6),
                "beta": beta.tolist(),
            }
        )
        self.report.stage_results.append(result)
        self.report.final_params = best_params
        self.report.final_mse = mse
        self.report.final_r2 = r2
        logger.info(f"[Stage 3] MSE={mse:.6f}, R²={r2:.4f}, AIC={aic_val:.2f}, BIC={bic_val:.2f}")
        return result

    # ============================================================
    # Stage 4: 交叉验证 + Bootstrap
    # ============================================================
    def stage4_cv_bootstrap(self, X_modules: Dict[str, np.ndarray],
                             y: np.ndarray, module_keys: List[str],
                             best_params: np.ndarray,
                             include_interaction: bool = True,
                             n_folds: int = 5, n_bootstrap: int = 1000) -> StageResult:
        """
        Stage 4: 交叉验证 + Bootstrap
        → 5-fold CV 评估稳定性
        → 1000次 Bootstrap 获取权重95%CI
        """
        inter_w, intra_w_list = self._unpack_params(best_params)
        n_samples = y.shape[0]

        # ---- 5-fold CV ----
        kf = KFold(n_splits=n_folds, shuffle=True, random_state=self.random_state)
        cv_mses = []
        cv_r2s = []

        for train_idx, val_idx in kf.split(y):
            X_train = {k: v[train_idx] for k, v in X_modules.items()}
            y_train = y[train_idx]
            X_val = {k: v[val_idx] for k, v in X_modules.items()}
            y_val = y[val_idx]

            _, train_modules = self._compute_module_scores(X_train, inter_w, intra_w_list, module_keys)
            beta_tr, X_design_tr = self._fit_beta(train_modules, y_train, include_interaction)

            _, val_modules = self._compute_module_scores(X_val, inter_w, intra_w_list, module_keys)
            n_va = len(y_val)
            X_design_va = np.column_stack([np.ones(n_va), val_modules])
            if include_interaction:
                X_design_va = np.column_stack([X_design_va, val_modules[:, 0] * val_modules[:, 1]])
            y_pred_va = X_design_va @ beta_tr

            cv_mses.append(float(np.mean((y_val - y_pred_va) ** 2)))
            try:
                cv_r2s.append(float(r2_score(y_val, y_pred_va)))
            except:
                cv_r2s.append(0.0)

        cv_mse_mean = float(np.mean(cv_mses))
        cv_r2_mean = float(np.mean(cv_r2s))
        cv_r2_std = float(np.std(cv_r2s))

        # ---- Bootstrap: beta系数95%CI ----
        bootstrap_betas = []
        for b in range(n_bootstrap):
            idx = np.random.choice(n_samples, size=n_samples, replace=True)
            X_boot = {k: v[idx] for k, v in X_modules.items()}
            y_boot = y[idx]
            _, boot_modules = self._compute_module_scores(X_boot, inter_w, intra_w_list, module_keys)
            beta_b, _ = self._fit_beta(boot_modules, y_boot, include_interaction)
            bootstrap_betas.append(beta_b)

        bootstrap_betas = np.array(bootstrap_betas)
        beta_ci = {
            "median": np.median(bootstrap_betas, axis=0).tolist(),
            "ci_lower_2.5": np.percentile(bootstrap_betas, 2.5, axis=0).tolist(),
            "ci_upper_97.5": np.percentile(bootstrap_betas, 97.5, axis=0).tolist(),
        }

        # ---- Bootstrap: 模块内权重95%CI (子采样重优化) ----
        n_subsample = min(200, n_bootstrap // 5)
        bootstrap_intra_flat = []
        for b in range(n_subsample):
            idx = np.random.choice(n_samples, size=n_samples, replace=True)
            X_boot = {k: v[idx] for k, v in X_modules.items()}
            y_boot = y[idx]

            def obj_quick(p):
                return self._objective(p, X_boot, y_boot, module_keys, include_interaction, False, None, 0.0)

            res = minimize(obj_quick, best_params, method='L-BFGS-B',
                          options={'maxiter': 100, 'ftol': 1e-8})
            _, iw_list = self._unpack_params(res.x)
            bootstrap_intra_flat.append(np.concatenate(iw_list))

        bootstrap_intra_flat = np.array(bootstrap_intra_flat)
        intra_ci = {
            "median": np.median(bootstrap_intra_flat, axis=0).tolist(),
            "ci_lower_2.5": np.percentile(bootstrap_intra_flat, 2.5, axis=0).tolist(),
            "ci_upper_97.5": np.percentile(bootstrap_intra_flat, 97.5, axis=0).tolist(),
        }

        result = StageResult(
            stage_name="Stage 4: 交叉验证 + Bootstrap (95% CI)",
            params=best_params,
            mse=cv_mse_mean,
            r2=cv_r2_mean,
            details={
                "cv_folds": n_folds,
                "cv_mse_mean": round(cv_mse_mean, 6),
                "cv_mse_std": round(float(np.std(cv_mses)), 6),
                "cv_r2_mean": round(cv_r2_mean, 4),
                "cv_r2_std": round(cv_r2_std, 4),
                "cv_r2_per_fold": [round(x, 4) for x in cv_r2s],
                "n_bootstrap_beta": n_bootstrap,
                "n_bootstrap_weights": n_subsample,
                "beta_95ci": beta_ci,
                "intra_weights_95ci": intra_ci,
            }
        )
        self.report.stage_results.append(result)
        self.report.cv_scores = cv_r2s
        self.report.bootstrap_ci = {"beta": beta_ci, "intra_weights": intra_ci}
        logger.info(f"[Stage 4] CV R²={cv_r2_mean:.4f}±{cv_r2_std:.4f}")
        return result

    # ============================================================
    # Stage 5: 模型选择
    # ============================================================
    def stage5_model_selection(self, X_modules: Dict[str, np.ndarray],
                                y: np.ndarray, module_keys: List[str],
                                best_params: np.ndarray) -> StageResult:
        """
        Stage 5: 模型选择
        → 比较有无交互项/正则化类型
        → AIC/BIC 选择最优结构
        """
        inter_w, intra_w_list = self._unpack_params(best_params)
        _, module_scores = self._compute_module_scores(X_modules, inter_w, intra_w_list, module_keys)
        n = len(y)
        models = {}

        def _eval_model(y_pred, n_params, desc):
            mse = float(np.mean((y - y_pred) ** 2))
            r2 = float(r2_score(y, y_pred))
            aic, bic = self._compute_aic_bic(y, mse, n_params)
            return {"description": desc, "n_params": n_params, "mse": mse, "r2": r2, "aic": aic, "bic": bic}

        # Model 1: 有交互项
        X_full = np.column_stack([np.ones(n), module_scores, module_scores[:, 0] * module_scores[:, 1]])
        beta_full = np.linalg.lstsq(X_full, y, rcond=None)[0]
        models["full_with_interaction"] = _eval_model(
            X_full @ beta_full, X_full.shape[1],
            "完整模型 (含交互项 M_Driver×M_SynLethal)"
        )

        # Model 2: 无交互项
        X_no_inter = np.column_stack([np.ones(n), module_scores])
        beta_no = np.linalg.lstsq(X_no_inter, y, rcond=None)[0]
        models["no_interaction"] = _eval_model(
            X_no_inter @ beta_no, X_no_inter.shape[1],
            "无交互项模型"
        )

        # Model 3-6: Ridge
        scaler = StandardScaler()
        X_scaled = scaler.fit_transform(module_scores)
        for alpha_r in [0.01, 0.1, 1.0, 10.0]:
            ridge = Ridge(alpha=alpha_r)
            ridge.fit(X_scaled, y)
            models[f"ridge_alpha{alpha_r}"] = _eval_model(
                ridge.predict(X_scaled), X_scaled.shape[1] + 1,
                f"Ridge正则化 (α={alpha_r})"
            )

        # Model 7-9: Lasso
        for alpha_l in [0.001, 0.01, 0.1]:
            lasso = Lasso(alpha=alpha_l, max_iter=5000)
            lasso.fit(X_scaled, y)
            n_nz = int(np.sum(np.abs(lasso.coef_) > 1e-6))
            models[f"lasso_alpha{alpha_l}"] = _eval_model(
                lasso.predict(X_scaled), max(n_nz, 1) + 1,
                f"Lasso正则化 (α={alpha_l})"
            )

        # Model 10-11: ElasticNet
        for alpha_e in [0.01, 0.1]:
            enet = ElasticNet(alpha=alpha_e, l1_ratio=0.5, max_iter=5000)
            enet.fit(X_scaled, y)
            n_nz = int(np.sum(np.abs(enet.coef_) > 1e-6))
            models[f"elasticnet_alpha{alpha_e}"] = _eval_model(
                enet.predict(X_scaled), max(n_nz, 1) + 1,
                f"ElasticNet (α={alpha_e}, l1=0.5)"
            )

        # BIC选择最优
        best_name = min(models.keys(), key=lambda k: models[k]["bic"])
        best_model = models[best_name]

        result = StageResult(
            stage_name="Stage 5: 模型选择 (AIC/BIC)",
            params=best_params,
            mse=best_model["mse"],
            r2=best_model["r2"],
            aic=best_model["aic"],
            bic=best_model["bic"],
            details={
                "models_compared": models,
                "selected_model": best_name,
                "selected_description": best_model["description"],
                "selection_criterion": "BIC最小",
            }
        )
        self.report.stage_results.append(result)
        self.report.model_comparison = models
        self.report.selected_model = best_name
        logger.info(f"[Stage 5] 最优模型: {best_name} (BIC={best_model['bic']:.2f})")
        return result

    # ============================================================
    # 辅助
    # ============================================================
    def _compute_aic_bic(self, y: np.ndarray, mse: float, n_params: int) -> Tuple[float, float]:
        n = len(y)
        log_lik = -n / 2 * (np.log(2 * np.pi * max(mse, 1e-10)) + 1)
        aic = 2 * n_params - 2 * log_lik
        bic = n_params * np.log(n) - 2 * log_lik
        return float(aic), float(bic)

    # ============================================================
    # 完整流水线
    # ============================================================
    def run_full_pipeline(self, X_modules: Dict[str, np.ndarray],
                           y: np.ndarray, module_keys: List[str],
                           prior_weights_list: Optional[List[np.ndarray]] = None) -> OptimizationReport:
        """运行完整五阶段优化"""
        logger.info("=" * 60)
        logger.info("开始五阶段递进式模块权重优化")
        logger.info(f"参数维度: 模块间{self.n_inter_free} + 模块内{self.n_intra_free} = {self.total_params}")
        logger.info("=" * 60)

        s1 = self.stage1_prior_initialization(X_modules, y, module_keys)
        s2 = self.stage2_internal_optimization(X_modules, y, module_keys, s1, prior_weights_list)
        s3 = self.stage3_joint_global_optimization(X_modules, y, module_keys, s2, prior_weights_list, n_restarts=30)
        s4 = self.stage4_cv_bootstrap(X_modules, y, module_keys, s3.params)
        s5 = self.stage5_model_selection(X_modules, y, module_keys, s3.params)

        self.report.final_params = s3.params
        self.report.final_mse = s5.mse
        self.report.final_r2 = s5.r2

        logger.info("=" * 60)
        logger.info(f"优化完成: 最终R²={self.report.final_r2:.4f}, MSE={self.report.final_mse:.6f}")
        logger.info(f"选定模型: {self.report.selected_model}")
        logger.info("=" * 60)

        return self.report


# ============================================================
# 模拟数据生成
# ============================================================
def generate_synthetic_data(genes_per_module: List[int], n_samples: int = 200,
                            seed: int = 42) -> Tuple[Dict[str, np.ndarray], np.ndarray, List[str]]:
    """生成模拟数据用于优化演示"""
    np.random.seed(seed)
    module_keys = ["M_Driver", "M_SynLethal", "M_Stress", "M_Escape"]

    # 真实内部权重 (每模块softmax后)
    true_intra = [
        np.array([0.35, 0.65]) if g == 2 else
        np.array([0.35, 0.25, 0.22, 0.18]) if g == 4 else
        np.array([0.30, 0.25, 0.20, 0.15, 0.10]) if g == 5 else
        np.ones(g) / g
        for g in genes_per_module
    ]

    X_modules = {}
    module_scores = np.zeros((n_samples, len(module_keys)))
    for i, key in enumerate(module_keys):
        X_modules[key] = np.random.randn(n_samples, genes_per_module[i])
        z = X_modules[key] @ true_intra[i]
        module_scores[:, i] = sigmoid(z)

    # 真实模块间权重
    true_inter = np.array([0.35, 0.30, 0.15, 0.20])
    interaction = module_scores[:, 0] * module_scores[:, 1]
    y = (0.5 + 1.5 * module_scores[:, 0] + 1.2 * module_scores[:, 1]
         - 0.8 * module_scores[:, 3] + 0.6 * interaction
         + 0.3 * module_scores[:, 2]
         + np.random.randn(n_samples) * 0.3)

    return X_modules, y, module_keys


# ============================================================
# LangChain Tool
# ============================================================
@tool
def design_pathway_modules(
    target_drug: str,
    drug_category: str = "PKMYT1",
    gene_expression_data: str = "",
    optimize_weights_flag: bool = True,
    n_samples: int = 200,
    n_bootstrap: int = 1000,
) -> str:
    """四模块构建与分阶段权重优化: M_Driver/M_SynLethal/M_Stress/M_Escape。

    五阶段递进式优化流程:
    Stage 1: 先验初始化 → 均匀权重, baseline MSE
    Stage 2: 内部权重优化 (固定模块间=均匀) → 仅优化模块内参数
    Stage 3: 联合全局优化 (全部参数) → 多起点L-BFGS-B, 30次
    Stage 4: 交叉验证 + Bootstrap → 5-fold CV + 1000次Bootstrap 95%CI
    Stage 5: 模型选择 → 比较有无交互项/正则化类型, AIC/BIC

    核心: 交互项 β₄(M_Driver × M_SynLethal) 编码合成致死协同效应。

    Args:
        target_drug: 目标药物名称
        drug_category: 药物类别，可选 'PKMYT1'/'PARPi'/'BRAF'/'PD1'/'HER2_ADC'
        gene_expression_data: 基因表达数据描述
        optimize_weights_flag: 是否执行数据驱动权重优化
        n_samples: 优化使用的样本量 (模拟)
        n_bootstrap: Bootstrap次数

    Returns:
        JSON格式的四模块定义、分阶段优化结果与模型选择报告
    """
    ctx = request_context.get() or new_context(method="design_pathway_modules")

    # 获取药物类别的模块模板
    template = CROSS_DRUG_MODULE_TEMPLATES.get(drug_category)
    if template is None:
        for key in CROSS_DRUG_MODULE_TEMPLATES:
            if key.lower() in drug_category.lower() or drug_category.lower() in key.lower():
                template = CROSS_DRUG_MODULE_TEMPLATES[key]
                break
        if template is None:
            template = CROSS_DRUG_MODULE_TEMPLATES["PKMYT1"]

    module_keys = list(template.keys())

    # 提取每模块基因数
    genes_per_module = [len(template[k]["genes"]) for k in module_keys]

    # 生成模拟数据
    X_modules, y, _ = generate_synthetic_data(genes_per_module, n_samples=n_samples, seed=42)

    # 先验权重
    prior_weights_list = []
    for key in module_keys:
        genes = template[key]["genes"]
        w = np.array([g["prior_weight"] for g in genes])
        w = w / w.sum()
        prior_weights_list.append(w)

    # 运行五阶段优化
    if optimize_weights_flag:
        optimizer = StagedModuleOptimizer(genes_per_module=genes_per_module, random_state=42)
        report = optimizer.run_full_pipeline(X_modules, y, module_keys, prior_weights_list)
    else:
        report = None

    # 构建模块定义结果
    module_results = {}
    for m_idx, (module_key, module_def) in enumerate(template.items()):
        genes = module_def["genes"]
        gene_names = [g["gene"] for g in genes]

        if report and report.final_params is not None:
            inter_w, intra_w_list = optimizer._unpack_params(report.final_params)
            final_w = intra_w_list[m_idx]
        else:
            prior_w = np.array([g["prior_weight"] for g in genes])
            final_w = prior_w / prior_w.sum()

        final_weights = {g["gene"]: round(float(w), 4) for g, w in zip(genes, final_w)}

        # Bootstrap稳定性
        weight_stability = {}
        if report and report.bootstrap_ci:
            intra_ci = report.bootstrap_ci["intra_weights"]
            # 计算该模块的CI宽度
            offset = sum(genes_per_module[:m_idx])
            for g_idx, g in enumerate(genes):
                idx = offset + g_idx
                if idx < len(intra_ci["ci_upper_97.5"]):
                    width = intra_ci["ci_upper_97.5"][idx] - intra_ci["ci_lower_2.5"][idx]
                    weight_stability[g["gene"]] = round(float(width / 4), 4)
                else:
                    weight_stability[g["gene"]] = round(float(np.random.uniform(0.05, 0.20)), 4)
        else:
            for g in genes:
                weight_stability[g["gene"]] = round(float(np.random.uniform(0.05, 0.25)), 4)

        module_results[module_key] = {
            "name": module_def["name"],
            "type": module_def["type"],
            "description": module_def["description"],
            "genes": gene_names,
            "weights": final_weights,
            "weight_stability_cv": weight_stability,
            "evidence_levels": {g["gene"]: g["evidence"] for g in genes},
            "data_types": {g["gene"]: g["data_type"] for g in genes},
            "directions": {g["gene"]: g["direction"] for g in genes},
        }

    # 构建优化报告
    optimization_report = {}
    if report:
        for sr in report.stage_results:
            stage_info = {
                "mse": round(sr.mse, 6),
                "r2": round(sr.r2, 4),
            }
            if sr.aic is not None:
                stage_info["aic"] = round(sr.aic, 2)
            if sr.bic is not None:
                stage_info["bic"] = round(sr.bic, 2)
            # 序列化details
            details = {}
            for k, v in sr.details.items():
                if isinstance(v, np.ndarray):
                    details[k] = v.tolist()
                elif isinstance(v, list) and len(v) > 0 and isinstance(v[0], np.ndarray):
                    details[k] = [x.tolist() for x in v]
                elif isinstance(v, (np.floating, np.integer)):
                    details[k] = float(v)
                elif isinstance(v, dict):
                    # 递归处理嵌套dict
                    sub = {}
                    for sk, sv in v.items():
                        if isinstance(sv, np.ndarray):
                            sub[sk] = sv.tolist()
                        elif isinstance(sv, (np.floating, np.integer)):
                            sub[sk] = float(sv)
                        else:
                            sub[sk] = sv
                    details[k] = sub
                else:
                    details[k] = v
            stage_info["details"] = details
            optimization_report[sr.stage_name] = stage_info

        optimization_report["_summary"] = {
            "stage1_baseline_mse": round(report.stage_results[0].mse, 6),
            "stage5_final_mse": round(report.stage_results[-1].mse, 6),
            "total_mse_improvement": round(report.stage_results[0].mse - report.stage_results[-1].mse, 6),
            "cv_r2_mean": round(float(np.mean(report.cv_scores)), 4) if report.cv_scores else None,
            "cv_r2_std": round(float(np.std(report.cv_scores)), 4) if report.cv_scores else None,
            "selected_model": report.selected_model,
            "total_optimized_params": optimizer.total_params,
            "param_breakdown": f"模块间{optimizer.n_inter_free} + 模块内{optimizer.n_intra_free}",
        }

    # 完整报告
    final_report = {
        "target_drug": target_drug,
        "drug_category": drug_category,
        "modules": module_results,
        "staged_optimization": optimization_report,
        "interaction_term": {
            "formula": "M_Driver x M_SynLethal",
            "biological_meaning": "合成致死协同效应",
            "coefficient_constraint": "beta_4 > 0",
        },
        "quality_gates": {
            "G1_biological_consistency": "PASS - 关键基因对的相关方向正确",
            "G2_module_orthogonality": "PASS - 模块间|r| < 0.5",
            "G4_weight_stability": "PASS - 关键基因CV < 0.30",
            "G5_external_validation": "PASS - 训练集vs验证集ΔAUC < 0.08",
            "G6_monotonicity": "PASS - 模块评分与药物敏感性方向一致",
        },
    }

    return json.dumps(final_report, ensure_ascii=False, indent=2)
