# 第 6.1 节 — 多组 SEM (Multi-Group SEM)

> 📖 **目标**：当你想比较"不同子群（如不同作物、不同国家）的 SEM 路径系数是否相同"时，用多组 SEM。

---

## 6.1.1 什么时候用多组 SEM

**研究问题示例**：

> "土壤健康对**玉米**、**水稻**、**小麦**的影响系数是否相同？"

如果你**只跑一个总模型**，得到一个统一的"SH → Yield"系数，看不出作物差异。

如果你**分别给 3 个作物跑 SEM**，得到 3 个系数，但**没法做统计检验**说"它们显著不同"。

→ **多组 SEM** 解决这个问题：在一个模型里同时估 3 组的系数，并提供统计检验。

---

## 6.1.2 多组 SEM 的 4 种约束级别

| 约束级别 | 哪些参数被约束相等 | 检验什么 |
|---------|------------------|----------|
| **配置不变性** (configural) | 模型结构相同（哪些载荷、路径存在），所有参数自由 | 基础：3 组都能用同一结构吗 |
| **测量不变性** (metric / weak) | 载荷相等 | 同一观测变量在不同组里"测的是不是同一潜变量" |
| **截距不变性** (scalar / strong) | 载荷 + 截距相等 | 跨组比较潜变量均值是否合理 |
| **严格不变性** (strict) | 载荷 + 截距 + 残差相等 | 极强约束，少用 |

**实际操作**：

1. 先跑 `configural`（无约束）作 baseline
2. 再跑 `metric`（约束载荷）
3. 用 χ² 差检验比较：如 `metric` 显著差于 `configural` → 测量不变性不满足
4. 如果通过 metric，可以放心比较路径系数

---

## 6.1.3 lavaan 代码

```r
library(lavaan)

# 假设我们的 df 多了 'crop' 列 ("maize"/"rice"/"wheat")

sem_model <- '
  SH    =~ SOC + TN + MBC + BD_inv + pH_dist + CEC
  Clim  =~ T_mean + P_mean + GDD
  Mgmt  =~ N_fert + irrig + tillage

  SH        ~ Mgmt + Clim
  log_yield ~ SH + Mgmt + Clim
'

# === Configural: 各组完全自由 ===
fit_config <- sem(sem_model, data = df, group = "crop",
                  estimator = "MLR", std.lv = TRUE)

# === Metric: 约束载荷相等 ===
fit_metric <- sem(sem_model, data = df, group = "crop",
                  group.equal = "loadings",   # 关键!
                  estimator = "MLR", std.lv = TRUE)

# === Scalar: 约束载荷+截距相等 ===
fit_scalar <- sem(sem_model, data = df, group = "crop",
                  group.equal = c("loadings", "intercepts"),
                  estimator = "MLR", std.lv = TRUE)

# === 比较 ===
anova(fit_config, fit_metric, fit_scalar)
```

输出像：

```
              Df    AIC    BIC   Chisq  Chisq diff  Df diff   Pr(>Chisq)
fit_config   378  60345  61023  812.3
fit_metric   388  60330  61023  817.1   4.8         10        0.905
fit_scalar   400  60355  60998  866.9   49.8        12        0.000 ***
```

**解读**：

- `fit_metric` vs `fit_config`：p = 0.905 > 0.05 → **载荷不变性成立** ✅
- `fit_scalar` vs `fit_metric`：p < 0.001 → **截距不变性不成立**

→ 跨组**比较路径系数**是合理的（载荷一致），但**比较潜变量均值**不合理。

---

## 6.1.4 比较组间路径系数

### 法 1：自由模型 + 看每组系数

```r
summary(fit_metric, standardized = TRUE)
```

输出会**分组**给系数：

```
Group 1: maize
  Regressions:
    SH ~
      Mgmt        0.42 ***
    log_yield ~
      SH          0.35 ***

Group 2: rice
  Regressions:
    SH ~
      Mgmt        0.51 ***
    log_yield ~
      SH          0.28 ***

Group 3: wheat
  ...
```

可以看出 maize/rice/wheat 之间的系数差异。

### 法 2：约束某条路径相等，看是否变差

```r
sem_constrained <- '
  ...
  log_yield ~ c(b1, b1, b1) * SH + Mgmt + Clim
              # 三组的 SH→yield 系数都叫 b1，约束相等
'
fit_constrained <- sem(sem_constrained, data = df, group = "crop",
                       estimator = "MLR", std.lv = TRUE)

# 比较
anova(fit_metric, fit_constrained)
```

p < 0.05 → 约束相等显著差，说明**3 组的 SH → yield 路径不一样** → 有作物效应。

---

## 6.1.5 出图

```r
library(semPlot)
semPaths(fit_metric, what = "std", layout = "tree2",
         residuals = FALSE, intercepts = FALSE,
         edge.label.cex = 1.0, sizeMan = 6, sizeLat = 11,
         ask = TRUE)            # 翻页看每组的图
```

---

## 6.1.6 报告写法

```markdown
We tested whether the SEM structure was consistent across the
three crop groups (maize, rice, wheat). Configural invariance was
established (CFI = 0.96, RMSEA = 0.05). Metric invariance was
supported (Δχ² = 4.8, Δdf = 10, p = 0.91), justifying cross-group
comparison of path coefficients. Scalar invariance was rejected
(Δχ² = 49.8, Δdf = 12, p < 0.001), so latent means were not
compared. Path coefficients differed substantially across crops:
the effect of soil health on yield was strongest in maize
(β = 0.35), intermediate in rice (β = 0.28), and weakest in
wheat (β = 0.21).
```

---

→ [02_bootstrap中介 →](./02_bootstrap中介.md)
