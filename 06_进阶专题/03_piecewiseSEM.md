# 第 6.3 节 — piecewiseSEM (分段结构方程)

> 📖 **目标**：当数据有**嵌套结构**（如多层、纵向）或**非正态因变量**时，标准 lavaan 不行——用 `piecewiseSEM` 包。

---

## 6.3.1 什么时候用 piecewiseSEM

### 标准 lavaan 的限制

- 假设**多元正态**
- 假设**独立观测**（无嵌套）
- 因变量都是连续

### piecewiseSEM 解锁的场景

| 场景 | piecewiseSEM 怎么处理 |
|------|---------------------|
| **嵌套数据** (个体 in 班级 in 学校) | 用混合模型 (`lme4::lmer`) |
| **二元/计数因变量** | 用 GLM (`glm()`) |
| **非线性关系** | 用 GAM (`mgcv::gam`) |
| **空间自相关** | 用 `nlme::gls` 加空间结构 |

### 核心思想

不再"一次性估所有方程"，而是**分段地**估每个方程，然后用 **d-separation 检验**判断模型整体合不合理。

---

## 6.3.2 案例：草地数据带空间嵌套

假设你的数据是 `站点 in 流域 in 国家`，标准 lavaan 假设独立观测会**低估标准误**。

```r
library(piecewiseSEM)
library(lme4)
library(tidyverse)

df <- read_csv("grassland_N_sim.csv")
# 假设有 site_id, basin_id, country 三层

# === 写一组分段方程，每个用合适的模型 ===
mod <- psem(
  # SOC ~ 气候，加 country 随机截距
  lmer(SOC ~ T_mean + P_mean + (1 | country), data = df),

  # 植物 ~ 气候 + 土壤 + 管理
  lmer(LAI ~ T_mean + SOC + grazing_int + (1 | country), data = df),

  # log_N2O ~ 土壤 + 植物
  lmer(log_N2O ~ SOC + LAI + grazing_int + T_mean + (1 | country), data = df)
)

# === 评估 ===
summary(mod, .progressBar = FALSE)
```

输出：

```
Structural Equation Model of mod

Call:
  SOC      ~ T_mean + P_mean + (1 | country)
  LAI      ~ T_mean + SOC + grazing_int + (1 | country)
  log_N2O  ~ SOC + LAI + grazing_int + T_mean + (1 | country)

Tests of directed separation:
  Independ.Claim Test.Type DF Crit.Value P.Value
  ...

Global goodness-of-fit:
  Fisher's C = 12.45 with P-value = 0.34 and on 12 degrees of freedom

Coefficients:
  Response Predictor Estimate Std.Error DF  Crit.Value P.Value Std.Estimate
  SOC      T_mean    0.45     0.05      ...
  ...
```

**Fisher's C** 是 piecewiseSEM 的整体拟合检验：
- p > 0.05 → 模型合理
- p < 0.05 → 漏了某条路径

---

## 6.3.3 piecewiseSEM 不能做的

- **潜变量**：piecewiseSEM 只支持**观测变量** SEM（path analysis），不支持 lavaan 的 `=~` 测量模型
- **复杂中介**：要手动算

→ 如果你必须有潜变量，用 lavaan；如果你需要混合模型/嵌套，用 piecewiseSEM。

---

## 6.3.4 lavaan vs piecewiseSEM 对比

| 维度 | lavaan | piecewiseSEM |
|------|--------|--------------|
| 潜变量 | ✅ | ❌ (只 observed) |
| 嵌套数据 | ❌ (有限) | ✅ |
| 非正态因变量 | 限于 WLSMV | ✅ (任意 GLM) |
| 中介 + bootstrap | ✅ | 手动 |
| 拟合指标 | CFI/RMSEA/SRMR | Fisher's C |
| 学习曲线 | 中 | 低 |

---

## 6.3.5 进阶：lavaan + 多层 (lavaan.cluster)

lavaan 也有 multilevel SEM：

```r
fit_ml <- sem(model, data = df,
              cluster = "country",         # 多层
              estimator = "MLR")
```

支持 within-level + between-level 不同结构。

---

→ [04_缺失数据处理 →](./04_缺失数据处理.md)
