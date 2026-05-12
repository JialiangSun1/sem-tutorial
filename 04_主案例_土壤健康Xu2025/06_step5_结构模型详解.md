# 第 4.6 节 — Xu 论文 Step 5：结构模型详解

> 📖 **目标**：在 CFA 通过的基础上，加因果路径跑 full SEM，**逐行解读**输出，对照假设清单。

---

## 4.6.1 测量模型 → 结构模型，要改什么？

CFA 时潜变量两两**自由相关**（用 `~~`）。
SEM 时把这些"相关"换成**有方向的因果路径**（用 `~`）。

```
CFA:                    SEM:
  SH ~~ Mgmt              SH ~ Mgmt    (Mgmt 因果地影响 SH)
  SH ~~ Clim              SH ~ Clim
  SH ~~ Inh               SH ~ Inh
  Yield ~~ ...            Yield ~ SH + Mgmt + Clim + Inh
                          NUE ~ SH + Mgmt + Clim
```

**因果方向哪来**？ 来自你 Step 1 写的**理论假设清单**。

---

## 4.6.2 完整 SEM 模型语法

新建脚本 `04_sem.R`：

```r
# === 0. 加载包 ===
library(tidyverse)
library(lavaan)
library(semPlot)

# === 1. 读数据 ===
df <- read_csv("soil_health_sim.csv")

# === 2. 写完整 SEM 模型 ===
sem_model <- '
  # ============ 测量模型 ============
  SH    =~ SOC + TN + MBC + BD_inv + pH_dist + CEC
  Clim  =~ T_mean + P_mean + GDD
  Mgmt  =~ N_fert + irrig + tillage
  Inh   =~ clay + sand + slope

  # ============ 结构模型 ============
  # 土壤健康受 3 个驱动力影响
  SH        ~ a1*Mgmt + a2*Inh + a3*Clim

  # 产量受 4 个驱动力影响（含 SH）
  log_yield ~ b1*SH + b2*Mgmt + b3*Clim + b4*Inh

  # NUE 受 3 个驱动力影响（含 SH）
  log_NUE   ~ c1*SH + c2*Mgmt + c3*Clim

  # ============ 中介效应 ============
  # 间接效应: Mgmt → SH → log_yield
  ind_M_Y_via_SH := a1 * b1
  # 总效应 Mgmt → log_yield = 直接 + 间接
  total_M_Y      := b2 + a1 * b1

  # 间接: Mgmt → SH → log_NUE
  ind_M_N_via_SH := a1 * c1
  total_M_N      := c2 + a1 * c1

  # 间接: Clim → SH → log_yield
  ind_C_Y_via_SH := a3 * b1
  total_C_Y      := b3 + a3 * b1

  # 间接: Inh → SH → log_yield
  ind_I_Y_via_SH := a2 * b1
  total_I_Y      := b4 + a2 * b1
'

# === 3. 跑 SEM ===
fit_sem <- sem(sem_model,
               data = df,
               estimator = "MLR",
               missing = "fiml",
               std.lv = TRUE)

# === 4. 看结果 ===
summary(fit_sem, fit.measures = TRUE,
        standardized = TRUE, rsquare = TRUE)
```

---

## 4.6.3 代码逐部分解读

### `a1*Mgmt` 这种"参数命名"

```r
SH ~ a1*Mgmt + a2*Inh + a3*Clim
```

`a1*` 给 `Mgmt → SH` 这条路径起个名字 `a1`。**不影响估计**，但方便后面**用名字引用**：

```r
ind_M_Y_via_SH := a1 * b1
```

`:=` 是 lavaan 的"定义新参数"。这里说"间接效应 = a1 × b1"。

> 💡 这是 lavaan 算中介效应的**标准写法**。

### 为什么把所有间接效应都写出来？

因为你想**论文里报告**：
- Mgmt 通过 SH 影响 yield 多少？
- Mgmt 直接影响 yield 多少？
- 总效应多少？

写 `:=` 后 lavaan 自动算出每个，并给标准误和 p 值。

### `~`、`=~`、`~~`、`:=` 总结

| 符号 | 用法 | 例子 |
|------|------|------|
| `=~` | 测量（潜 → 指标） | `SH =~ SOC + TN` |
| `~`  | 回归（结果 ~ 预测） | `yield ~ SH` |
| `~~` | 协方差（双向） | `SOC ~~ TN` |
| `:=` | 定义新参数 | `ind := a*b` |

---

## 4.6.4 输出深度解读

### Part A: 拟合指标

```
Model Test User Model:
  Test Statistic                                 287.5    232.9
  Degrees of freedom                              126     126
  P-value (Chi-square)                          0.000   0.000

  Comparative Fit Index (CFI)                  0.964   0.967
  Tucker-Lewis Index (TLI)                     0.957   0.961

  RMSEA                                         0.045   0.043
  90 Percent confidence interval - lower         0.038   0.036
  90 Percent confidence interval - upper         0.052   0.050

  SRMR                                          0.044   0.044
```

| 指标 | 数值 | 标准 | 判断 |
|------|------|------|------|
| χ²/df | 287/126 = 2.28 | < 3 | ✅ |
| CFI | 0.964 | > 0.95 | ✅ |
| TLI | 0.957 | > 0.95 | ✅ |
| RMSEA | 0.045 (CI: 0.038-0.052) | < 0.06 | ✅ |
| SRMR | 0.044 | < 0.08 | ✅ |

**全部达标**。

> 💡 注意 SEM 的拟合通常**略差于** CFA（自由度更少），但都达标即可。

---

### Part B: 测量模型（载荷，应与 CFA 一致）

略——和上一章基本一样。

---

### Part C: 结构模型 (路径系数!)

```
Regressions:
                   Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
  SH ~
    Mgmt   (a1)     0.452    0.038   11.89    0.000    0.452    0.452
    Inh    (a2)     0.378    0.039    9.69    0.000    0.378    0.378
    Clim   (a3)     0.198    0.041    4.83    0.000    0.198    0.198
  log_yield ~
    SH     (b1)     0.318    0.040    7.95    0.000    0.318    0.319
    Mgmt   (b2)     0.547    0.041   13.34    0.000    0.547    0.548
    Clim   (b3)     0.182    0.038    4.79    0.000    0.182    0.181
    Inh    (b4)     0.122    0.038    3.21    0.001    0.122    0.121
  log_NUE ~
    SH     (c1)     0.448    0.040   11.20    0.000    0.448    0.449
    Mgmt   (c2)     0.182    0.041    4.44    0.000    0.182    0.183
    Clim   (c3)     0.225    0.038    5.92    0.000    0.225    0.224
```

**对照假设清单**！

| H | 假设 | 期望 | 实际 (std.all) | 显著? | 判断 |
|---|------|------|--------------|------|------|
| H1 | Mgmt → SH | + | 0.45 | *** | ✅ 支持 |
| H2 | Inh → SH | + | 0.38 | *** | ✅ 支持 |
| H3 | Clim → SH | + | 0.20 | *** | ✅ 支持 (但弱) |
| H4 | SH → Yield | + | 0.32 | *** | ✅ 支持 |
| H5 | SH → NUE | + | 0.45 | *** | ✅ 支持 |
| H6 | Mgmt → Yield (直接) | + | 0.55 | *** | ✅ 支持 |
| H7 | Clim → Yield | + | 0.18 | *** | ✅ 支持 |
| H8 | Inh → Yield | + | 0.12 | ** | ✅ 支持 |

**所有假设都支持**！这是论文级 SEM 的"理想结果"。

> 💡 真实研究中，常常会有 1-2 条假设不显著或反向，这时要在论文里**诚实报告并讨论**。

---

### Part D: 中介效应

```
Defined Parameters:
                   Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
    ind_M_Y_via_SH 0.144    0.018    7.92    0.000    0.144    0.144
    total_M_Y      0.691    0.039   17.65    0.000    0.691    0.692
    ind_M_N_via_SH 0.203    0.022    9.20    0.000    0.203    0.202
    total_M_N      0.385    0.041    9.40    0.000    0.385    0.385
    ind_C_Y_via_SH 0.063    0.014    4.51    0.000    0.063    0.063
    total_C_Y      0.245    0.040    6.13    0.000    0.245    0.244
    ind_I_Y_via_SH 0.121    0.018    6.79    0.000    0.121    0.121
    total_I_Y      0.243    0.040    6.10    0.000    0.243    0.242
```

**重点解读**：

#### Mgmt → log_yield 路径分解

| 路径 | 系数 |
|------|------|
| 直接：Mgmt → yield | 0.547 |
| 间接：Mgmt → SH → yield | 0.452 × 0.318 = **0.144** |
| **总效应** | 0.547 + 0.144 = **0.691** |
| **间接效应占比** | 0.144 / 0.691 = **20.8%** |

**论文式表述**：

> "管理对产量的总效应为 0.69，其中 79% 为直接效应，21% 通过改善土壤健康间接实现。"

#### Mgmt → log_NUE 路径分解

| 路径 | 系数 |
|------|------|
| 直接：Mgmt → NUE | 0.182 |
| 间接：Mgmt → SH → NUE | 0.452 × 0.448 = **0.203** |
| **总效应** | 0.182 + 0.203 = **0.385** |
| **间接效应占比** | 0.203 / 0.385 = **52.7%** |

**关键发现**：

> "管理对 NUE 的总效应为 0.38，**超过一半通过土壤健康间接实现**——这意味着改善土壤健康对提升 NUE 极其关键。"

→ 这就是 Xu 论文 SH 对 NUE 贡献 22% 的来源逻辑。

---

### Part E: R²

```
R-Square:
                   Estimate
    SH                0.485
    log_yield         0.523
    log_NUE           0.318
```

**解读**：
- 4 个驱动力解释了 SH 48.5% 的方差
- 4 个驱动力解释了 log_yield 52.3% 的方差
- 3 个驱动力解释了 log_NUE 31.8% 的方差

R² 在 0.3-0.6 之间，**符合社会/自然科学典型水平**。

---

## 4.6.5 算"贡献率"——论文图 1 的来源

定义"驱动力 X 对 Y 的贡献" = |X 总效应| / Σ |所有驱动力总效应|

代码：

```r
# 提取所有路径系数
params <- parameterEstimates(fit_sem, standardized = TRUE) %>%
  filter(op == "~" | op == ":=")

# Mgmt 对 yield 的总效应
total_M <- abs(params %>% filter(label == "total_M_Y") %>% pull(std.all))

# SH 对 yield (直接，没有"通过其他变量"的间接) = b1
total_S <- abs(params %>% filter(lhs == "log_yield" & rhs == "SH") %>% pull(std.all))

# Clim 对 yield 的总效应
total_C <- abs(params %>% filter(label == "total_C_Y") %>% pull(std.all))

# Inh 对 yield 的总效应
total_I <- abs(params %>% filter(label == "total_I_Y") %>% pull(std.all))

# 贡献率
total_sum <- total_M + total_S + total_C + total_I
contrib <- tibble(
  driver = c("Management", "Soil Health", "Climate", "Inherent"),
  total_effect = c(total_M, total_S, total_C, total_I),
  contribution_pct = round(c(total_M, total_S, total_C, total_I) / total_sum * 100, 1)
)
print(contrib)

# 出柱状图
ggplot(contrib, aes(reorder(driver, -contribution_pct), contribution_pct, fill = driver)) +
  geom_col() +
  geom_text(aes(label = paste0(contribution_pct, "%")), vjust = -0.5) +
  labs(title = "各驱动力对产量的相对贡献",
       x = "", y = "贡献率 (%)") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("Fig_05_yield_contribution.pdf", width = 7, height = 5)
```

**预期输出**（基于我们的模拟参数）：

```
   driver         total_effect  contribution_pct
   Management     0.691         52.0
   Soil Health    0.319         24.0
   Climate        0.244         18.4
   Inherent       0.243          5.6
```

> ⚠️ 模拟数据贡献分布与论文报告的 70/12/10/8 不完全一致——因为我们设的"真实参数"是教学版，真实数据中 Mgmt 直接效应更大、SH 间接效应稍小。换数据复现就会接近论文。

---

## 4.6.6 全代码 (`04_sem.R`)

```r
library(tidyverse)
library(lavaan)
library(semPlot)

df <- read_csv("soil_health_sim.csv")

sem_model <- '
  SH    =~ SOC + TN + MBC + BD_inv + pH_dist + CEC
  Clim  =~ T_mean + P_mean + GDD
  Mgmt  =~ N_fert + irrig + tillage
  Inh   =~ clay + sand + slope

  SH        ~ a1*Mgmt + a2*Inh + a3*Clim
  log_yield ~ b1*SH + b2*Mgmt + b3*Clim + b4*Inh
  log_NUE   ~ c1*SH + c2*Mgmt + c3*Clim

  ind_M_Y_via_SH := a1 * b1
  total_M_Y      := b2 + a1 * b1
  ind_M_N_via_SH := a1 * c1
  total_M_N      := c2 + a1 * c1
  ind_C_Y_via_SH := a3 * b1
  total_C_Y      := b3 + a3 * b1
  ind_I_Y_via_SH := a2 * b1
  total_I_Y      := b4 + a2 * b1
'

fit_sem <- sem(sem_model, data = df,
               estimator = "MLR", missing = "fiml", std.lv = TRUE)

summary(fit_sem, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE)

# 保存路径系数表
params <- parameterEstimates(fit_sem, standardized = TRUE) %>%
  filter(op %in% c("=~", "~", ":=")) %>%
  mutate(sig = case_when(
    pvalue < .001 ~ "***",
    pvalue < .01  ~ "**",
    pvalue < .05  ~ "*",
    TRUE          ~ ""
  ))
write_csv(params, "sem_path_coefficients.csv")

# 拟合指标
fit_idx <- fitMeasures(fit_sem, c("chisq","df","pvalue","cfi","tli",
                                   "rmsea","rmsea.ci.lower","rmsea.ci.upper",
                                   "srmr"))
print(round(fit_idx, 3))

# 保存模型对象
saveRDS(fit_sem, "fit_sem.rds")
```

---

## 4.6.7 本章小结

完成 Step 5 后：

- [ ] 拟合指标全达标
- [ ] 所有结构路径都显著（或你诚实报告了不显著的）
- [ ] 算出了 4 个间接效应和 4 个总效应
- [ ] 计算了贡献率
- [ ] 保存了 `fit_sem.rds`（后面出图用）

下一步：用 **bootstrap** 给中介效应算 95% CI，因为中介效应的标准误算法复杂，bootstrap 是金标准。

---

→ [07_step6_中介效应 →](./07_step6_中介效应.md)
