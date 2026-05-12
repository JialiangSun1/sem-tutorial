# 第 4.5 节 — Xu 论文 Step 4：测量模型 (CFA) 详解

> 📖 **目标**：跑出 4 个潜变量的 CFA，**逐行解释每个 lavaan 输出**，学会判断"测量模型 OK 吗"。

---

## 4.5.1 为什么先跑 CFA 不直接 SEM？

回忆 03 章的 **two-step approach**（Anderson & Gerbing 1988）：

```
Step 1: CFA — 验证"指标 → 潜变量"的测量部分对不对
Step 2: SEM — 加因果路径
```

**为什么这么做？**

如果你直接跑 full SEM 失败了，你**不知道**问题出在测量部分还是结构部分。先跑 CFA：
- CFA OK + SEM 失败 → 问题在结构（路径假设错了）
- CFA 不 OK → 测量部分要改（指标要换、要加残差相关）

**别图省事跳过 CFA**。

---

## 4.5.2 CFA 模型语法

新建脚本 `03_cfa.R`，写：

```r
# === 0. 加载包 ===
library(tidyverse)
library(lavaan)
library(semPlot)

# === 1. 读数据 ===
df <- read_csv("soil_health_sim.csv")

# === 2. 写测量模型 ===
cfa_model <- '
  # 4 个潜变量

  SH    =~ SOC + TN + MBC + BD_inv + pH_dist + CEC
  Clim  =~ T_mean + P_mean + GDD
  Mgmt  =~ N_fert + irrig + tillage
  Inh   =~ clay + sand + slope
'

# === 3. 跑 CFA ===
fit_cfa <- cfa(cfa_model,
               data = df,
               estimator = "MLR",        # robust ML
               missing = "fiml",         # FIML 处理缺失
               std.lv = TRUE)            # 潜变量标准化（方差固定为 1）

# === 4. 查看结果 ===
summary(fit_cfa, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE)
```

让我们**逐字解释这段代码**。

---

## 4.5.3 代码逐行解读

### `cfa_model <- '...'`

`'` 单引号包起来的是 **lavaan 模型字符串**。每一行 `=~` 定义一个潜变量。

注意：
- 潜变量名（SH, Clim, ...）你**任意起**，但**别用 R 保留字**（如 `T`、`F`、`if`）
- `=~` 左边是潜变量，右边用 `+` 列指标
- **每个潜变量第一个指标的载荷默认固定为 1**（用于"定标"）；但因为我们设了 `std.lv = TRUE`，潜变量标准化后所有载荷都自由估

### `cfa(cfa_model, data = df, ...)`

`cfa()` 是 lavaan 专门跑 CFA 的函数（实际是 `lavaan()` 的封装）。区别于 `sem()`：CFA 默认潜变量之间**自由相关**，没有结构路径。

### `estimator = "MLR"`

**Robust Maximum Likelihood**。
- 标准误用 Huber-White 法（对非正态稳健）
- χ² 用 Satorra-Bentler scaling

数据非正态时**强烈推荐**。

### `missing = "fiml"`

**Full Information Maximum Likelihood**。处理缺失值，比 listwise 删除好。

### `std.lv = TRUE`

把潜变量方差固定为 1，让所有载荷都自由估（否则第一个载荷固定 1）。

**好处**：得到的载荷都在同一尺度，**便于解读和比较**。

---

## 4.5.4 输出逐部分解读

跑完 `summary(...)` 你会看到一长串输出。**别慌**，我们一段段读。

### Part A: 模型基本信息

```
lavaan 0.6-17 ended normally after 30 iterations

  Estimator                                         ML
  Optimization method                           NLMINB
  Number of model parameters                        45

  Number of observations                          1500
  Number of missing patterns                        15
```

**解读**：
- `ended normally`：✅ 模型收敛了。如果是 `did not converge`，模型有问题
- `Number of model parameters = 45`：估了 45 个参数（载荷 + 残差 + 协方差 + 截距）
- `Number of observations = 1500`：你的样本量
- `Number of missing patterns = 15`：FIML 检测到 15 种缺失模式

### Part B: 拟合指标 (最重要!)

```
Model Test User Model:
                                              Standard      Robust
  Test Statistic                                 245.3       198.5
  Degrees of freedom                              115         115
  P-value (Chi-square)                          0.000       0.000
  Scaling correction factor                                  1.235

Model Test Baseline Model:
  Test statistic                              5234.5     4821.0
  Degrees of freedom                             136        136
  P-value                                      0.000      0.000

User Model versus Baseline Model:
  Comparative Fit Index (CFI)                  0.972      0.974
  Tucker-Lewis Index (TLI)                     0.967      0.969
  Robust Comparative Fit Index (CFI)                      0.974

Loglikelihood and Information Criteria:
  Loglikelihood user model (H0)            -32145.21  -32145.21
  Loglikelihood unrestricted model (H1)    -32022.55  -32022.55
  ...

Root Mean Square Error of Approximation:
  RMSEA                                         0.041      0.038
  90 Percent confidence interval - lower         0.034      0.030
  90 Percent confidence interval - upper         0.048      0.045
  P-value RMSEA <= 0.05                          1.000      1.000
  ...

Standardized Root Mean Square Residual:
  SRMR                                          0.038      0.038
```

**解读** (用 01.4 节的标准):

| 指标 | 数值 | 标准 | 判断 |
|------|------|------|------|
| χ²/df | 245/115 = 2.13 | < 3 | ✅ 优 |
| CFI | 0.972 | > 0.95 | ✅ 优 |
| TLI | 0.967 | > 0.95 | ✅ 优 |
| RMSEA | 0.041 (CI: 0.034-0.048) | < 0.06 | ✅ 优 |
| SRMR | 0.038 | < 0.08 | ✅ 优 |

**结论**：✅ 测量模型拟合**优秀**，可以进 Step 5（结构模型）。

---

### Part C: 载荷 (Loadings)

```
Latent Variables:
                   Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
  SH =~
    SOC               0.852    0.025   34.08    0.000    0.852    0.834
    TN                0.798    0.024   33.25    0.000    0.798    0.812
    MBC               0.692    0.025   27.68    0.000    0.692    0.701
    BD_inv            0.598    0.027   22.15    0.000    0.598    0.612
    pH_dist           0.541    0.028   19.32    0.000    0.541    0.555
    CEC               0.643    0.026   24.73    0.000    0.643    0.658
  Clim =~
    T_mean            0.785    0.025   31.40    0.000    0.785    0.795
    P_mean            0.715    0.026   27.50    0.000    0.715    0.725
    GDD               0.752    0.025   30.08    0.000    0.752    0.760
  Mgmt =~
    N_fert            0.812    0.025   32.48    0.000    0.812    0.825
    irrig             0.652    0.027   24.15    0.000    0.652    0.668
    tillage           0.548    0.029   18.90    0.000    0.548    0.562
  Inh =~
    clay              0.751    0.026   28.88    0.000    0.751    0.762
    sand              0.702    0.026   27.00    0.000    0.702    0.712
    slope             0.498    0.030   16.60    0.000    0.498    0.512
```

**逐列解释**：

| 列 | 含义 |
|---|---|
| `Estimate` | 非标准化载荷（潜变量增 1 单位，指标增多少单位） |
| `Std.Err` | 标准误 |
| `z-value` | 检验统计量（Estimate / Std.Err） |
| `P(>\|z\|)` | p 值（< 0.05 即显著） |
| `Std.lv` | 潜变量标准化后的载荷 |
| `Std.all` | 所有变量都标准化后的载荷（**论文用这个**） |

**判断载荷好坏**：

| Std.all | 评价 |
|---------|------|
| > 0.7 | 优秀 |
| 0.5 - 0.7 | 可接受 |
| 0.3 - 0.5 | 弱，考虑去掉 |
| < 0.3 | 应去掉 |

我们的结果 (`Std.all`)：

- SH 指标：0.83, 0.81, 0.70, 0.61, 0.56, 0.66 → **全部 > 0.5**，✅
- Clim 指标：0.80, 0.73, 0.76 → ✅
- Mgmt 指标：0.83, 0.67, 0.56 → ✅
- Inh 指标：0.76, 0.71, 0.51 → slope 略低但可接受

**结论**：所有载荷可接受，没有需要删的指标。

---

### Part D: 潜变量协方差 (Covariances)

```
Covariances:
                   Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
  SH ~~
    Clim              0.225    0.045    5.00    0.000    0.225    0.225
    Mgmt              0.498    0.038   13.10    0.000    0.498    0.498
    Inh               0.412    0.041   10.05    0.000    0.412    0.412
  Clim ~~
    Mgmt              0.085    0.035    2.43    0.015    0.085    0.085
    Inh               0.061    0.034    1.79    0.073    0.061    0.061
  Mgmt ~~
    Inh               0.092    0.036    2.56    0.011    0.092    0.092
```

**解读**：

- 默认 CFA 中，潜变量**两两相关**（`~~`）
- `Std.all` 列就是**潜变量间的相关系数**
- SH-Mgmt 相关 0.50 — 中等，OK
- SH-Inh 相关 0.41 — 中等，OK
- 没有任何 > 0.85 — ✅ 没有"潜变量重复"问题

**警告标志**：
- 如果某对潜变量相关 > 0.85，它们可能本质是同一个东西。要么合并，要么重定义。
- 如果某对潜变量相关 < 0.05 还显著负相关，要重新审视理论假设。

---

### Part E: 残差方差 (Variances)

```
Variances:
                   Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
   .SOC              0.318    0.018   17.67    0.000    0.318    0.305
   .TN               0.331    0.018   18.39    0.000    0.331    0.341
   .MBC              0.498    0.022   22.64    0.000    0.498    0.508
   ...
    SH               1.000                              1.000    1.000
    Clim             1.000                              1.000    1.000
    Mgmt             1.000                              1.000    1.000
    Inh              1.000                              1.000    1.000
```

- `.SOC` 等是**指标的残差方差**（潜变量解释不了的部分）
- SH, Clim 等的方差固定为 1（因 `std.lv = TRUE`）

---

### Part F: R² (rsquare)

```
R-Square:

                   Estimate
    SOC               0.695
    TN                0.659
    MBC               0.492
    BD_inv            0.375
    pH_dist           0.308
    CEC               0.433
    T_mean            0.632
    ...
```

**解读**：每个指标被对应潜变量解释的方差比例。

- SOC R² = 0.69 → 土壤健康解释了 69% 的 SOC 方差
- pH_dist R² = 0.31 → 只解释 31%，说明 pH 还有很多变化是土壤健康之外的因素

**经验判断**：R² > 0.5 是好的；< 0.3 偏弱。

---

## 4.5.5 模型修正 — 看 modindices

如果拟合不达标，怎么办？

```r
# 看哪些路径"加进去能改善拟合"
mi <- modindices(fit_cfa, sort = TRUE, maximum.number = 15)
print(mi)
```

输出像：

```
       lhs op   rhs     mi    epc   sepc.lv  sepc.all
12     SOC ~~   TN     45.21  0.18    0.18     0.21
8      MBC ~~   CEC    32.10  0.12    0.12     0.18
5      SH  =~   T_mean 25.30  0.15    0.15     0.16
...
```

**解读**：
- `mi` (Modification Index)：加这条路径预计 χ² 降多少（越大越值得）
- `sepc.all`：加进去后该路径的标准化估计

**两类修正建议**：

| 建议 | 啥意思 | 处理 |
|------|--------|------|
| `SOC ~~ TN` | 残差相关 | 如果有理论依据（都测有机质），可以加 |
| `SH =~ T_mean` | 跨载荷 (cross-loading) | T_mean 同时载到 SH 上 → 一般**不加**（破坏因子结构） |

### 加残差相关的代码

```r
cfa_model_v2 <- '
  SH    =~ SOC + TN + MBC + BD_inv + pH_dist + CEC
  Clim  =~ T_mean + P_mean + GDD
  Mgmt  =~ N_fert + irrig + tillage
  Inh   =~ clay + sand + slope

  # 残差相关 (基于理论：SOC 和 TN 都测有机质)
  SOC ~~ TN
'

fit_v2 <- cfa(cfa_model_v2, data = df, estimator = "MLR", std.lv = TRUE)
```

---

## 4.5.6 出 CFA 路径图

```r
library(semPlot)
pdf("Fig_04_CFA.pdf", width = 12, height = 9)
semPaths(fit_cfa,
         what = "std",                    # 显示标准化系数
         layout = "tree2",                # 树状布局
         residuals = FALSE,               # 不显示残差
         intercepts = FALSE,
         edge.label.cex = 1.0,
         sizeMan = 6, sizeLat = 10,
         color = list(lat = "skyblue", man = "lightyellow"),
         nCharNodes = 8)
dev.off()
```

打开 `Fig_04_CFA.pdf` 你应该看到 4 个潜变量椭圆，每个连着 3-6 个观测变量矩形，箭头上标着标准化载荷。

---

## 4.5.7 全代码总结 (`03_cfa.R`)

```r
library(tidyverse)
library(lavaan)
library(semPlot)

df <- read_csv("soil_health_sim.csv")

cfa_model <- '
  SH    =~ SOC + TN + MBC + BD_inv + pH_dist + CEC
  Clim  =~ T_mean + P_mean + GDD
  Mgmt  =~ N_fert + irrig + tillage
  Inh   =~ clay + sand + slope
'

fit_cfa <- cfa(cfa_model, data = df,
               estimator = "MLR", missing = "fiml", std.lv = TRUE)

summary(fit_cfa, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE)

# 拟合指标提取
fitMeasures(fit_cfa, c("chisq","df","pvalue","cfi","tli",
                       "rmsea","rmsea.ci.lower","rmsea.ci.upper",
                       "srmr"))

# 标准化载荷表
loadings <- parameterEstimates(fit_cfa, standardized = TRUE) %>%
  filter(op == "=~") %>%
  select(Latent = lhs, Indicator = rhs, Loading = std.all,
         SE = se, P = pvalue) %>%
  arrange(Latent, -Loading)
print(loadings)

# 出图
semPaths(fit_cfa, what = "std", layout = "tree2",
         residuals = FALSE, intercepts = FALSE,
         edge.label.cex = 1.0,
         sizeMan = 6, sizeLat = 10,
         color = list(lat = "skyblue", man = "lightyellow"))
```

---

## 4.5.8 本章小结

完成 CFA 后你应该有：

- [ ] 拟合指标全部达标 (CFI > 0.95, RMSEA < 0.06, SRMR < 0.08)
- [ ] 所有载荷 std.all > 0.5
- [ ] 没有潜变量间相关 > 0.85
- [ ] 一张 CFA 路径图（`Fig_04_CFA.pdf`）

✅ 测量部分 OK，进入下一步：加因果路径，跑 full SEM。

---

→ [06_step5_结构模型详解 →](./06_step5_结构模型详解.md)
