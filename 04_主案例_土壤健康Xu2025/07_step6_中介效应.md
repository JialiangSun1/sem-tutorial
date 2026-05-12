# 第 4.7 节 — Xu 论文 Step 6：中介效应 + Bootstrap CI

> 📖 **目标**：理解为什么中介效应必须用 bootstrap 算 CI，学会用 lavaan 跑 bootstrap，解读结果并画图。

---

## 4.7.1 为什么不能用普通标准误？

中介效应：

$$
\text{ind} = a \times b
$$

其中 a, b 是各自路径的回归系数。

它的方差近似（**Sobel 法**）：

$$
\text{Var}(ab) \approx b^2 \text{Var}(a) + a^2 \text{Var}(b) + \text{Var}(a)\text{Var}(b)
$$

**问题**：这个公式假设 ab 服从正态分布。但**ab 在小样本/中样本下并不正态**——它的分布是**右偏**的（两个正态变量乘积的分布有名字叫"normal product distribution"，明显非正态）。

**后果**：
- Sobel 法 95% CI 可能**漏掉真值**
- p 值偏保守（容易假阴性）

**解决方案**：**Bootstrap 重抽** —— 不假设分布，直接从数据估 ab 的经验分布。

---

## 4.7.2 Bootstrap 的直觉

```
原始数据 (N = 1500) → 跑 SEM → 算出 ab = 0.144

第 1 次重抽：从 1500 行里有放回随机抽 1500 行 → 跑 SEM → ab_1 = 0.139
第 2 次重抽：再抽 1500 行 → 跑 SEM → ab_2 = 0.151
...
第 1000 次重抽：→ ab_1000 = 0.142

得到 1000 个 ab 估计 → 排序，取 2.5% 和 97.5% 分位 → 95% CI
```

**1000 次是 lavaan 标配**。论文级研究有时用 5000-10000 次。

---

## 4.7.3 lavaan 跑 bootstrap 的代码

新建脚本 `05_bootstrap.R`：

```r
library(tidyverse)
library(lavaan)

df <- read_csv("soil_health_sim.csv")

# 用上一章的 SEM 模型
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
'

# === 跑 bootstrap (注意：会跑 5-15 分钟) ===
fit_boot <- sem(sem_model, data = df,
                estimator = "ML",            # bootstrap 时用 ML，不是 MLR
                se = "bootstrap",            # 关键!
                bootstrap = 1000,            # 重抽次数
                missing = "listwise",        # bootstrap 不支持 FIML，要先 drop_na
                std.lv = TRUE)

# === 看 bootstrap CI ===
parameterEstimates(fit_boot,
                   boot.ci.type = "bca.simple",  # bias-corrected accelerated
                   level = 0.95) %>%
  filter(op %in% c(":=", "~")) %>%
  select(label, lhs, op, rhs,
         est, ci.lower, ci.upper, pvalue) %>%
  print(n = 50)
```

> ⚠️ **bootstrap 不支持 FIML**——所以这里要 `missing = "listwise"`，等于先 drop_na。如果缺失多，先做多重填补（06 章）。

---

## 4.7.4 输出解读

```
              label   lhs   op       rhs    est    ci.lower  ci.upper  pvalue
1                    SH    ~       Mgmt   0.452   0.395     0.515     0.000
2                    SH    ~       Inh    0.378   0.318     0.442     0.000
...
20  ind_M_Y_via_SH ind_M  :=  ...        0.144   0.115     0.176     0.000
21       total_M_Y total  :=  ...        0.691   0.640     0.745     0.000
22  ind_M_N_via_SH ind_M  :=  ...        0.203   0.169     0.241     0.000
23       total_M_N total  :=  ...        0.385   0.340     0.434     0.000
```

**重点看 `ci.lower` 和 `ci.upper`**：

| 中介路径 | 估计 | 95% bootstrap CI |
|---------|------|----------------|
| Mgmt → SH → yield | 0.144 | [0.115, 0.176] |
| Mgmt → SH → NUE | 0.203 | [0.169, 0.241] |

**95% CI 不含 0** → ✅ 中介效应**显著**。

**论文报告**：

> "Management exerted a significant indirect effect on yield through soil health (β = 0.144, 95% bootstrap CI [0.115, 0.176], 1000 replications)."

---

## 4.7.5 BCa CI 是什么？

`boot.ci.type = "bca.simple"`：**Bias-Corrected and Accelerated**。

3 种常见 bootstrap CI：

| 类型 | lavaan 关键字 | 优劣 |
|------|--------------|------|
| **Percentile** | `"perc"` | 简单；不偏正不能纠正 |
| **BCa** | `"bca.simple"` | 标准做法，纠正偏度和加速 |
| **Norm** | `"norm"` | 假设 bootstrap 分布正态 |

**默认用 BCa**。

---

## 4.7.6 中介效应可视化

把直接 + 间接 + 总效应画在一张图上：

```r
# 提取 4 类效应
mediation_df <- parameterEstimates(fit_boot,
                                   boot.ci.type = "bca.simple") %>%
  filter(label %in% c("ind_M_Y_via_SH", "total_M_Y",
                      "ind_M_N_via_SH", "total_M_N")) %>%
  mutate(
    outcome = ifelse(grepl("_Y$", label), "Yield", "NUE"),
    type    = ifelse(grepl("ind", label), "Indirect (via SH)", "Total")
  )

# 加直接效应
direct_df <- parameterEstimates(fit_boot, boot.ci.type = "bca.simple") %>%
  filter((lhs == "log_yield" & rhs == "Mgmt") |
         (lhs == "log_NUE"   & rhs == "Mgmt")) %>%
  mutate(
    outcome = ifelse(lhs == "log_yield", "Yield", "NUE"),
    type    = "Direct",
    label   = ifelse(lhs == "log_yield", "direct_M_Y", "direct_M_N")
  )

med_all <- bind_rows(
  mediation_df %>% select(outcome, type, est, ci.lower, ci.upper),
  direct_df    %>% select(outcome, type, est, ci.lower, ci.upper)
) %>%
  mutate(type = factor(type, levels = c("Total", "Direct", "Indirect (via SH)")))

ggplot(med_all, aes(type, est, fill = type)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = ci.lower, ymax = ci.upper), width = 0.2) +
  facet_wrap(~ outcome, scales = "free_y") +
  geom_text(aes(label = sprintf("%.3f", est)), vjust = -0.5) +
  scale_fill_manual(values = c("Total" = "#2E86AB",
                               "Direct" = "#A23B72",
                               "Indirect (via SH)" = "#F18F01")) +
  labs(title = "Management 对 Yield/NUE 的效应分解",
       subtitle = "Bootstrap 1000 次, 95% BCa CI",
       y = "Standardized effect", x = "") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("Fig_06_mediation.pdf", width = 8, height = 5)
```

打开 `Fig_06_mediation.pdf` 你应该看到 2 个面板（Yield 和 NUE），每个里有 3 根柱（Total、Direct、Indirect），上面有数字。

---

## 4.7.7 中介比例 (Proportion Mediated)

定义：

$$
\text{PM} = \frac{\text{Indirect}}{\text{Total}}
$$

代码：

```r
# Yield
ind_y   <- mediation_df %>% filter(label == "ind_M_Y_via_SH") %>% pull(est)
total_y <- mediation_df %>% filter(label == "total_M_Y") %>% pull(est)
PM_y    <- ind_y / total_y
cat("Mgmt→Yield 中介比例 PM =", round(PM_y * 100, 1), "%\n")

# NUE
ind_n   <- mediation_df %>% filter(label == "ind_M_N_via_SH") %>% pull(est)
total_n <- mediation_df %>% filter(label == "total_M_N") %>% pull(est)
PM_n    <- ind_n / total_n
cat("Mgmt→NUE   中介比例 PM =", round(PM_n * 100, 1), "%\n")
```

预期输出：

```
Mgmt→Yield 中介比例 PM = 20.8 %
Mgmt→NUE   中介比例 PM = 52.7 %
```

> 📊 **关键洞察**：管理对 NUE 的效应**一半多通过土壤健康间接实现**——这就是论文 SH 对 NUE 贡献 22% 的统计逻辑。

---

## 4.7.8 中介效应分类（按 Baron & Kenny + Zhao et al. 2010）

根据直接 + 间接的显著性，中介有 5 种类型：

| 类型 | 直接 (c') | 间接 (ab) | 含义 |
|------|----------|----------|------|
| **完全中介** | 不显著 | 显著 | X 完全通过 M 影响 Y |
| **互补中介** | 显著且同号 | 显著同号 | M 是部分中介，方向一致 |
| **竞争中介** | 显著反号 | 显著反号 | M 是部分中介，方向相反 |
| **仅直接** | 显著 | 不显著 | 没有中介 |
| **无效果** | 不显著 | 不显著 | X 不影响 Y |

我们的 Mgmt → Yield 案例：
- 直接 b2 = 0.547 *** （显著正）
- 间接 ab = 0.144 *** （显著正）
- → **互补中介** ✅

---

## 4.7.9 进阶：序列中介 (Sequential Mediation)

如果你假设 X → M1 → M2 → Y 这种"两段中介"：

```r
# 假设我们想看 Clim → Inh → SH → Yield (虚构)
sem_seq <- '
  SH ~ a1*Mgmt + a2*Inh + a3*Clim
  Inh ~ a4*Clim       # Clim → Inh
  log_yield ~ b1*SH + b2*Mgmt

  # 序列中介: Clim → Inh → SH → Yield
  ind_seq := a4 * a2 * b1
'
# (我们的真实模型里没有 Clim → Inh 路径，这里只是示例语法)
```

---

## 4.7.10 全代码 (`05_bootstrap.R`)

```r
library(tidyverse)
library(lavaan)

df <- read_csv("soil_health_sim.csv") %>% drop_na()  # bootstrap 不支持 fiml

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

set.seed(42)   # 让 bootstrap 可复现
fit_boot <- sem(sem_model, data = df,
                estimator = "ML",
                se = "bootstrap",
                bootstrap = 1000,
                std.lv = TRUE)

# 表
boot_table <- parameterEstimates(fit_boot,
                                  boot.ci.type = "bca.simple",
                                  level = 0.95) %>%
  filter(op %in% c(":=", "~", "=~")) %>%
  mutate(sig = case_when(pvalue < .001 ~ "***",
                         pvalue < .01  ~ "**",
                         pvalue < .05  ~ "*",
                         TRUE          ~ ""))

write_csv(boot_table, "sem_bootstrap_results.csv")
saveRDS(fit_boot, "fit_boot.rds")

print(boot_table %>% filter(op == ":="))
```

---

## 4.7.11 本章小结

- [ ] 理解为什么中介必须 bootstrap
- [ ] 跑了 1000 次 bootstrap
- [ ] 报告了 BCa 95% CI
- [ ] 算了中介比例 PM
- [ ] 出了中介效应分解图

---

→ [08_step7_拟合诊断 →](./08_step7_拟合诊断.md)
