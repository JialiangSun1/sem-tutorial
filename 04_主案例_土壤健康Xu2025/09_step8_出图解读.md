# 第 4.9 节 — Xu 论文 Step 8：出图与解读 (Nature 风格)

> 📖 **目标**：把 SEM 结果做成**论文级**的 5 张图，并教你如何**解读**。

---

## 4.9.1 论文 SEM 一般要做哪几张图？

| 图 | 内容 | R 包 |
|---|---|---|
| **Fig 1** | 概念路径图 (理论假设) | PowerPoint / draw.io（手画） |
| **Fig 2** | SEM 路径图 + 标准化系数 | semPlot / lavaanPlot |
| **Fig 3** | 各驱动力的相对贡献柱状图 | ggplot2 |
| **Fig 4** | 中介效应分解图 | ggplot2 |
| **Fig 5** | 路径系数 forest plot | ggplot2 |

我们一个个做。

---

## 4.9.2 准备：加载结果

新建脚本 `06_plots.R`：

```r
library(tidyverse)
library(lavaan)
library(semPlot)
library(lavaanPlot)
library(scales)

# 加载 06 章保存的 SEM 结果
fit_sem  <- readRDS("fit_sem.rds")
fit_boot <- readRDS("fit_boot.rds")  # 07 章 bootstrap 结果

# 提取参数
params <- parameterEstimates(fit_sem, standardized = TRUE)
boot_params <- parameterEstimates(fit_boot, boot.ci.type = "bca.simple")
```

---

## 4.9.3 Fig 2: SEM 路径图 (semPlot)

### 基础版

```r
pdf("Fig_2_SEM_basic.pdf", width = 14, height = 9)
semPaths(fit_sem,
         what = "std",                    # 标准化系数
         layout = "tree2",                # 树状布局
         residuals = FALSE,
         intercepts = FALSE,
         edge.label.cex = 1.0,
         sizeMan = 6, sizeLat = 12,
         color = list(lat = "#A8D5BA", man = "#FFE9A0"))
dev.off()
```

### 进阶版 (颜色按显著性分组)

```r
# 找出每条路径的显著性
sig_edges <- params %>%
  filter(op %in% c("=~", "~")) %>%
  mutate(sig_color = case_when(
    pvalue < .001 ~ "darkred",
    pvalue < .01  ~ "red",
    pvalue < .05  ~ "orange",
    TRUE          ~ "gray"
  ))

pdf("Fig_2_SEM_advanced.pdf", width = 14, height = 9)
semPaths(fit_sem,
         what = "std",
         layout = "tree2",
         residuals = FALSE,
         intercepts = FALSE,
         edge.label.cex = 1.2,
         sizeMan = 5, sizeLat = 11,
         label.scale = FALSE,
         color = list(lat = "#A8D5BA", man = "#FFE9A0"),
         edge.color = "darkblue",
         border.color = "black",
         border.width = 2)

# 加 legend
legend("bottomleft",
       legend = c("p < 0.001", "p < 0.01", "p < 0.05", "ns"),
       col = c("darkred", "red", "orange", "gray"),
       lwd = 2, cex = 0.8)
dev.off()
```

### 用 lavaanPlot 做更美的图

```r
library(lavaanPlot)

lavaanPlot(model = fit_sem,
           node_options = list(shape = "box", fontname = "Helvetica"),
           edge_options = list(color = "grey"),
           coefs = TRUE,                    # 显示系数
           stand = TRUE,                    # 标准化
           sig = .05,                       # 只显示 p < 0.05 的边
           stars = c("regress", "covs", "latent"))
# 输出 HTML 可在 RStudio Viewer 看
```

> 💡 lavaanPlot 用 graphviz 渲染，比 semPlot 漂亮，但布局自定义少。

---

## 4.9.4 Fig 3: 相对贡献柱状图

```r
# 从 SEM 提取总效应
total_M_Y <- params %>% filter(label == "total_M_Y") %>% pull(std.all)
total_S_Y <- params %>% filter(lhs == "log_yield" & rhs == "SH") %>% pull(std.all)
total_C_Y <- params %>% filter(label == "total_C_Y") %>% pull(std.all)
total_I_Y <- params %>% filter(label == "total_I_Y") %>% pull(std.all)

total_M_N <- params %>% filter(label == "total_M_N") %>% pull(std.all)
total_S_N <- params %>% filter(lhs == "log_NUE" & rhs == "SH") %>% pull(std.all)
total_C_N <- params %>% filter(lhs == "log_NUE" & rhs == "Clim") %>% pull(std.all)

# 算贡献率
contrib_y <- tibble(
  driver = c("Management","Soil Health","Climate","Inherent"),
  effect = c(total_M_Y, total_S_Y, total_C_Y, total_I_Y),
  outcome = "Yield"
) %>%
  mutate(contribution = abs(effect) / sum(abs(effect)) * 100)

contrib_n <- tibble(
  driver = c("Management","Soil Health","Climate"),
  effect = c(total_M_N, total_S_N, total_C_N),
  outcome = "NUE"
) %>%
  mutate(contribution = abs(effect) / sum(abs(effect)) * 100)

contrib_all <- bind_rows(contrib_y, contrib_n) %>%
  mutate(driver = factor(driver, levels = c("Management","Soil Health",
                                            "Climate","Inherent")))

# 出图
ggplot(contrib_all, aes(x = outcome, y = contribution, fill = driver)) +
  geom_col(position = "stack", width = 0.6) +
  geom_text(aes(label = paste0(round(contribution,1), "%")),
            position = position_stack(vjust = 0.5), color = "white", size = 4.5) +
  scale_fill_manual(values = c("Management" = "#1f77b4",
                               "Soil Health" = "#2ca02c",
                               "Climate"     = "#ff7f0e",
                               "Inherent"    = "#9467bd")) +
  labs(title = "各驱动力对 Yield 与 NUE 的相对贡献",
       y = "贡献率 (%)", x = "", fill = "Driver") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right")

ggsave("Fig_3_contribution.pdf", width = 8, height = 6)
```

**预期看到**：
- Yield 柱：Management 占最大头 (~50%+)，SH 次之，Climate、Inherent 较小
- NUE 柱：SH 占比**显著比 Yield 高**（这是论文核心发现）

---

## 4.9.5 Fig 4: 中介效应分解（直接 vs 间接）

我们 07 章已经做过，这里用 bootstrap 结果重做加 CI：

```r
mediation_df <- boot_params %>%
  filter(label %in% c("ind_M_Y_via_SH", "total_M_Y",
                      "ind_M_N_via_SH", "total_M_N")) %>%
  mutate(
    outcome = ifelse(grepl("_Y$", label), "Yield", "NUE"),
    type    = ifelse(grepl("ind", label), "Indirect (via SH)", "Total")
  )

# 算直接 = 总 - 间接
direct_y <- mediation_df %>% filter(label == "total_M_Y") %>% pull(est) -
            mediation_df %>% filter(label == "ind_M_Y_via_SH") %>% pull(est)
direct_n <- mediation_df %>% filter(label == "total_M_N") %>% pull(est) -
            mediation_df %>% filter(label == "ind_M_N_via_SH") %>% pull(est)

direct_df <- tibble(
  outcome = c("Yield", "NUE"),
  type    = "Direct",
  est     = c(direct_y, direct_n),
  ci.lower = NA,    # 直接效应可单独 bootstrap，简化此处
  ci.upper = NA
)

med_all <- bind_rows(
  mediation_df %>% select(outcome, type, est, ci.lower, ci.upper),
  direct_df
) %>%
  mutate(type = factor(type, levels = c("Total","Direct","Indirect (via SH)")))

ggplot(med_all, aes(type, est, fill = type)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = ci.lower, ymax = ci.upper), width = 0.2, color = "black") +
  geom_text(aes(label = sprintf("%.3f", est)), vjust = -0.7, size = 4.5) +
  facet_wrap(~ outcome, scales = "free_y") +
  scale_fill_manual(values = c("Total" = "#2E86AB",
                               "Direct" = "#A23B72",
                               "Indirect (via SH)" = "#F18F01")) +
  labs(title = "Management 对 Yield/NUE 的效应分解",
       subtitle = "Bootstrap 1000 次, 95% BCa CI",
       y = "Standardized effect", x = "") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none")

ggsave("Fig_4_mediation_dissect.pdf", width = 9, height = 5)
```

---

## 4.9.6 Fig 5: 路径系数 forest plot

```r
# 提取所有结构路径
path_df <- params %>%
  filter(op == "~") %>%
  mutate(
    path = paste0(rhs, " → ", lhs),
    sig  = case_when(pvalue < .001 ~ "***",
                     pvalue < .01  ~ "**",
                     pvalue < .05  ~ "*",
                     TRUE          ~ "ns")
  ) %>%
  arrange(std.all)

# CI 用 bootstrap 的
boot_paths <- boot_params %>%
  filter(op == "~") %>%
  select(lhs, rhs, est_boot = est, ci.lower, ci.upper)

path_df <- path_df %>%
  left_join(boot_paths, by = c("lhs","rhs"))

ggplot(path_df, aes(x = std.all, y = reorder(path, std.all))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  geom_errorbarh(aes(xmin = ci.lower, xmax = ci.upper), height = 0.2, color = "steelblue") +
  geom_point(size = 3.5, color = "steelblue") +
  geom_text(aes(label = sig), nudge_x = 0.05, size = 5) +
  labs(title = "SEM 结构路径系数 (标准化)",
       subtitle = "误差棒 = bootstrap 95% CI",
       x = "Standardized estimate", y = "") +
  theme_minimal(base_size = 14)

ggsave("Fig_5_forest.pdf", width = 9, height = 7)
```

---

## 4.9.7 Fig 1: 概念图 (用 DiagrammeR)

```r
library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

g <- grViz("
digraph SEM_concept {
  graph [layout = dot, rankdir = LR]

  node [shape = ellipse, style = filled, fillcolor = '#A8D5BA',
        fontname = 'Helvetica', fontsize = 14]
  Mgmt [label = 'Management']
  SH   [label = 'Soil Health']
  Clim [label = 'Climate']
  Inh  [label = 'Inherent Soil']

  node [shape = box, fillcolor = '#FFE9A0']
  Yield [label = 'Yield']
  NUE   [label = 'NUE']

  Mgmt -> SH    [label = ' a1 (+) ']
  Inh  -> SH    [label = ' a2 (+) ']
  Clim -> SH    [label = ' a3 (+) ']

  SH   -> Yield [label = ' b1 (+) ', color = darkgreen, penwidth = 2]
  Mgmt -> Yield [label = ' b2 (+) ']
  Clim -> Yield [label = ' b3 (+) ']
  Inh  -> Yield [label = ' b4 (+) ']

  SH   -> NUE   [label = ' c1 (+) ', color = darkgreen, penwidth = 2]
  Mgmt -> NUE   [label = ' c2 (+) ']
  Clim -> NUE   [label = ' c3 (+) ']
}
")

# 保存为 PDF
g %>% export_svg() %>% charToRaw() %>% rsvg_pdf("Fig_1_conceptual.pdf")
```

---

## 4.9.8 出图的几个共同建议

### 1. 颜色选择

避免红绿（色盲不友好）。推荐配色：
- viridis 色板（`scale_fill_viridis_d()`）
- ColorBrewer（`scale_fill_brewer(palette = "Set2")`）

### 2. 字体大小

`base_size = 14` 是论文标准（缩到 PDF 列宽时仍清晰）。

### 3. 标签

- 标题简洁 (5-10 字)
- 副标题写**关键信息**（如样本量、bootstrap 次数）
- 轴标签写**单位**

### 4. 文件格式

- **PDF**：矢量，用于论文
- **PNG**：栅格，用于 PPT (300 dpi)

```r
ggsave("Fig.pdf", width = 8, height = 6)        # PDF (矢量)
ggsave("Fig.png", width = 8, height = 6, dpi = 300)  # PNG
```

---

## 4.9.9 一张图的"自检清单"

把图给同行看前，检查：

- [ ] 标题清楚说"图在画啥"
- [ ] 所有轴标签都有单位
- [ ] 颜色对色盲友好
- [ ] 图例位置合理（不挡数据）
- [ ] 字体大小合适（PPT 投屏看清楚）
- [ ] 输出 PDF 不糊
- [ ] 图说 (caption) 写明 N、p 标记、误差棒含义

---

## 4.9.10 论文级 SEM 报告模板

```markdown
**Methods**

We fitted a structural equation model (SEM) to estimate the
contributions of management, soil health, climate, and inherent
soil properties to crop yield and nitrogen use efficiency (NUE).
Soil health was modeled as a latent variable measured by SOC, TN,
MBC, BD (inverse), pH (deviation from 6.5), and CEC. Climate was
modeled as a latent variable measured by mean temperature, mean
precipitation, and growing degree days. Management was measured
by N fertilizer rate, irrigation share, and tillage intensity.
Inherent soil was measured by clay content, sand content, and slope.

The SEM was estimated using robust maximum likelihood (MLR) with
full information maximum likelihood (FIML) for missing data
(N = 1,500 observations). Indirect effects were tested using
1,000 bootstrap replications with bias-corrected accelerated (BCa)
95% confidence intervals. Model fit was assessed using χ²/df,
CFI, TLI, RMSEA, and SRMR.

All analyses were conducted in R 4.3.1 using the lavaan package
(version 0.6-17).

**Results**

The SEM showed excellent fit (χ²/df = 2.28, CFI = 0.964,
TLI = 0.957, RMSEA = 0.045 [90% CI 0.038-0.052], SRMR = 0.044).
Soil health was significantly influenced by management (β = 0.45,
p < 0.001), inherent soil (β = 0.38, p < 0.001), and climate
(β = 0.20, p < 0.001). Soil health in turn positively affected
yield (β = 0.32, p < 0.001) and NUE (β = 0.45, p < 0.001).

The total effect of management on yield was 0.69 (95% CI
[0.64, 0.74]), with 21% mediated through soil health. The total
effect on NUE was 0.39 (95% CI [0.34, 0.43]), with 53% mediated
through soil health, indicating that improvements in soil health
play a particularly important role for NUE.
```

---

## 4.9.11 本章小结

完成本章后你应有：

- [ ] `Fig_1_conceptual.pdf` (概念图)
- [ ] `Fig_2_SEM_advanced.pdf` (SEM 路径图)
- [ ] `Fig_3_contribution.pdf` (贡献率柱)
- [ ] `Fig_4_mediation_dissect.pdf` (中介分解)
- [ ] `Fig_5_forest.pdf` (路径 forest plot)
- [ ] 论文 Methods + Results 段写法

---

→ [10_完整代码可执行 →](./10_完整代码可执行.md)
