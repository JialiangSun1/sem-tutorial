# 第 4.8 节 — Xu 论文 Step 7：拟合诊断与模型修正

> 📖 **目标**：模型拟合不达标怎么办？学会**诊断 → 定位问题 → 修正 → 重跑**的完整流程。

> ✅ 我们 Xu 案例已经达标了。但**真实研究**多半第一次跑不达标。本章教你**救火**。

---

## 4.8.1 拟合不达标的"症状"清单

跑完 SEM，最不希望看到的几种情况：

### 症状 1：CFI < 0.90, RMSEA > 0.10

```
CFI = 0.852
RMSEA = 0.118
SRMR = 0.094
```

→ 模型严重不拟合。八成是**测量模型错了**或**理论假设错了**。

### 症状 2：CFI 在 0.90-0.95, RMSEA 在 0.06-0.10

```
CFI = 0.928
RMSEA = 0.078
```

→ 接近达标但有改进空间。**最常见情况**，本章重点。

### 症状 3：模型不收敛

```
Warning: lavaan WARNING: the optimizer (NLMINB) did not converge!
```

→ 模型本身有数值问题。

### 症状 4：标准误异常

```
Warning: lavaan WARNING: some estimated lv variances are negative
```

→ 出现负方差（"Heywood case"），样本太小或模型不可识别。

---

## 4.8.2 诊断步骤一：看 modindices

```r
mi <- modindices(fit, sort = TRUE, maximum.number = 20, op = "~~")
# op = "~~" 只看残差相关建议（最常加的）
print(mi)
```

输出：

```
       lhs op   rhs     mi    epc   sepc.lv  sepc.all
12     SOC ~~   TN     45.21  0.180  0.180    0.215
8      MBC ~~   CEC    32.10  0.120  0.120    0.182
5      T_mean ~~ P_mean 22.30 0.090  0.090    0.110
...
```

**modindex (mi) 越大，加这条路径预计 χ² 降越多。**

---

## 4.8.3 4 大类问题及对策

### 问题 A：指标残差相关（最常见）

**症状**：`modindices` 输出大量 `~~` 建议，比如 `SOC ~~ TN`。

**原因**：两个指标共享某种"测量误差源"——比如都是测有机质（SOC ≈ TN × 系数），它们的残差不独立。

**理论判断**：
- ✅ **可加**：有合理共享来源（同方法测、同时段测、同一物理过程）
- ❌ **不加**：纯粹为拟合改善而加（数据驱动，审稿人会怼）

**修正代码**：

```r
sem_model_v2 <- '
  SH    =~ SOC + TN + MBC + BD_inv + pH_dist + CEC
  ...

  # 加残差相关 (理由: SOC 和 TN 都直接测有机碳/氮，存在共变测量误差)
  SOC ~~ TN
'

fit_v2 <- sem(sem_model_v2, data = df, estimator = "MLR", std.lv = TRUE)
```

### 问题 B：指标载荷低 (< 0.4)

**症状**：CFA 表里某指标 `Std.all` < 0.4。

**例**：
```
SH =~
  pH_dist  Std.all = 0.32       ← 偏低!
```

**对策**：

1. **去掉这个指标**（最常见）
2. **变换它**（如 `pH^2` 或 `|pH-6.5|`）
3. **重新审视**这个指标是否真的反映该潜变量

### 问题 C：跨载荷 (cross-loading)

**症状**：`modindices` 建议 `SH =~ T_mean`（T_mean 跨载到 SH）。

**对策**：**一般不加跨载荷**——会破坏因子结构的纯洁性。

如果一定要加，需理论支持（例如温度通过影响有机质分解直接和"土壤健康"相关）。

### 问题 D：模型路径太多 / 不显著路径

**对策**：**逐步删不显著路径**，让模型更简洁。

```r
sem_v3 <- '
  ...
  SH ~ a1*Mgmt + a2*Inh           # 删掉了 a3*Clim (假设它不显著)
  log_yield ~ b1*SH + b2*Mgmt
  ...
'
```

---

## 4.8.4 不同拟合指标"病灶"对照表

| 指标 | 偏低/偏高的可能原因 | 对策 |
|------|---------------------|------|
| **χ²/df 大** | 样本大 + 模型有微小偏离 | 看 CFI/RMSEA 即可 |
| **CFI 低** | 模型整体不解释数据 | 加路径或换指标 |
| **TLI < CFI** | 模型过于复杂 | 删冗余路径 |
| **RMSEA 高** | 模型残差大 | 加残差相关或重新审视假设 |
| **SRMR 高** | 协方差结构匹配差 | 看 modindices 找漏的路径 |
| **RMSEA OK + SRMR 高** | 大部分匹配但少数协方差严重偏 | 找出问题对（modindices） |

---

## 4.8.5 诊断步骤二：看残差矩阵

```r
# 标准化残差矩阵
resid <- residuals(fit, type = "standardized")$cov
print(round(resid, 2))
```

输出像：

```
        SOC    TN    MBC   BD_inv pH_dist CEC ...
SOC      0.0   2.5  -1.2   0.5    0.3    1.8
TN       2.5   0.0   0.8  -0.6    0.2    0.4
...
```

**解读**：
- 数字 = 标准化残差（数据协方差 - 模型协方差）
- |残差| > 2 → 模型在这对变量上"拟合差"
- 找出最大几对 → 想想为什么

---

## 4.8.6 实战修正流程

```r
# 第 1 次跑
fit1 <- sem(model_v1, data = df, estimator = "MLR", std.lv = TRUE)
fitMeasures(fit1, c("cfi","rmsea","srmr"))
# 假设: CFI = 0.92, RMSEA = 0.08, SRMR = 0.07 → 不达标

# 看 modindices
modindices(fit1, sort = TRUE, maximum.number = 10)
# 假设最大 mi 是 SOC ~~ TN (mi = 50)

# 想理由: SOC 和 TN 都测有机质 → 共变残差合理

# 改模型
model_v2 <- paste(model_v1, '\nSOC ~~ TN')

# 重跑
fit2 <- sem(model_v2, data = df, estimator = "MLR", std.lv = TRUE)
fitMeasures(fit2, c("cfi","rmsea","srmr"))
# 假设: CFI = 0.95, RMSEA = 0.06 → 达标!
```

> ⚠️ **铁律**：每次只加 1 条路径，重跑后看效果。**别一次加 5 条**——你不知道哪条起的作用，且过度修改 = 数据驱动。

---

## 4.8.7 模型不收敛怎么办？

```
Warning: lavaan WARNING: the optimizer did not converge
```

**常见原因 + 对策**：

| 原因 | 对策 |
|------|------|
| 样本太小 | 至少 N ≥ 200，最好 N ≥ 500 |
| 共线性严重 | EDA 发现 r > 0.9 → 删一个 |
| 潜变量指标 < 3 | 加指标 |
| 起始值不好 | `optim.method = "BFGS"` 或手动给起始值 |
| 数据有极端异常 | 删掉或 winsorize |

```r
# 试不同优化器
fit <- sem(model, data = df, optim.method = "BFGS")
# 或
fit <- sem(model, data = df, optim.method = "GN")
```

---

## 4.8.8 出现"Heywood case"（负方差）怎么办？

```
Warning: lavaan WARNING: some estimated lv variances are negative
```

**直觉**：模型估出来某个潜变量方差是负的——不可能的物理现实。

**原因**：
- 样本太小
- 模型不可识别
- 极端共线

**对策**：

1. 给方差**加个下界**（约束 ≥ 0）：

```r
model <- '
  ...
  SH ~~ SH_var * SH
  SH_var > 0    # 约束
'
```

2. 减少潜变量数 / 加样本

---

## 4.8.9 模型比较 — 用 anova / AIC / BIC

修正过程中你可能跑了多个版本的模型。怎么比？

### 嵌套模型 (nested) — 用似然比检验

如果模型 A 是模型 B 的特殊情况（B 多了几个参数），用 `anova()`：

```r
anova(fit_v1, fit_v2)
```

输出：

```
Chi-Squared Difference Test
        Df    AIC    BIC   Chisq  Chisq diff  Df diff   Pr(>Chisq)
fit_v1  126  60234  60578  287.5
fit_v2  125  60201  60550  254.3   33.2       1         0.000 ***
```

**p < 0.05** → fit_v2 显著好于 fit_v1。

### 非嵌套模型 — 比 AIC / BIC

数值越小越好。

```r
AIC(fit_v1, fit_v2, fit_v3)
BIC(fit_v1, fit_v2, fit_v3)
```

---

## 4.8.10 模型修正的伦理底线

**论文必须报告**：

1. 你跑了多少版本
2. 哪些路径基于**理论**加的
3. 哪些基于**modindices** 加的
4. 最终模型的全部修正历史

**不能**：
- 偷偷只报最好那版
- 加路径不解释为什么
- 一次加 N 条路径

> 💡 审稿人最怕"看模型是怎么搞出来的"。**透明 + 理论支持** = 论文过审。

---

## 4.8.11 我们 Xu 案例的诊断

我们的 SEM (06 章跑出的) 已经全达标：

```
CFI = 0.964 ✅
TLI = 0.957 ✅
RMSEA = 0.045 ✅
SRMR = 0.044 ✅
```

不需要修正。但作为练习，看一下 modindices：

```r
fit_sem <- readRDS("fit_sem.rds")
mi <- modindices(fit_sem, sort = TRUE, maximum.number = 10)
print(mi)
```

如果出现 `SOC ~~ TN` 之类，因为模拟数据没设这个共相关，所以可能 mi 较小（< 10），不必加。

---

## 4.8.12 本章小结

- [ ] 知道 4 类常见问题及对策
- [ ] 会用 `modindices()`
- [ ] 会读残差矩阵
- [ ] 知道嵌套模型用 `anova()` 比，非嵌套用 AIC/BIC
- [ ] 知道修正的伦理底线

---

→ [09_step8_出图解读 →](./09_step8_出图解读.md)
