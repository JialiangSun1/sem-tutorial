# 第 6.2 节 — Bootstrap 中介效应深入

> 📖 **目标**：把 04.7 节学过的 bootstrap 讲透，包括各种 CI 类型、并行加速、报告规范。

---

## 6.2.1 为什么中介必须 bootstrap (回顾 + 深入)

中介效应 $ab$ 的分布**不是正态的**——它是两个正态变量的乘积，分布**右偏**。

经典 Sobel 法 假设 $ab$ 正态，标准误：
$$
SE(ab) \approx \sqrt{a^2 SE_b^2 + b^2 SE_a^2}
$$

**问题**：
1. 假设错了 → CI 不对称地包含真值的概率不到 95%
2. 小样本下尤其差

**Bootstrap 优势**：
1. 不假设分布
2. 自动得到非对称 CI（合适于 ab 的偏态）
3. 是 SEM 中介**金标准**（Preacher & Hayes 2008+）

---

## 6.2.2 5 种 bootstrap CI 类型

| 类型 | lavaan 关键字 | 何时用 |
|------|--------------|--------|
| Percentile (百分位) | `"perc"` | 简单；分布对称时 OK |
| **BCa** (Bias-Corrected Accelerated) | `"bca.simple"` | **推荐**：纠正偏度和加速 |
| Bias-Corrected (BC) | `"bc"` | 只纠正偏度 |
| Normal-theory | `"norm"` | 假设 bootstrap 分布正态 |
| Basic | `"basic"` | 经典 percentile 的镜像 |

**实际默认**：BCa。

```r
parameterEstimates(fit_boot, boot.ci.type = "bca.simple")
```

---

## 6.2.3 重抽次数选多少？

| Bootstrap 数 | 用途 | 计算时间 (估) |
|-------------|------|---------------|
| 200 | 探索性 | 1-3 分钟 |
| 1,000 | 论文标准 | 5-15 分钟 |
| 5,000 | 高精度发表 | 30 分钟-1 小时 |
| 10,000+ | 极端严谨 | 几小时 |

**经验法则**：**至少 1,000**。Nature 子刊建议 5,000+。

---

## 6.2.4 并行加速

Bootstrap 默认串行。1000 次大样本可能跑很久。**用并行**：

```r
library(future)
plan(multisession, workers = 4)   # 4 核并行

fit_boot <- sem(model, data = df,
                se = "bootstrap",
                bootstrap = 1000,
                parallel = "multicore",          # 启用并行
                ncpus = 4,                       # 多少核
                std.lv = TRUE)
```

通常 4 核能加速 3-3.5 倍。

---

## 6.2.5 何时不能用 bootstrap

1. **缺失数据 + FIML**：lavaan 的 bootstrap 不支持 FIML，需先 drop_na 或多重填补
2. **样本量太小** (< 50)：bootstrap 自身在小样本下偏
3. **categorical 变量 + WLSMV**：理论上行，但实操复杂

---

## 6.2.6 报告中介效应的标准格式

```markdown
The indirect effect of management on yield through soil health
was significant: β = 0.144, 95% bootstrap BCa confidence interval
[0.115, 0.176], based on 1,000 bootstrap replications.

The proportion mediated was 21% (i.e., 21% of the total effect
of management on yield was channeled through soil health).
```

**4 个必报**：
1. 估计值 (β)
2. 95% BCa CI（含上下限）
3. Bootstrap 次数
4. 中介比例 (PM)

---

## 6.2.7 进阶：Monte Carlo 法替代 bootstrap

如果 bootstrap 太慢，用 Monte Carlo 模拟：

```r
library(semTools)
monteCarloMed(
  expression = "a*b",
  param.values = list(a = 0.45, b = 0.32),
  param.cov = matrix(c(0.001, 0.0001, 0.0001, 0.0008), 2, 2),
  rep = 20000
)
```

更快，但需要事先有 a, b 的协方差矩阵。

---

→ [03_piecewiseSEM →](./03_piecewiseSEM.md)
