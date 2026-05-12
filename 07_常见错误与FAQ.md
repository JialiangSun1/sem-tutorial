# 第 7 章 — 常见错误与 FAQ

> 📖 **目标**：把跑 SEM 时最容易遇到的 20 个问题和解法集中起来。

---

## 7.1 安装类

### Q1: 装 lavaan 报错 "compilation failed"

**Mac**：
```bash
xcode-select --install
```

**Windows**：装 Rtools https://cran.r-project.org/bin/windows/Rtools/

**Linux (Ubuntu)**：
```bash
sudo apt install build-essential libxml2-dev libssl-dev
```

---

### Q2: `library(lavaan)` 报 `there is no package called 'lavaan'`

没装。
```r
install.packages("lavaan")
```

---

## 7.2 模型构建类

### Q3: 模型不收敛 (`did not converge`)

可能原因：

1. 样本太小
2. 共线性严重
3. 潜变量指标 < 3
4. 起始值差

试：

```r
fit <- sem(model, data = df,
           optim.method = "BFGS",          # 换优化器
           start = "simple",                # 起始值
           control = list(iter.max = 1000))
```

---

### Q4: 警告 `some estimated lv variances are negative` (Heywood case)

**原因**：模型估出负方差，物理上不可能。

**对策**：
- 加样本（N ≥ 200）
- 减潜变量个数
- 给方差加非负约束：

```r
model <- '
  ...
  SH ~~ v_SH * SH
  v_SH > 0
'
```

---

### Q5: 警告 `model is not identified`

**原因**：参数太多，数据信息太少。

**对策**：
- 每个潜变量至少 3 指标
- 减自由参数（约束某些载荷相等）
- 检查 df 是否 ≥ 0

```r
parTable(fit)   # 看所有参数定义
```

---

### Q6: 怎么知道某个 latent 用几个指标合适？

- **3 个**：底线，模型刚识别
- **4-6 个**：最稳，推荐
- **\> 8 个**：可能太多，每个载荷会变小

---

## 7.3 拟合诊断类

### Q7: CFI = 0.91，刚好不达标，怎么办？

3 个步骤：

1. 看 `modindices()` 找最大 mi 的路径
2. 检查是否有理论依据加它（残差相关 / 跨载荷）
3. 加进去重跑

详见 04.8 节。

---

### Q8: RMSEA OK 但 SRMR 高？

说明模型整体拟合好，但**某对变量**协方差匹配差。

```r
resid(fit, type = "standardized")$cov
```

找出残差 > 2 的变量对，重新审视。

---

### Q9: 为什么 χ² 显著 (p < 0.001) 但 CFI > 0.95？

样本大时常见。**忽略 χ²，看 CFI/RMSEA**。

---

## 7.4 中介效应类

### Q10: 中介效应 ab 显著但 a 或 b 单独不显著，能报告中介吗？

**理论上**可以——按 Hayes (2018)，"间接效应显著"就是中介存在的证据。

**实际**：审稿人可能质疑。建议补 bootstrap CI 和敏感性分析。

---

### Q11: 我的中介比例 PM > 100%，怎么解释？

PM = ind / total > 100% 意味着**直接效应和间接效应符号相反**——competing mediation。

例：管理 → yield 直接负（如过度施肥伤土），但管理 → 土壤 → yield 间接正（养土壤），总效应可能很小但 PM 大。

报告时要**诚实说明**。

---

### Q12: bootstrap 跑得太慢，能怎么办？

- 用并行：`parallel = "multicore", ncpus = 4`
- 减次数：先 200 次试，OK 再跑 1000
- 用 Monte Carlo 替代（见 06.2）

---

## 7.5 标准化与解读

### Q13: 标准化系数 > 1，是不是错了？

**不是错**。标准化系数没有 [-1, 1] 上下界（不像相关系数）。但 > 1 提示：

- 共线性严重
- 抑制效应 (suppressor effect)
- 模型设定有问题

仔细检查。

---

### Q14: 用 `scale()` 标准化数据后跑 SEM，和直接 `summary(fit, standardized=TRUE)` 输出一样吗？

**几乎一样**，但有细微差别：
- 提前 scale：所有变量 mean=0, sd=1
- `summary(standardized=TRUE)`：基于模型隐含的尺度

实操**推荐让 lavaan 自己处理**（不 scale 原数据），结果更稳定。

---

### Q15: lavaan 输出有 `Std.lv` 和 `Std.all`，看哪个？

| 列 | 含义 |
|---|---|
| `Estimate` | 非标准化 |
| `Std.lv` | 只标准化潜变量 |
| **`Std.all`** | **所有变量都标准化（论文报这个）** |

---

## 7.6 数据类

### Q16: 我的数据有分类变量（如 0/1），怎么办？

3 种处理：

1. **作 dummy 用**（简单）：和连续变量一样放进模型，但慎用
2. **WLSMV 估计**（标准）：
```r
fit <- sem(model, data = df,
           ordered = c("var1","var2"),       # 指明哪些是序数
           estimator = "WLSMV")
```
3. **二元变量做潜变量很麻烦**——尽量当连续解释变量

---

### Q17: 数据高度偏，要 log 变换吗？

如果**偏度绝对值 > 1**：
- 右偏 (long right tail)：`log(x + 1)` 或 `sqrt(x)`
- 左偏：`x^2` 或 `exp(x)`

变换后 SEM 假设（多元正态）更接近满足。

---

### Q18: 样本量到底要多少？

经验法则：

- N ≥ 200 是底线
- N ≥ 10 × 待估参数数（如 30 个参数 → ≥ 300）
- N ≥ 500 比较稳
- 越复杂的模型需要越大 N

---

## 7.7 出图类

### Q19: semPaths 出的图丑/标签重叠，怎么办？

```r
# 试不同布局
semPaths(fit, layout = "tree")        # 树
semPaths(fit, layout = "tree2")        # 改良树
semPaths(fit, layout = "circle")       # 环
semPaths(fit, layout = "spring")       # 弹簧

# 调字号
semPaths(fit, edge.label.cex = 0.8,
              sizeMan = 5, sizeLat = 10)

# 用 lavaanPlot (基于 graphviz, 更美)
library(lavaanPlot)
lavaanPlot(model = fit, coefs = TRUE, stand = TRUE)
```

---

## 7.8 论文写作

### Q20: 论文 SEM 部分必报告哪些？

至少包括：

- [ ] 样本量 N
- [ ] 估计方法 (ML / MLR)
- [ ] 缺失处理 (FIML / MI)
- [ ] 拟合指标：χ²/df, CFI, TLI, RMSEA (含 90% CI), SRMR
- [ ] 路径系数（标准化），p 值
- [ ] 间接效应 + bootstrap CI（次数 + CI 类型）
- [ ] R²
- [ ] 软件和包版本

---

## 7.9 模型修正类

### Q21: modindices 建议加 30 条路径，全加还是不加？

**别全加**。

原则：
1. 一次只加一条
2. 必须有理论依据
3. 加完看效果（拟合改善多少？）
4. 论文里**透明报告**所有修改

---

## 7.10 进阶资源

### Q22: 推荐书

1. **Kline, R.B. (2023)** *Principles and Practice of Structural Equation Modeling, 5th ed.* — SEM 圣经
2. **Beaujean, A.A. (2014)** *Latent Variable Modeling Using R* — R 实操经典
3. **Hayes, A.F. (2018)** *Introduction to Mediation, Moderation, and Conditional Process Analysis* — 中介详解
4. **Grace, J.B. (2006)** *Structural Equation Modeling and Natural Systems* — 生态/农业 SEM

### Q23: 推荐网站

- lavaan 官方教程：https://lavaan.ugent.be/tutorial/
- Centerstats SEM 课程（免费）：https://centerstat.org/
- David Kenny 中介论文集：http://davidakenny.net/cm/mediate.htm

---

## 7.11 教程结束 🎉

如果你跑通了 04.10 节的完整代码 + 看完进阶 + FAQ，你已经掌握：

- ✅ SEM 理论核心
- ✅ R + lavaan 实操
- ✅ 8 步建模流程
- ✅ 中介 + bootstrap
- ✅ 多组、缺失、嵌套数据处理
- ✅ Nature 级出图

**祝你顺利发顶刊！** 🚀

---

← [README](./README.md)
