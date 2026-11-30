# STAT 527 · 第三轮模拟资料包

这一轮把 CV、BIC 和 EBIC 用在同一批模拟数据上，比较四种方法的目标预测风险和变量选择表现。继续沿用第二轮的 **24 个条件 × 200 次重复 × 4 种方法 × 3 种调参规则**，共 **57,600 条拟合记录**。正式种子为 **527002–527201**。

- [先看结论摘要](结论摘要.md)。包含四种方法的对照表和主要发现。
- [看完整结果与解释](模拟结果与结论.md)。包含配对比较、全零模型、过度选择及 B/C 的变化。

## 数据和结果在哪里

| 文件 | 内容 |
| --- | --- |
| [scenarios.csv](results/full/scenarios.csv) | 24 个条件。target 相关性 0.5/0.9，source 相关性 0/0.5/0.9，B/C，$h=0.8/1.6$ |
| [replicate_metrics.csv](results/full/replicate_metrics.csv) | 完整的 57,600 条正式拟合。每行有条件、重复、种子、方法、调参规则、指标和所选惩罚 |
| [paired_metrics.csv](results/full/paired_metrics.csv) | 正式拟合记录及相对基准的预测、选择收益 |
| [inclusion_frequency.csv](results/full/inclusion_frequency.csv) | 144,000 条变量、条件、方法、调参规则组合的入选次数和频率 |
| [method_summary.csv](results/full/method_summary.csv) / [scenario_summary.csv](results/full/scenario_summary.csv) | 四种方法的总表 / 逐条件总表 |
| [paired_tuning_average.csv](results/full/paired_tuning_average.csv) / [paired_tuning_by_scenario.csv](results/full/paired_tuning_by_scenario.csv) | 调参规则两两比较的平均配对差及 95% 区间 / 逐条件配对差及区间 |
| [paired_B_vs_C.csv](results/full/paired_B_vs_C.csv) | B−C 的配对比较 |
| [cv_bic_ebic.png](results/full/cv_bic_ebic.png) | 预测风险、F1、误选数和全零率对照图 |

正式检查点、首尾两个种子的校验结果和第二轮核验快照也随包保存。对应目录是 results/full、results/audit 和 reference。

### 如何读结果表

正式拟合的唯一键是 criterion、scenario、method、repetition。criterion 为 cv_mse、bic 或 ebic。method 为 target_only、pooled、trans_lasso 或 transfusion。以下是主要指标。

| 字段 | 含义 |
| --- | --- |
| risk | target 总体超额风险，越低越好 |
| test_mse / test_excess | 5,000 个独立 target 测试样本上，对带噪声响应 / 真实条件均值的 MSE |
| f1 / tp / fp / selected | 支持集 F1 / 找回的真变量数 / 误选数 / 模型入选变量总数 |
| lambda_factor / correction_factor | 第一阶段 / 目标修正阶段的惩罚倍率。单步法的修正倍率为空 |
| disagreement / both_improve | 相对同规则 target-only 基准，预测改善且 F1 下降 / 预测和 F1 同时改善 |
| disagreement_cv_baseline / both_improve_cv_baseline | 以 CV 调参的 target-only 作为共同基准时的对应指标 |
| null_model | 最终系数是否全零。汇总表里的均值为全零率 |

## 模拟与拟合流程

1. **生成数据。** 每次重复生成 500 个 source 样本、100 个 target 训练样本和 5,000 个独立 target 测试样本。每份矩阵有 500 列。Target 的前 10 个真实系数为 0.5。B 把四个 source 系数改动放到相关代理上，C 放在独立列上。B/C 和三种调参规则在同一次重复中共享基础随机数据。
2. **拟合和调参。** 检查 [惩罚网格](results/full/lambda_grid.csv)。CV 选目标五折验证 MSE 最小的惩罚。BIC 和 EBIC 用同一批完整训练拟合打分，比较目标训练 RSS 与最终模型的入选变量数。BIC 对应 $\gamma=0$，EBIC 对应 $\gamma=0.5$。这两种评分沿用第二轮以最终惩罚估计量计算 RSS 的做法。
3. **评价。** 计算目标总体超额风险、独立测试误差、支持集 F1 和误选数。分别与同规则的 target-only 基准和固定的 CV target-only 基准配对比较。整体配对区间先在每个重复内对条件平均，再用 200 次独立重复计算。
4. **核验。** 重跑的 38,400 条 CV 和 EBIC 拟合与第二轮的对应记录逐条核对，预测风险和 F1 均相同。 [运行日志](logs/full.log) · [归档核验](logs/full-audit.log) · [分析核验](logs/full-analyze.log)

## 按编号取原始模拟数据

资料包直接包含全部拟合和评价数据。高维训练矩阵、测试矩阵按种子复现。用 [export_inputs.R](export_inputs.R) 可单独重建任意一组，无需重跑模型。下面导出第 1 次重复、条件 10 的特征、响应、五折编号和真实系数。

~~~sh
Rscript --vanilla export_inputs.R 1 10
~~~

在 R 中读取默认保存的 RDS。

~~~r
d <- readRDS("results/generated/repetition-001_scenario-010.rds")
dim(d$X_target)
dim(d$X_source)
d$target_fold
~~~

这个示例已用导出的数据重新拟合，四种方法在三种调参规则下的 12 条记录都与已保存结果一致。

## 复跑命令

从资料包根目录运行。原始环境是 **R 4.6.1、glmnet 5.2**，并行进程数可按可用内存调整。在有对应 R 版本的 Windows 上，可以在 PowerShell 加载附带的包库。如果使用其它平台，使用该平台安装的 glmnet 5.2。

~~~powershell
$env:LC_ALL = 'English_United States.utf8'
$env:LANG = $env:LC_ALL
$env:R_LIBS = (Resolve-Path -LiteralPath '.\windows-r-library').Path
~~~

~~~sh
Rscript --vanilla run.R audit 2
Rscript --vanilla audit.R audit
Rscript --vanilla run.R full 4
Rscript --vanilla audit.R full
Rscript --vanilla analyze.R full
~~~

包内已经有首尾种子和正式检查点，运行脚本会核对并复用。想从头拟合时，把完整资料包复制到一个新位置，并在新副本中另外保存已有的 results 目录。脚本会创建新的结果目录。

代码入口为 [run.R](run.R)，生成和拟合逻辑见 [simulation.R](simulation.R)、[comparison.R](comparison.R)，输出核验和分析见 [audit.R](audit.R)、[analyze.R](analyze.R)。
