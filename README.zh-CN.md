# CT-SuStaIn 的 R 示例

[English](README.md) · [模拟访视数据](data/visits.csv) · [示例输出](example_output)

这个示例从 200 人、1,278 次不规则访视中估计每人的亚型、每次访视的阶段及各亚型在每个阶段的平均停留时间。所有受试者、时间和测量值都是模拟生成的，不含 ADNI 个体数据。使用标准 R 即可运行，已在 R 4.4.3 上测试。

![两个模拟亚型的拟合时间线](example_output/timelines.png)

## 运行

解压后进入含有 `run_example.R` 的目录。先拟合模型，再用真值核对。

```sh
Rscript --vanilla run_example.R
Rscript --vanilla validate_example.R
```

输出位于 `results/refit/`。在本次测试机器上，四组随机初值搜索约需 36 秒。重复运行会更新结果。只想查看结果时，可以用下面的命令读取已保存的示例模型，重新计算概率和时间表，结果写入 `results/quick/`。

```sh
Rscript --vanilla run_example.R --quick
Rscript --vanilla validate_example.R results/quick
```

使用 RStudio 时，将工作目录设为示例根目录，再执行以下代码。

```r
source("R/ct_sustain.R")
x <- read_visits("data/visits.csv")
fit <- fit_ct(x)  # 也可以用 fit <- readRDS("example_fit.rds")
out <- summarize_ct(x, fit)
out$subtypes
head(out$subjects)
subset(out$visits, subject_id == "SYN001", select = 1:9)
out$sojourn
```

## 如何读结果

| 输出 | 含义 |
| --- | --- |
| [subjects.csv](example_output/subjects.csv) | 每人一行。给出两种亚型的后验概率及最大后验概率对应的亚型。 |
| [visits.csv](example_output/visits.csv) | 每次访视一行。在所选亚型下给出最大后验阶段、该阶段概率、后验均值及阶段 0–9 的全部概率。marginal 开头的两列先按亚型概率加权再取众数或均值。 |
| [sojourn.csv](example_output/sojourn.csv) | 每个亚型的 9 个暂态各一行。rate_per_year 为年转移率，mean_years 为平均停留年数，expected_exits 为期望转出次数。次数很少时需谨慎解释。 |
| [subtypes.csv](example_output/subtypes.csv) | 亚型混合比例、分配人数、事件顺序、首末事件跨度。混合比例与硬分组人数占比可能不同。 |
| [initial_stage.csv](example_output/initial_stage.csv) | 第一次访视时的阶段概率分布，各亚型共享。 |
| [metrics.csv](example_output/metrics.csv)、[recovery.csv](example_output/recovery.csv) | 仅用于本例，分别汇总恢复指标、逐阶段比较估计与真值。 |

例如，SYN001 在首次访视时分到亚型 2，最可能处于阶段 1，但这一阶段的后验概率仅约 0.43，后验均值为 1.49。这里利用了该受试者前后所有访视的信息进行回顾性分期，不能当成前瞻预测。逐次取最大概率也不保证得到单调的联合最优路径。

### 事件和时间的定义

H、T、O 分别代表海马、颞叶皮层和其余皮层。数字 1、2、3 为标准化异常程度阈值。每个标志物按顺序跨越阈值。模型以 0 和 5 为轨迹端点，采用线性插值和独立单位方差高斯测量误差。亚型数固定为 2，估计时搜索各亚型的事件顺序和转移率，校准初始阶段分布，并进行带惩罚的最终拟合。

阶段编号等于已经发生的事件数。阶段 0 在第一个事件之前，受试者入组时可处于不同阶段。阶段 0–8 的平均停留时间等于相应转移率的倒数，阶段 9 为吸收态。**第 1 到第 9 个事件的跨度只累加阶段 1–8**，对应 R 中 `fit$rates[, 2:9]` 的逐元素倒数再按行求和。停留时间是亚型内的模型均值，不能解释为某名受试者的实际停留时间。图上两条线的起止事件不同，不能仅凭总跨度判断相同解剖区间内哪个亚型更快。

## 换用自己的数据

参照 [visits.csv](data/visits.csv) 准备五列。subject_id 是个体编号，time_years 是非负访视时间（年），同一人不能有重复时间。hippocampus、temporal、other_cortical 是方向一致的标准化 z 分数，越高表示越异常。三个值都须完整，不能直接传入原始体积。估计转移率需要纵向记录。本示例固定三个标志物和九个事件。

```sh
Rscript --vanilla run_example.R path/to/visits.csv results/my_fit
```

请指定新的输出目录。若已有模型，可用 `score_ct(read_visits("path/to/new_visits.csv"), fit)` 对采用相同标准化方式的新访视分期。请将个人数据放在仓库外，避免提交到 GitHub。

## 复核

- `Rscript --vanilla generate_data.R` 用种子 18632 重新生成并覆盖示例数据和真值。每人 5–8 次访视，间隔 3–18 个月。拟合种子为 41827，拟合过程不读取真值。
- `Rscript --vanilla tests/check.R` 检查后验概率、等速率转移、两次访视的直接求和结果、单次访视、重复时间及停留时间计算。
- 两个亚型的编号可以互换。验证脚本先按事件位置差异对齐标签，再计算恢复指标。本次样本内两个顺序均完整恢复，亚型准确率 99.5%，逐次访视的阶段准确率 48.8%，阶段平均绝对误差 0.60 个阶段。阶段 1–8 的平均停留时间估计平均绝对误差为 0.16 年。

本例用于演示点估计。上述结果来自一次符合模型假设的模拟，不代表临床准确率、外部验证结果或纯速度差异亚型的可识别性。示例不含亚型数选择、置信区间计算或原论文全套分析。
