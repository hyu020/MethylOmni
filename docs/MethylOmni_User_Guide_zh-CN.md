# MethylOmni 用户指南

版本：0.4.0  
日期：2026年10月7日

MethylOmni 用于从 DNA 甲基化 beta 矩阵计算甲基化时钟及年龄加速度。软件提供统一的输入格式，并随预测结果返回探针覆盖、缺失处理、样本适用性及模型版本信息。模型系数和参考矩阵由配套的 MethylOmniData 提供。

本指南介绍安装、数据准备、GlobalClock、其他时钟、年龄加速度和结果导出。文末列出当前71个模型。

## 1. 安装与加载

需要 R 4.2.0 或更高版本。先安装数据包，再安装计算包：

```r
install.packages("remotes")
remotes::install_github("hyu020/MethylOmniData", ref = "v0.4.0")
remotes::install_github("hyu020/MethylOmni", ref = "v0.4.1")
library(MethylOmni)
```

省略 `ref` 可安装仓库默认分支的当前版本。访问私有仓库需要拥有相应权限的 GitHub 账号。建议在同一次分析中使用配套版本，并保留版本信息。

```r
packageVersion("MethylOmni")
packageVersion("MethylOmniData")
```

GlobalClock 的预测计算全部在 R 中完成。Haftorn 五位点模型需要可选的 `mgcv`；GP-age 模型需要可选的 `reticulate` 和 Python `GPy`。这些组件缺失时，相应模型会返回状态说明，其他模型仍可使用。

## 2. 准备输入数据

### 2.1 甲基化矩阵

`betaM` 的每一行对应一个 CpG 探针，每一列对应一个样本。行名必须是唯一的探针标识，列名必须是唯一的样本标识；有效 beta 值在0至1之间，缺失值可记为 `NA`。

软件不直接读取 IDAT。应先完成适合研究设计的芯片预处理，再将 beta 矩阵传入软件。M值不适用于本接口。探针顺序可以变化，软件按名称匹配位点；矩阵方向仍须保持“探针 × 样本”。EPIC v2 中的重复设计探针应在上游处理为与模型一致的基础 CpG 标识。

```r
betaM <- readRDS("beta_matrix.rds")
dim(betaM)
head(rownames(betaM))
head(colnames(betaM))
audit_input(betaM, platform = "EPICv2")
```

如果数据保存在 RData 文件中，可先 `load("dataset.rda")`，再将其中的 beta 矩阵对象赋给 `betaM`。

### 2.2 实际年龄与样本对应

实际年龄以年为单位。年龄向量每个元素的名称必须对应矩阵列名。样本表可以先按矩阵的样本顺序排列：

```r
pheno <- read.csv("sample_annotation.csv", stringsAsFactors = FALSE)
idx <- match(colnames(betaM), pheno$sample_id)
if (anyNA(idx)) stop("样本表中缺少矩阵里的样本。")
age <- setNames(pheno$age_years[idx], colnames(betaM))
```

也可使用带名称的年龄向量，并在计算时指定 `reorder_covariates = TRUE`。没有名称的向量按当前位置匹配，容易发生错配，宜优先使用样本标识。

GlobalClock 预测年龄不需要实际年龄、性别或种族标签；年龄加速度需要实际年龄。某个样本的年龄未知时，其甲基化年龄仍可计算，年龄加速度则返回相应状态。年龄区间或“110岁以上”等记录不应未经说明改成确切年龄。

### 2.3 组织、平台及其他协变量

`tissue` 和 `platform` 描述实际样本及芯片，例如 `"whole blood"`、`"450K"`、`"EPICv1"` 或 `"EPICv2"`。`"EPIC"` 是 EPIC v1 的别名。接受的名称可由下列函数查询：

```r
compatibility_vocabularies()
```

胎龄时钟使用 `gestAge`，单位为周。依赖性别的模型使用 `sexVec`，值为 `"Male"`、`"Female"` 或 `NA`。组织和平台信息用于说明结果的适用条件，不参与 GlobalClock 的年龄公式。

## 3. GlobalClock 年龄预测

GlobalClock 提供两种模型：

| 模型标识 | 位点数 | 训练年龄范围，年 | 特点 |
|---|---:|---:|---|
| `GlobalClock160` | 160 | 18–101 | 完整模型 |
| `GlobalClock12` | 12 | 18.09–101 | 使用独立系数的稀疏模型 |

两者共享五个位点，联合需要167个不同的 CpG。输入使用原始 beta 尺度，输出以年为单位。GC12不是从GC160中截取十二个系数后得到的分数，使用时应按模型标识分别调用。

### 3.1 计算一个模型

```r
one <- compute_clock(
  betaM, "GlobalClock160", chronAge = age,
  tissue = "whole blood", platform = "EPICv2"
)
one$score
one$eaa
one$qc
```

`compute_clock()` 返回一个列表。`score` 是带样本名称的年龄向量，`eaa` 是年龄加速度表，`qc` 是样本质量信息。

### 3.2 同时计算两个模型

```r
global <- compute_clocks(
  betaM, clockNames = c("GlobalClock160", "GlobalClock12"),
  chronAge = age, tissue = "whole blood", platform = "EPICv2"
)
global@scores
global@eaa[, c("sample_id", "clock_id", "DeltaAge", "ResidualEAA")]
```

`compute_clocks()` 返回 `MethylOmniResult` 对象，其内容通过 `@` 访问。每个模型的年龄和年龄加速度分别保存，不会相互替代。

### 3.3 查看所需探针

```r
coverage_report(betaM, "GlobalClock160")
weights <- load_clock_weights("GlobalClock160")
head(weights)
```

系数表含 `probe`、`coefficient` 和 `training_median`。截距单独保存为 `(Intercept)` 行。原始 beta 值可以直接用于模型，无须再标准化或转换年龄尺度。

## 4. GlobalClock 缺失位点处理

### 4.1 完整位点评分

默认 `missing_policy = "strict"`。每个样本必须具备该模型全部位点的有效 beta 值。一个样本缺值只影响该样本与相应模型；另一个模型若探针完整，仍可返回预测。

### 4.2 固定训练中位数补值

需要补值时，显式指定：

```r
global_imputed <- compute_clocks(
  betaM, c("GlobalClock160", "GlobalClock12"),
  chronAge = age, tissue = "whole blood", platform = "EPICv2",
  missing_policy = "training_median"
)
global_imputed@qc
```

只有同时满足以下两项条件，才用相应位点的训练中位数补值：

- 已观察位点占所需位点的比例至少为80%；
- 已观察位点占全部绝对系数权重的比例至少为90%。

权重覆盖按 `sum(abs(w_observed)) / sum(abs(w_all))` 计算。因此缺少一个高权重位点，也可能使结果无法计算；不能只看缺失位点数量。GC12缺少两个位点时，位点覆盖为10/12，还必须满足权重条件。

训练中位数随模型提供，不由本次样本估计。单独计算某个样本或将其与其他样本一起计算，所得年龄一致。补值数、补值方式及评分状态均保存在结果中。

`dwr` 和 `row_mean` 不适用于这两个 GlobalClock 模型。选择不支持的组合会返回 `NOT_COMPUTABLE_UNSUPPORTED_MISSING_POLICY`。对其他时钟使用这些选项时，仍按相应模型已有规则处理。

## 5. 甲基化年龄加速度

年龄加速度需要先明确计算定义。默认自动返回两个不同的指标：

| 指标 | 定义 | 正值的含义 |
|---|---|---|
| `DeltaAge` | 甲基化年龄减实际年龄 | 预测年龄高于实际年龄 |
| `ResidualEAA` | 甲基化年龄对实际年龄回归的残差 | 预测年龄高于该队列同龄者的拟合期望 |

二者单位都是年，但含义不同。DeltaAge保留模型的校准差异；ResidualEAA按当前队列的年龄关系调整。年龄加速度的数值正确，并不单独证明它能够预测疾病或死亡。

### 5.1 自动计算与单独调用

向 `compute_clock()` 或 `compute_clocks()` 提供 `chronAge` 后，年龄模型会自动产生相应结果。也可使用已有年龄向量单独计算：

```r
eaa <- compute_eaa(
  one$score, age, clock_id = "GlobalClock160",
  method = c("DeltaAge", "ResidualEAA")
)
```

单样本可以计算DeltaAge。ResidualEAA至少需要三个完整的年龄—预测对，而且实际年龄必须有变化。部分年龄缺失只影响相应行，其他有效样本仍参与拟合。

### 5.2 队列参照与分块计算

ResidualEAA的参照是传入的分析队列。软件不会默认按种族或处理组分别拟合。如果按组分别拟合，每组残差都会被中心化，可能消去需要研究的组间差异。

不同队列分别拟合的残差均值不能直接当作队列间绝对年龄加速差异。跨队列研究应预先说明参照、纳入样本及后续统计模型。

分块计算时，软件先合并所有样本的预测，再对每个时钟拟合一次残差；改变 `batch_size` 不改变队列参照。

### 5.3 细胞组成调整：IEAA

IEAA是在实际年龄和指定细胞组成调整后的残差。细胞矩阵每行对应一个样本，每列对应一个细胞类型，行名与年龄向量的样本名称一致：

```r
ieaa <- compute_eaa(
  one$score, age, cellCounts = cell_counts,
  method = "IEAA", clock_id = "GlobalClock160"
)
```

细胞组成可来自实测计数或适当的甲基化反卷积。若全部比例之和为1，应省略一个细胞类型作为参照，避免完全共线性。有效样本数应足以估计实际年龄与细胞协变量。

```r
cell_result <- deconvolve_cells(betaM, reference_id = "adult_blood_epidish")
cell_counts <- cell_result$proportions[, selected_cell_types, drop = FALSE]
```

`selected_cell_types` 由研究者按细胞参考和分析设计选定。反卷积通常需要独立参考位点；仅有GlobalClock的167个位点不一定足以估计细胞组成。这里得到的是GlobalClock的细胞调整残差，其生物学用途需要结合具体研究判断。

### 5.4 外在年龄加速度：EEAA

EEAA需要一个事先明确定义的外在年龄指数 `extrinsicAge`。软件不会从GlobalClock年龄和任意细胞比例自动创造这个指数。提供外在年龄指数后，`compute_eaa()` 计算其对实际年龄的回归残差；应同时记录该指数的公式与来源。

### 5.5 计算状态

数值列配有相应的状态列，例如 `DeltaAge_status`、`ResidualEAA_status`、`IEAA_status` 和 `EEAA_status`。实际年龄缺失、有效样本不足或缺少细胞输入，都会返回具体说明。

自动产生的年龄加速度还包含 `scoring_status`、`rescue_method` 和 `n_imputed`，用于区分完整位点预测与补值预测。基于补值年龄的加速度，保留相同的缺失处理信息。

## 6. 其他时钟与全目录计算

```r
clock_catalog()
clock_info("Hannum2013")
backend_status()
```

选择模型时，应考虑预测目标、样本组织、年龄范围、芯片覆盖及输出单位。软件实现的一致性检查和模型的生物学适用性是两件事，不能由“能够计算”推断所有场景均已验证。

同时计算经典时钟和GlobalClock时，完整位点评分是直接的共同选项：

```r
selected <- compute_clocks(
  betaM, c("Horvath2013", "Hannum2013", "GlobalClock160", "GlobalClock12"),
  chronAge = age, tissue = "whole blood", platform = "EPICv2",
  missing_policy = "strict"
)
```

完整甲基化矩阵可用于全目录计算：

```r
all_clocks <- compute_clocks(
  betaM, "all", chronAge = age, sexVec = sexVec,
  tissue = "whole blood", platform = "EPICv2",
  missing_policy = "strict", batch_size = 100
)
```

`"all"` 选择全部登记模型，不表示每个模型在当前输入上都能给出有效数值。只包含GlobalClock位点的矩阵通常不足以计算其他时钟。

`epiMarker()` 提供相同的计算入口，并可按 `minCoverage` 移除结构性探针覆盖不足的模型。过滤后的质量信息和年龄加速度与保留的模型一致。

## 7. 胎龄加速度与反卷积

胎龄时钟使用周而非年：

```r
gaa <- compute_gaa(
  clockAge = c(S1 = 38.2, S2 = 39.1),
  gestAge = c(S1 = 38, S2 = 40)
)
```

GAA为甲基化胎龄减实际胎龄；ResidualGAA为相应的队列回归残差。不要将胎龄、端粒长度、衰老速率或其他模型分数直接减去以年为单位的实际年龄。

`deconvolve_cells()` 支持配套参考或研究者提供的“CpG × 细胞类型”参考矩阵。使用前应确认参考与样本组织相符，并查看返回的覆盖、拟合状态和比例结果。

## 8. 外部参考补值

对需要外部参考的时钟，可使用 `reference_impute_beta()`。参考应有明确来源，避免待测样本参与其自身的参考估计。

```r
reference <- readRDS("probe_reference.rds")
filled <- reference_impute_beta(
  betaM, reference, clockNames = "Horvath2013",
  reference_id = "independent_reference",
  reference_sample_ids = reference_sample_ids
)
filled$filled_values
```

函数返回补值后的矩阵及逐位点记录。GlobalClock通常应选择自身的 `training_median`，以保持模型原有的替代值定义；外部参考补值与该方法不同。

## 9. 查看和导出结果

| 组件 | 主要内容 |
|---|---|
| `scores` | 样本标识和各模型的预测值 |
| `qc` | 探针覆盖、绝对权重覆盖、缺失数、补值数、计算状态 |
| `eaa` | 年龄加速度及相应计算状态 |
| `compatibility` | 组织、平台、年龄范围、解释提示 |
| `provenance` | 模型和资源标识、版本信息 |

兼容性指数综合输入覆盖和模型背景，是规则分数，不是生物学有效性的概率。`RED`表示计算失败或必要输入不足；`YELLOW`表示补值或适用背景存在差异；`UNVERIFIED`表示背景信息或实现证据尚不完整；`GREEN`表示已知条件与规则一致。

```r
write.csv(global@scores, "GlobalClock_age.csv", row.names = FALSE)
write.csv(global@eaa, "GlobalClock_acceleration.csv", row.names = FALSE)
write.csv(global@qc, "GlobalClock_quality.csv", row.names = FALSE)
write.csv(global@compatibility, "GlobalClock_context.csv", row.names = FALSE)
saveRDS(global, "GlobalClock_results.rds")
```

需要便于后续追溯时，可同时保留样本纳入说明、所用输入与包版本。质量记录应与相应数值一起保存。

## 10. 常见问题

**GlobalClock预测年龄为什么没有结果？**  
先检查 `qc$status`，再检查所需探针和样本覆盖。默认strict要求全部位点有效。符合条件的缺失样本可以明确改用training_median。

**有甲基化年龄，为什么没有ResidualEAA？**  
检查实际年龄是否缺失、有效样本是否少于三个、年龄是否相同。单样本可保留DeltaAge，不能据此拟合队列残差。

**为什么IEAA或EEAA是NA？**  
IEAA需要有效细胞组成及可拟合的样本量；EEAA需要已定义的外在年龄指数。状态列说明了缺少哪一项条件。

**为什么使用`$`读取全时钟结果时报错？**  
`compute_clocks()` 返回的对象使用 `@`，例如 `fit@scores`；单时钟列表使用 `$`，例如 `one$score`。

**GlobalClock是否需要按种族输入校正项？**  
预测公式不使用种族标签。跨人群开发也不意味着所有族群、组织和场景均已取得相同程度的验证，应结合研究对象和已有证据解释。

**预测年龄出现较大偏差，是否应直接截断？**  
软件保留原模型数值。先检查输入尺度、探针匹配、预处理、样本组织和年龄范围，再决定分析方法；截断会改变模型输出及后续加速度。

## 11. 模型目录

以下标识可直接用于 `compute_clock()` 或 `compute_clocks()`。更详细的组织、年龄和平台信息可由 `clock_catalog()` 查询，或查看同目录的 `clock_catalog.csv`。

| 模型标识 | 预测目标 | 输出单位 |
|---|---|---|
| `Horvath2013` | Horvath pan-tissue | 年 |
| `Hannum2013` | Hannum blood | 年 |
| `PhenoAge2018` | DNAm PhenoAge | 年 |
| `SkinBlood2018` | Skin and blood | 年 |
| `PedBE2019` | PedBE | 年 |
| `Wu2019` | Wu pediatric | 年 |
| `DNAmTL2019` | DNAmTL | 模型定义的长度单位 |
| `Zhang_BLUP2019` | Zhang BLUP | 年 |
| `Zhang_EN2019` | Zhang elastic net | 年 |
| `Knight2016` | Knight gestational age | 周 |
| `Bohlin_US2016` | Bohlin gestational age | 周 |
| `Mayne2017` | Mayne placental gestational age | 周 |
| `Haftorn_EPIC_GA2021` | Haftorn EPIC gestational age | 周 |
| `Lee_RPC2019` | Lee robust placental clock | 周 |
| `Lee_CPC2019` | Lee control placental clock | 周 |
| `Lee_rRPC2019` | Lee refined RPC | 周 |
| `GrimAgeV1` | DNAm GrimAge version 1 | 年 |
| `GrimAgeV2` | DNAm GrimAge version 2 | 年 |
| `DunedinPACE` | DunedinPACE | 速率 |
| `PCHorvath1` | PC Horvath 1 | 年 |
| `PCHorvath2` | PC Horvath 2 | 年 |
| `PCHannum` | PC Hannum | 年 |
| `PCPhenoAge` | PC PhenoAge | 年 |
| `PCDNAmTL` | PC DNAmTL | 模型定义的长度单位 |
| `PCGrimAge` | PC GrimAge | 年 |
| `EpiTOC1` | Epigenetic timer of cancer 1 | 模型定义的分数 |
| `EpiTOC2` | Epigenetic timer of cancer 2 | 模型定义的分数 |
| `AltumAge` | AltumAge deep neural clock | 年 |
| `Lin2016` | Lin age clock | 年 |
| `VidalBralo2016` | Vidal-Bralo simplified age | 年 |
| `Weidner2014` | Weidner three-CpG age | 年 |
| `Garagnani2012` | Garagnani ELOVL2 marker | 年 |
| `IntrinClock2024` | Immune-composition-resistant IntrinClock | 年 |
| `ICClock2025` | Intrinsic Capacity clock | 分数 |
| `ABEC2020` | Adult Blood EPIC Clock | 年 |
| `eABEC2020` | Extended ABEC | 年 |
| `cABEC2020` | Common-platform ABEC | 年 |
| `PipekElasticNet2023` | Pipek elastic-net clock | 年 |
| `PipekFilteredH2023` | Pipek filtered Horvath | 年 |
| `PipekRetrainedH2023` | Pipek retrained Horvath | 年 |
| `RepliTali2022` | RepliTali mitotic score | 模型定义的分数 |
| `Zhang10Mortality2017` | Zhang 10-CpG mortality score | 风险分数 |
| `CausalAge2024` | CausalAge | 年 |
| `DamAge2024` | DamAge | 年 |
| `AdaptAge2024` | AdaptAge | 年 |
| `ENCen40_2023` | Centenarian EN40 | 年 |
| `ENCen100_2023` | Centenarian EN100 | 年 |
| `RetroAgeV1_2024` | RetroAge version 1 | 年 |
| `RetroAgeV2_2024` | RetroAge version 2 | 年 |
| `EpiTOC3` | EpiTOC3 | 模型定义的分数 |
| `StemTOC2024` | StemTOC | 模型定义的分数 |
| `StemTOCvitro2024` | StemTOC in vitro | 模型定义的分数 |
| `HypoClock2020` | HypoClock | 模型定义的分数 |
| `EpiCMIT_Hyper2020` | EpiCMIT hypermethylation | 模型定义的分数 |
| `EpiCMIT_Hypo2020` | EpiCMIT hypomethylation | 模型定义的分数 |
| `CorticalClock2020` | Cortical DNAm clock | 年 |
| `Bernabeu_cAge2023` | Bernabeu chronological age | 年 |
| `Bocklandt2011` | Bocklandt age marker | 年 |
| `DunedinPoAm38` | DunedinPoAm 38-CpG pace of aging | 速率 |
| `StocH2024` | StocH chronological age | 年 |
| `StocP2024` | StocP chronological age | 年 |
| `StocZ2024` | StocZ mortality score | 风险分数 |
| `MiAge2018` | MiAge mitotic age | 模型定义的分数 |
| `DNAmFitAge2023` | DNAmFitAge | 年 |
| `HUVEC_GA2023` | HUVEC gestational-age clock | 周 |
| `Haftorn_stability5_2023` | Haftorn stable five-CpG gestational-age clock | 周 |
| `GPAge10` | GP-age 10-CpG | 年 |
| `GPAge30` | GP-age 30-CpG | 年 |
| `GPAge71` | GP-age 71-CpG | 年 |
| `GlobalClock160` | GlobalClock 160-CpG age | 年 |
| `GlobalClock12` | GlobalClock 12-CpG age | 年 |

## 12. 函数索引与引用

| 函数 | 用途 |
|---|---|
| `audit_input()` | 检查输入矩阵与平台背景 |
| `clock_catalog()` / `clock_info()` | 查看全部模型或单个模型 |
| `backend_status()` | 查看可选软件组件 |
| `load_clock_weights()` / `coverage_report()` | 读取系数及所需探针覆盖 |
| `compute_clock()` / `compute_clocks()` | 计算单个或多个时钟 |
| `epiMarker()` | 计算并按结构性探针覆盖筛选模型 |
| `compute_eaa()` / `compute_gaa()` | 计算年龄或胎龄加速度 |
| `deconvolve_cells()` | 估计细胞组成 |
| `reference_impute_beta()` | 使用指定参考处理缺失beta值 |
| `compatibility_index()` / `compatibility_vocabularies()` | 查看样本背景与模型的一致性 |

函数的完整参数及返回值见R帮助页面：

```r
help("GlobalClock", package = "MethylOmni")
help("compute_eaa", package = "MethylOmni")
citation("MethylOmni")
```

使用结果时，应注明包版本，并引用所用模型的原始来源。MethylOmni代码使用MIT许可证；MethylOmniData及各资源的来源和许可信息见其资源清单。

## EVG 导出接口（0.4.1）

具名暴露、家系向量和带样本行名的协变量按 beta 矩阵样本 ID 对齐；无名输入按位置匹配。
mode="scores" 支持线性及非线性时钟的实际得分，mode="linear" 仅接受线性时钟，
mode="both" 同时导出实际得分和可用的线性权重。缺失的必需探针保留为 NA 列，
并保留原权重、缺失掩码、截距和输出转换说明。实际时钟输出不一定等于 B %*% W 加截距。
请使用新的输出目录；Python 端可用 EVG 1.0.1 的 read_methylomni_bundle() 读取并核对 ID。
