---
name: bio-replicate-errorbar-figure
description: Turn a raw biology measurement table plus its experimental design into a submission-ready statistics figure (figure.svg + 600 dpi figure.png), an English caption (caption.txt) and a machine-readable result.json. Aggregates technical replicates into independent samples first, honours paired designs by keeping only complete sets, applies the linear or log10 rule the design asks for, computes mean / SD / SEM / 95% CI with the right n, and re-reads its own SVG to prove every stated mean, error bar and sample count matches the plotted dots. Use for "样本计数与误差线" style tasks where raw.csv and design.json are given and an SVG/PNG/TXT/JSON set has to be produced.
---

# 生物实验样本计数与误差线作图

输入是**原始测量表 + 实验设计**，输出是一套可直接交付的四件产物：矢量图、600 dpi 位图、英文图注、机器可读结果。

本 Skill 只做一件事：把「技术重复 → 独立样本 → 组内统计 → 图 → 图注」这条链走对，并让每一步的数字都能被机械核对。它**不做**显著性检验、不推断生物学结论、不改动设计给定的分组与配对关系、不做多重比较、不做离群点剔除。

三句话记住口径：

1. **n 是独立样本数，不是测量行数。** 同一独立样本的技术重复先聚合，之后才计入 n。
2. **计算尺度由 design.json 决定。** 线性口径全程用原始值；对数口径先在 log10 上聚合与统计，再换回原单位显示。
3. **图注里的每个数字都必须能从图里读出来。** 写完后回读 SVG 的 `data-*` 重算，不一致就写进 `uncertainty`，不粉饰。

---

## 0. 案例契约与输入定位（每次运行先做这一步）

平台的案例挂在 `/input`，契约是 `/input/case.json`。**先看，再跑**：

```bash
ls -la /input; cat /input/case.json 2>/dev/null
```

| 规则 | 具体要求 |
|---|---|
| `case_id` | 从 `/input/case.json` **逐字复制**：不 strip、不改大小写、不重排、不自己编号。脚本把来源写进 `result.json.sources.case_id_source`；契约缺失时回落到 design.json 或目录名，并在 `uncertainty` 里写明「非权威」。 |
| 文件名 | 以 `ls /input` 的实际结果为准。题面写的 `raw.csv` / `design.json` 可能被改名成别的名字。 |
| 路径不存在时 | 直接跑脚本即可：给定路径读不到时，脚本会在输入目录按**内容**定位——design 看统计键（`scale`/`error_bar`/`paired`/`columns`/`groups`…），表格看前三行是否每行都有分隔符；同目录的 design 与表格优先成对，避免跨目录错配。实际采用的两个路径写进 `result.json.sources`，候选与打分写进 `notes`。 |
| `output_contract` | 案例契约里若给了 `output_contract`，脚本用它映射产物名（`result.json.contract_source: "declared"`）；没给才用默认名（`"fallback"`）。 |
| 镜像 | `result.json` 同时写到 `/app/output/result.json` 与 `/app/outputs/result.json`（后者仅在输出目录是 `/app/output` 时创建），两种收集约定不会互相矛盾。 |
| 输出目录卫生 | 交付前 `/app/output` 里只应有本题要求的产物。`example-run*`、`selftest*`、`portability*`、`edge-test*` 这类目录要删掉——评测方会把它们当成自造案例。 |
| 位图引擎 | 优先用真实 SVG 转换器（`rsvg-convert` → `inkscape` → `resvg` → `chromium` → `magick`/`convert`），只有全部不可用时才用包内 `png_export.py` 光栅器；引擎名、期望像素尺寸写进 `result.json.evidence.bitmap_engine` / `bitmap_expected_px`，外部转换器产出的位图若像素数不等于 `width_mm/25.4*dpi` 就丢弃重来。 |

---

## 1. 运行时位置与调用

平台把本 Skill 装到 `/skills/weekly-skill`，工作目录 `/app/work`，产物目录 `/app/output`。

```bash
python3 /skills/weekly-skill/scripts/make_plot.py \
        <raw.csv> <design.json> /app/output
```

| 位置 | 含义 |
|---|---|
| `<raw.csv>` | 案例给的原始测量表，逐行一次技术测量 |
| `<design.json>` | 案例给的实验设计：分组、独立个体标识、技术重复标识、配对关系、误差线类型、线性/对数口径、版面要求 |
| `<app/output>` | 产物目录；脚本自己创建，不需要先建 |

退出码与 stdout：

- `0` = 四件产物已写出；stdout 首行 `STATUS ok|partial case=<id> groups=<k> reps=<r> scale=<...> err=<...> paired=<...>`，随后每组一行 `name n=… mean=… ci=[…, …]`，末行 `svg dots=… max_rel_diff=… caption_ok=… png=…`。
- `2` = 输入不可用（CSV 读不到、design.json 不是合法 JSON、找不到数值列/分组列）。此时输出目录里仍会写一份 `status: "failed"` 的 `result.json`，带 `error` 与 `hints`。

产物落位：`/app/output/figure.svg`、`/app/output/figure.png`、`/app/output/caption.txt`、`/app/output/result.json`。平台若要 `result.json` 在别处，只改输出目录参数，不要拷贝重写。

平台预算 64 次模型请求 / 900 秒 / 16384 tokens。本脚本单案例典型耗时 < 2 秒（600 dpi 光栅化含在内），整条链路无网络、无第三方库、无随机、不读时钟。

**位图不阻断交付**（沙箱里转换器可能不存在、可能挂死）：`figure.svg` 与 `result.json` 在导位图**之前**已落盘，随后位图阶段有硬预算——总 60 秒、单个转换器最长 15 秒，超时即跳到下一个，全失败则用包内光栅器；若仍失败只把 `status` 降为 `partial` 并写进 `uncertainty`，四件产物里除 `figure.png` 外照样齐全。

---

## 2. 输入契约

### 2.1 `raw.csv`

| 要求 | 说明 |
|---|---|
| 有表头 | 第一行是列名；若首行几乎全是数字，自动判定为无表头并生成 `col1..colN` |
| 分隔符 | 自动嗅探 `,` `;` `\t` `|`；UTF-8 含 BOM 亦可 |
| 一行 = 一次测量 | 同一独立样本的多次技术测量写成多行，用「个体标识 + 重复序号」区分 |
| 数值列 | 允许 `12.5`、`1.2e3`、`<0.01`（按 0.01 记录并在 notes 标注删失）、`1,5`（逗号小数） |
| 缺失 | `NA`/`NaN`/`null`/`-`/空串 视为缺失，该行不参与聚合 |

### 2.2 `design.json`

脚本**不假设固定 schema**，而是按键名归一化（去非字母数字、转小写）后按别名匹配，并允许显式 `columns` 映射与命令行覆盖。解析优先级从高到低：命令行参数 → `columns` 显式映射 → 别名精确命中 → 别名子串命中 → 数据形态兜底（见 2.3）。每个角色的最终来源写进 `result.json.sources.column_sources`。

| 语义 | 可接受的键名（归一化后） | 类型 | 必需 | 缺失时行为 |
|---|---|---|---|---|
| 数值列名 | `value_column` / `value` / `measure` / `measurement` / `response` / `reading` / `signal` / `intensity` / `conc` / `od` / `fluorescence` | str | 建议 | 取「数值占比 ≥0.9 且取值最分散」的列 |
| 分组列名 | `group_column` / `group` / `condition` / `treatment` / `category` / `level` / `strain` | str | 建议 | 取「取值数 ≤ √行数」的文本列 |
| 个体标识列 | `subject_column` / `subject` / `sample_id` / `individual` / `biological_replicate` / `animal` / `specimen` | str | 建议 | 视为无个体列：每一行当独立样本（注入 1 条 note） |
| 技术重复列 | `replicate_column` / `replicate` / `technical_replicate` / `tech_rep` / `repeat` | str | 否 | 不做重复识别，视为每行一次独立测量 |
| 配对 | `paired` / `is_paired` / `paired_design` / `pairing` / `matched` | bool 或 `"yes"/"no"` | 否 | **按非配对处理**，只画散点+均值+误差线；即使个体标识跨组重复也不自动连线，只写 note 提示 |
| 误差线 | `error_bar` / `error_bar_type` / `err` / `uncertainty` | str，含 `sd` / `sem` / `ci` / `95` | 否 | 取 `sd` |
| 计算尺度 | `scale` / `log` / `log10` / `transform` / `yscale` | str，含 `log` 即对数 | 否 | 线性 |
| 聚合方式 | `aggregate` / `aggregation` / `replicate_aggregation` | str，含 `geo` 即几何均值 | 否 | 线性算术均值；对数口径强制几何均值 |
| 画布宽度 | `width_mm` / `width` / `figure_width` | number（mm） | 否 | 85（单栏） |
| 位图分辨率 | `dpi` / `resolution` | number | 否 | 600 |
| 轴标题 | `ylabel` / `unit` / `xlabel` / `title` | str | 否 | `Measured response` / 空 / 空 |
| 条件顺序 | `groups` / `conditions` / `treatments` / `levels`（字符串或 `[{name:…}]` 或 `{名称: …}` 块） | list/str/dict | 否 | 按 CSV 首次出现顺序 |
| 案例号 | `case_id` / `task_id` | str | 否 | 用 CSV 所在目录名 |
| 输出契约 | `output_contract`（其 `outputs` 子对象把键映射到文件名） | dict | 否 | 用内置四字段 |

示例（最常用形态）：

```json
{
  "case_id": "case_mini",
  "value_column": "od600",
  "group_column": "condition",
  "subject_column": "sample_id",
  "replicate_column": "tech_rep",
  "paired": true,
  "error_bar": "95% CI",
  "scale": "linear",
  "width_mm": 85,
  "dpi": 600,
  "ylabel": "OD600 (a.u.)",
  "xlabel": "Condition"
}
```

`columns: {value, group, subject, replicate}` 这种嵌套写法同样支持；`design.json` 里出现多层嵌套（如 `design.columns`、`statistics.error_bar`、`statistics.log_scale`）也能命中，因为匹配看的是**末级键名**而不是路径。

### 2.3 命令行覆盖（schema 对不上时的唯一正确做法）

```bash
python3 /skills/weekly-skill/scripts/make_plot.py raw.csv design.json /app/output \
  --value-col OD600 --group-col treatment --subject-col animal --rep-col tech_rep \
  --paired yes --error-bar ci95 --scale log10 --width-mm 170 --dpi 600
```

| 参数 | 取值 | 用途 |
|---|---|---|
| `--value-col` / `--group-col` / `--subject-col` / `--rep-col` | 列名 | 强制指定角色列；优先级最高，写进 `column_sources` |
| `--paired` | `auto`(默认) / `yes` / `no` | `auto` = 只信 design.json，缺失即非配对 |
| `--error-bar` | `auto` / `sd` / `sem` / `ci95` | 覆盖误差线口径 |
| `--scale` | `auto` / `linear` / `log10` | 覆盖计算尺度 |
| `--width-mm` / `--dpi` | number | 覆盖版面与位图分辨率 |

先按 2.2 跑一次；若 `result.json.sources.column_sources` 出现 `unresolved` 或 `data-shape`，或 `notes` 提示列含义可疑，再用上面的参数钉死列映射后重跑。**不要改脚本来适配单个案例**，否则换案例就失效。

---

## 3. 输出契约

### 3.1 `figure.svg`

单面板点线图，`viewBox` 以 96 dpi 用户单位计，`width`/`height` 用 mm 标注（宽度 = `width_mm`，高度 = 0.76 × 宽度）。图元自带机器可读属性，供平台与自检回读：

| 元素 | 必需属性 | 含义 |
|---|---|---|
| 个体点 `<circle data-role="point">` | `data-group`、`data-subject`、`data-value`、`data-scale`、`data-replicates` | `data-value` 是**该独立样本聚合后的值**（线性=算术均值；对数=几何均值，原单位）；`data-replicates` 是它包含的技术重复条数 |
| 均值标记 `<line data-role="mean">` | `data-group`、`data-mean`、`data-n`、`data-replicates`、`data-scale` | 组均值（对数口径为反变换后的几何均值）与独立样本数 n |
| 误差线 `<line data-role="error-bar">` | `data-group`、`data-err-low`、`data-err-high`、`data-error-bar` | 误差线下/上界（原单位，对数口径下不对称） |
| 配对连线 `<polyline data-role="pair-line">` | `data-subject` | 仅配对设计出现；同一独立样本跨条件的测量相连 |
| 坐标轴 `<line data-role="x-axis"/"y-axis">` | — | 轴线 |

版面规则：纵轴刻度由数据范围生成（线性用 1/2/2.5/5 步长审美刻度；对数先用十进制位，位数不足 4 个时改用 1/2/5 倍数）；网格线浅灰；刻度朝内短线；轴标题旋转 -90° 贴在左侧；条件名贴在横轴下方；配色用 Okabe–Ito 色板（色盲友好）、点带白色描边；字体栈含中文回退（`Noto Sans CJK SC`）。

### 3.2 `figure.png`

由 `figure.svg` 逐图元光栅化而来，保证与矢量图**同构**：

| 项 | 规则 |
|---|---|
| 像素尺寸 | `round(width_mm / 25.4 × dpi)` × 同比例高度（85 mm、600 dpi → 2008 × 1526） |
| 分辨率元数据 | 写入 `pHYs` 块（600 dpi → 23622 px/m），读图软件回报 600 dpi |
| 图元 | 线段/折线/圆/矩形/路径（M L H V Z）按 SVG 的 stroke-width、dasharray、fill、stroke 绘制 |
| 文字 | 包内光栅器用内置 5×7 点阵字体，**仅大写**、不含 CJK；走真实转换器时文字由该转换器按 SVG 的 font-family/font-size 渲染，与矢量图一致 |
| 引擎顺序 | `rsvg-convert` → `inkscape` → `resvg` → `chromium`/`google-chrome`（headless 截图，按 `dpi/96` 缩放）→ `magick`/`convert` → 包内 `png_export.py`。前一个产出像素数不等于期望值即丢弃换下一个，引擎名写进 `evidence.bitmap_engine` |
| 失败 | 全部路径都失败时不阻断主流程：`result.json.status = partial`，`uncertainty` 写明原因，`evidence.bitmap_ok = false` |

### 3.3 `caption.txt`

单段英文图注，必须同时写清六件事（缺一即视为图注不合格）：

1. 画的是什么（纵轴量 + 条件数 + 条件名）；
2. **每个条件各自的 n**，并声明 n 是独立样本数；
3. 技术重复如何聚合（`r = k`，聚合发生在**样本内**）；
4. 中心值口径（算术均值 / 几何均值）；
5. 误差线的**确切定义**（SD / SEM / 95% CI + 自由度；对数口径说明在 log10 上算再反变换）；
6. 对数口径与配对的处置说明（有则写，无则不提），以及「未做显著性检验」的声明。

图注模板（示意，实际数字由脚本填入）：

> Figure. OD600 (a.u.) across 3 experimental conditions (Vehicle, Drug A, Drug A+B). Each dot is one independent sample; technical replicates were averaged within each independent sample before plotting (n = 5, 5, 5 independent samples per condition; r = 3 technical replicates). Horizontal bars show the arithmetic mean. Vertical bars show the 95% confidence interval of the mean (t distribution, df = n − 1). Lines connect measurements made on the same independent sample across conditions; only independent samples measured under every condition were kept (5 complete sets; 0 incomplete sets were removed). Dots are offset horizontally inside a condition only to avoid overplotting; the vertical position is the plotted value. No significance test is reported, because the design does not specify one.

### 3.4 `result.json`

| 字段 | 类型 | 含义 |
|---|---|---|
| `case_id` | str | 案例号：`/input/case.json` 的 `case_id` **原样**；来源见 `sources.case_id_source` |
| `status` | str | `ok` / `partial` / `failed`；`partial` = 有位图失败、n=1 无法估散布、对数下有非正值被剔除等未决项 |
| `contract_source` | str | `declared`（读了 `output_contract`）/ `fallback` |
| `outputs` | dict | 契约字段 → 实际文件名（默认 `figure`/`bitmap`/`caption`） |
| `design.scale` / `.replicate_aggregation` / `.error_bar` / `.error_bar_definition` / `.paired` / `.dpi` / `.width_mm` | — | 本次实际采用的口径，可直接核对是否与 design 一致 |
| `groups[]` | list | 每条件：`name`、`n`、`technical_replicates_per_sample`、`mean`、`sd`、`sem`、`ci_low`、`ci_high`、`values`（每个独立样本的聚合值）、`subjects`（个体标识） |
| `paired` | dict | `enabled`、`complete_sets`、`dropped_incomplete` |
| `evidence` | dict | `svg_points`、`svg_groups`、`svg_paired_lines`、`max_rel_diff_dots_vs_means`、`caption_numbers_ok`、`bitmap_ok`、`bitmap_detail`、`bitmap_engine`（`rsvg-convert`/`inkscape`/…/`builtin`）、`bitmap_expected_px`（期望像素）、`figure_bytes`、`png_bytes` |
| `checks[]` | list | 真的跑起来的检查：`columns_resolved`、`svg_written`、`png_exported`、`svg_recomputed_from_dots`、`caption_numbers_match`，每条含 `ran` 与 `detail` |
| `counting_rule` | str | 明文写死「n 计独立样本，技术重复不计数」 |
| `notes[]` | list | 过程性发现（声明了但数据里没有的条件、重复 id 未声明配对、无个体列等） |
| `uncertainty[]` | list | 未决与降级项，与 `status=partial` 一一对应；空数组才能声称 `ok` |
| `sources.column_sources` | dict | 每个角色列的最终来源（`cli` / `design` / `alias` / `data-shape`），复核列映射用 |
| `sources.case_json` / `sources.case_id_source` | str | 契约文件绝对路径；`case_id` 的来源（`case.json` / `design.json` / 目录名回落） |
| `sources.raw_csv` / `sources.design_json` | str | 实际读入的文件名（改名案例下与题面不同，以这两个字段为准） |

---

## 4. 统计规则与判定标准

### 4.1 样本计数

| 情形 | 判定 |
|---|---|
| 有技术重复列，同一（条件, 个体）有 k 行 | 先聚合成 1 个值，n 只 +1；`r` 取各样本重复条数的最大值并写进 `technical_replicates_per_sample` |
| 没有个体标识列 | 每行 = 1 个独立样本，n = 行数；`notes` 明写「无法识别重复」 |
| 某（条件, 个体）重复条数不一致（如缺 1 条） | 用现有条数聚合，缺失不插补；`replicates_per_sample` 会显示 `[2, 3]` 这类差异 |
| 配对设计 | 只保留在**所有条件**都出现的个体；缺任一条件的个体整条剔除，`dropped_incomplete` 记数 |

### 4.2 中心值

| 尺度 | 样本级聚合 | 组中心值 | 显示 |
|---|---|---|---|
| 线性 | 算术均值 | 各样本值的算术均值 | 原值 |
| log10 | log10 后取均值（= 几何均值） | 各样本 log10 值的均值 | `10^均值` 反变换回原单位 |

### 4.3 散布与误差线

设某组独立样本值（计算尺度上）为 `x₁..xₙ`，n ≥ 2：

- SD = `sqrt(Σ(xᵢ − x̄)² / (n − 1))`（样本标准差，df = n − 1）
- SEM = `SD / sqrt(n)`
- 95% CI = `x̄ ± t(0.975, n−1) · SEM`，t 分位数用不完全 Beta 函数反解（本机实测 t(0.975,4)=2.7764、t(0.975,10)=2.2281，相对误差 < 2e-5）

误差线取哪一个由 `error_bar` 决定：`sd` → SD；`sem` → SEM；`ci95` → 95% CI。n = 1 时 SD 记 0、误差线长度为 0，并在 `uncertainty` 写明「无法估散布」。

对数口径下：SD/SEM/CI 全部在 log10 尺度计算，再分别反变换成**下界 = 10^(x̄−half)**、**上界 = 10^(x̄+half)**，所以原单位里是不对称的——这是正确结果，不要改成对称。

### 4.4 明确不做

- 不做 t 检验/ANOVA/非参数检验，不给 p 值（题面明确不要求，擅自加会引入错误自由度）。
- 不做离群点剔除、不插补缺失、不对条件做合并或重排。
- 不根据图「读」数值：所有数字都从输入表算出来。

---

## 5. 图面构造规则

| 项 | 规则 | 为什么 |
|---|---|---|
| 纵轴范围 | 数据 + 误差线上界取并集后留 12% 边距；线性下界若贴近 0 则压到 0 | 保证所有点、误差线帽完整可见，不被截断 |
| 横轴 | 条件等距排布，每个条件一条短刻度 + 条件名 | 分类轴，等距才不误导 |
| 点横向偏移 | 组内第 j 个点偏移 `(j − (k−1)/2) · span/(k−1)`，`span = min(0.42·slot, 0.9·slot)`，与数值无关 | 防重叠，且纵坐标不被污染；图注写明「仅为可见性偏移」 |
| 均值标记 | 粗横线（2.1 pt），宽度 ±6.5 用户单位 | 与散点区分，一眼可读 |
| 误差线 | 竖线 + 上下帽（±2.6 用户单位） | 帽宽固定，便于机械核对端点 |
| 配对连线 | 同个体折线连到各条件中心，浅灰 0.7 pt | 不抢散点，仍能看出个体轨迹 |
| 颜色 | Okabe–Ito：`#0072B2` `#D55E00` `#009E73` `#CC79A7` `#E69F00` `#56B4E9` `#8C564B` 循环 | 色盲友好；颜色只编码条件，不编码数值 |
| 字号 | 刻度 5.6、条件名/轴标题 6.0–6.6、标题 7.2（用户单位 ≈ pt@96dpi） | 85 mm 单栏印刷可读 |
| 线宽 | 轴 0.9、网格 0.5、均值 2.1、误差线 1.0 | 层级清楚 |

---

## 6. 自证：写完回读对账

脚本在写盘之后**不依赖内存值**，而是重新解析自己写出的 `figure.svg`：

1. 收集每个 `data-role="point"` 的 `data-value`，按 `data-group` 分组；
2. 用与作图**相同的口径**重算组均值（线性算术均值 / 对数几何均值）；
3. 与 `data-role="mean"` 的 `data-mean` 比对，相对误差 > 1e-4 记一条 `uncertainty`；
4. 比对散点个数与 `data-n`，不等记一条；
5. 解析 `caption.txt` 里出现的每个 `n = k` 与 `r = k`，与实际 n、r 比对，缺项或不等记一条；
6. 结果写进 `result.json.evidence`：`svg_points`、`max_rel_diff_dots_vs_means`、`caption_numbers_ok`。

因此「图上的点」「图上的均值」「result.json 的统计」「图注里的 n」四者同源，任何一处对不上都会以 `status=partial` + `uncertainty` 暴露，而不是悄悄通过。

---

## 7. 异常处置

| 情形 | 行为 |
|---|---|
| `raw.csv` 不存在 / 空表 / 只有表头 | 退出码 2，写 `result.json{status:failed,error}`，不产出空图 |
| `design.json` 不是合法 JSON | 同上，`error` 带解析器原文 |
| 找不到数值列或分组列 | 退出码 2，`result.json.hints` 给 `header`、`columns_detected` 与修法（用 `--value-col` 等参数），不猜 |
| 某行数值无法解析 | 跳过该行，继续；不计入 n，不写进任何统计 |
| 数值为 `<0.01` 之类删失值 | 按 0.01 取值并在 `notes` 标注「censored」 |
| 对数口径下出现 ≤0 的值 | 该值从该样本的对数均值中剔除并记 `uncertainty`；若整个样本无正值则不画该点 |
| 某条件 n = 1 | 照画，SD=0，`uncertainty` 写明无法估散布 |
| 声明了但数据里没有的条件 | 跳过该条件，`notes` 记录 |
| 同一案例重复运行 | 四件产物逐字节相同（无随机、无时间戳、字典键排序输出） |
| 位图光栅化失败 | 主流程继续，`status=partial`，`evidence.bitmap_ok=false`，`uncertainty` 带原因 |
| 转换器不存在或挂死 | `shutil.which` 先跳过不存在的；存在的每次最多 15 秒、全阶段最多 60 秒；超时不计为失败原因以外的后果，直接转内置光栅器，`figure.svg` 与 `result.json` 早已落盘 |
| 进程被外部超时杀掉 | 不可能导致「零产物」：首次落盘发生在位图阶段之前，此时 `result.json` 已含各组 n / 均值 / 置信区间 |
| 输出目录不存在 | 自己 `makedirs`；建不了则退出码 2 并在 stderr 说明 |

---

## 8. 资源清单

| 文件 | 作用 | 依赖 |
|---|---|---|
| `scripts/make_plot.py` | 主入口：读设计 → 定列 → 聚合 → 统计 → 出 SVG/PNG/图注 → 回读对账 → 写 result.json | 纯标准库：`argparse` `csv` `json` `math` `os` `re` `sys` `xml.etree.ElementTree` |
| `scripts/png_export.py` | SVG → 600 dpi PNG（含 `pHYs`、内置 5×7 点阵字体） | 纯标准库：`argparse` `math` `re` `struct` `sys` `zlib` `xml.etree.ElementTree` |
| `example/case_mini/` | 最小可跑样例：3 条件 × 5 独立样本 × 3 技术重复（含 1 条缺失）、配对、95% CI | — |
| `example/case_log/` | 对数 + 非配对样例：病毒滴度跨 2 个数量级、SD 误差线 | — |

无第三方依赖、无网络。包内文本总量 < 130 KB。单案例主流程 < 2 秒（85 mm、600 dpi 位图约 3 MB 内存）。

环境里有真实 SVG 转换器时自动优先使用，它们不需要安装、只需要在 `PATH` 上：

| 工具 | 调用形态 | 说明 |
|---|---|---|
| `rsvg-convert` | `-d 600 -p 600 -o out.png in.svg` | 首选，`pHYs` 与字号都正确 |
| `inkscape` | `in.svg --export-type=png --export-filename=out.png --export-dpi=600` | 1.x CLI |
| `resvg` | `--dpi 600 in.svg out.png` | 轻量 |
| `chromium` / `google-chrome` | `--headless --force-device-scale-factor=6.25 --window-size=W,H --screenshot=out.png` | 无 PNG 尺寸元数据时按像素数校验 |
| `magick` / `convert` | `-density 600 in.svg -background white -flatten out.png` | ImageMagick |

以上都缺失时用包内 `png_export.py`（纯 `zlib`+`struct`），产物依然通过像素尺寸与 `pHYs` 校验，只是文字为点阵渲染。

---

## 9. 最小可跑示例

评测里的完整顺序（先看契约，再跑，再核对产物落在哪）：

```bash
SKILL_DIR=${SKILL_DIR:-/skills/weekly-skill}
ls -la /input; cat /input/case.json 2>/dev/null
python3 "$SKILL_DIR"/scripts/make_plot.py /input/raw.csv /input/design.json /app/output
ls -la /app/output
```

- 若 `/input` 里的表与设计文件不叫 `raw.csv` / `design.json`，**照原样跑上面这条命令**：脚本会在 `/input` 里按内容定位（并把实际路径写进 `result.json.sources`、把候选写进 `notes`），不要自己猜文件名、不要复制改名。
- `result.json` 同时出现在 `/app/output/result.json` 与 `/app/outputs/result.json`，两处内容一致。

包内样例（离线回归）：

```bash
cd /skills/weekly-skill
python3 scripts/make_plot.py example/case_mini/raw.csv example/case_mini/design.json /tmp/out
```

实测输出（可直接用于回归）：

```
STATUS ok case=case_mini groups=3 reps=3 scale=linear err=ci95 paired=True
  Vehicle        n=5 mean=12.8833 ci=[11.7731, 13.9936]
  Drug A         n=5 mean=20.0053 ci=[17.414, 22.5967]
  Drug A+B       n=5 mean=10.2227 ci=[9.1496, 11.2957]
  svg dots=15  max_rel_diff=3.91e-06  caption_ok=True  png=True
```

对应的机械证据（`/tmp/out/result.json`）：

- `groups[*].n` 全为 5（15 行原始测量 → 3 组 × 5 个独立样本，技术重复 3 条先聚合）；
- `evidence.svg_points = 15`、`max_rel_diff_dots_vs_means = 3.9e-06`（仅 6 位有效数字舍入）、`caption_numbers_ok = true`；
- `figure.png` = 2008 × 1526 px、`pHYs` 23622 px/m（= 600 dpi）；
- `status = ok`、`uncertainty = []`。

对数 + 非配对样例：

```bash
python3 scripts/make_plot.py example/case_log/raw.csv example/case_log/design.json /tmp/out2
# STATUS ok case=case_log groups=3 reps=3 scale=log10 err=sd paired=False
#   Control   n=4 mean=1190.28  ci=[956.303, 1481.51]
#   Infected  n=4 mean=46329.3  ci=[36847.9, 58250.4]
#   Treated   n=4 mean=7813.18  ci=[6735.32, 9063.53]
```

---

## 10. 复用与边界

**复用到新案例的固定动作**：先跑一次 → 读 `result.json.sources.column_sources` 与 `notes` → 若角色列落到 `data-shape` 或 `unresolved`，用 `--value-col/--group-col/--subject-col/--rep-col` 与 `--paired/--error-bar/--scale` 钉死 → 再跑一次 → 确认 `status=ok` 且 `evidence.caption_numbers_ok=true`。

**适用**：分类条件 + 独立个体 + 技术重复的定量测量（OD、荧光强度、滴度、计数、浓度），线性或对数口径，误差线为 SD/SEM/95% CI，单栏或双栏版面。

**不适用**（会明确拒绝而不是硬凑）：时序/剂量-反应曲线（需要拟合）、组学热图与聚类、图像类输入（显微图、胶图）、需要显著性标注（`*`/`**`）的图、多因素交互设计（两因素以上交叉）。

**已验证的限制**：位图文字为 5×7 点阵且只画大写，非拉丁字符不会出现在 PNG 里（SVG 中是完整文本）；点阵字体的字宽是固定 6 格，长条件名可能相互贴近，遇到时把 `width_mm` 调大或缩短条件名。
