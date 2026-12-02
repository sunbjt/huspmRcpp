# huspmRcpp: 挖掘高价值有序事件路径的 R 包

<!-- badges: start -->
<!-- badges: end -->

**从海量行为序列中，直接找出“按特定顺序发生、且总商业价值最高”的关键路径，而不只是出现次数最多的路径。**

`huspmRcpp` 是一个基于 Rcpp 的高效用序列模式挖掘（High-Utility Sequential Pattern Mining, HUSPM）工具包。只要事件带有正的权重（`utility`，如订单金额、毛利、停留时长、资源耗时等），它就能帮你找出累计总价值最高的有序事件链（例如 `浏览商品 -> 加购 -> 结算`）。

## 为什么不用“频繁项集”？

传统的**频繁项集挖掘**（如 Apriori、FP-Growth）只回答“哪些东西经常一起出现”，在真实业务中会丢失两个关键维度：

| 能力维度 | 频繁项集 | 普通序列挖掘 | `huspmRcpp` |
| :--- | :---: | :---: | :---: |
| **先后顺序（`A -> B` 路径）** | ✗（无序集合 `{A, B}`） | ✓ | ✓ |
| **事件价值（金额 / 利润 / 耗时）** | ✗（所有事件权重相同） | ✗（只看出现次数） | ✓ |

频繁项集在业务中常见的三个痛点：
1. **高频低价噪音霸榜**：像“塑料袋”“浏览首页 -> 返回”这类出现次数极多但单次价值很低的事件，会占据前排，把真正高客单价、高毛利的转化路径淹没掉。
2. **丢失因果与先后顺序**：“先看评测 -> 再加购 -> 结算”与“先结算 -> 再看退货政策”在项集里完全等价，无法区分转化路径。
3. **噪声交叉下的最优匹配**：真实日志中常夹杂大量无关点击，`huspmRcpp` 会在每个序列中跨噪声找出**总价值最高**的那一次有序匹配（且同一序列内不重复累加）。

### 直观对比：频次最高 $\neq$ 价值最高

```r
library(huspmRcpp)

# 假设 "bag"（购物袋）在 3 笔订单里都出现，每次 1 元；
# 而 "laptop -> monitor" 只出现过 1 次，但总价高达 1300 元。
orders <- data.frame(
  sequence_id = c(1,1, 2,2, 3,3, 4,4),
  item_id     = c("water", "bag", "bread", "bag", "milk", "bag", "laptop", "monitor"),
  utility     = c(    2,     1,       3,     1,      4,     1,      900,       400)
)

# 频繁项集会把 "bag" (support = 3) 排第一；
# huspmRcpp 会把总价值最高的路径排在最前面：
huspm(orders, min_utility = 0, top_k = 3, max_length = 3)
#> <huspm> 3 patterns
#>            pattern length utility support utility_ratio
#>  laptop -> monitor      2    1300       1    0.99085366
#>             laptop      1     900       1    0.68597561
#>            monitor      1     400       1    0.30487805
```

### 典型适用场景
- **电商 / 零售路径挖掘**：发现贡献最多 GMV 或毛利的连带购买序列（如 `laptop -> dock -> monitor`），即使它只占 1% 订单。
- **用户转化漏斗分析**：在充满噪声的埋点日志里，定位带来高付费或高停留时长的关键操作序列。
- **运维 / 成本瓶颈定位**：将耗时或资源开销作为 `utility`，找出导致系统整体开销最大的有序事件链。

## 安装

使用 `pak` 安装：

```r
# install.packages("pak")
pak::pkg_install("sunbjt/huspmRcpp")
# pak::local_install('~/github/huspmRcpp')
```

或者使用 `devtools` 安装：

```r
# install.packages("devtools")
devtools::install_github("sunbjt/huspmRcpp")
```

## 使用示例

```r
library(huspmRcpp)

# 构造一个简单的例子
x <- data.frame(
  sequence_id = c(1, 1, 1, 2, 2, 2, 3, 3),
  item_id     = c("A", "B", "C", "A", "B", "D", "A", "C"),
  utility     = c(  5,   2,  10,   4,   3,   8,   6,   7)
)

# 挖掘所有满足最小效用阈值 >= 15 的模式
ans <- huspm(x, min_utility = 15, max_length = 3, min_support = 1)
print(ans)
```

输出结果:
```
<huspm> 5 patterns
     pattern length utility support utility_ratio
      A -> C      2      28       2     0.6222222
           C      1      17       2     0.3777778
 A -> B -> C      3      17       1     0.3777778
           A      1      15       3     0.3333333
 A -> B -> D      3      15       1     0.3333333
```

## 参数说明

### `huspm()` 主要参数

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `data` | 输入数据框，必须包含 `sequence_id`, `item_id`, `utility` 三列 | - |
| `min_utility` | 最小总模式效用，所有满足条件的模式都会被输出 | `0` |
| `top_k` | 如果提供，则只保留效用最高的前 K 个模式。`NULL` 表示输出所有满足条件的模式 | `NULL` |
| `max_length` | 模式中允许的最大项目个数，必须是正整数 | `5` |
| `min_support` | 一个模式至少需要出现在多少个不同序列中才能被保留 | `1` |
| `include_singletons` | 是否输出长度为 1 的单项目模式 | `TRUE` |
| `sequence_id` | 输入数据框中序列 ID 列的列名 | `"sequence_id"` |
| `item_id` | 输入数据框中项目 ID 列的列名 | `"item_id"` |
| `utility` | 输入数据框中项目效用列的列名 | `"utility"` |
| `time` | 可选列名，用于排序同一个序列中的事件顺序，如果不提供则按输入顺序排序 | `NULL` |

## 输出说明

输出是一个 `data.frame`，包含以下列：

| 列名 | 说明 |
|------|------|
| `pattern` | 模式标签，项目之间用 ` -> ` 分隔 |
| `length` | 模式中包含的项目个数 |
| `utility` | 模式的总效用（每个序列中最大嵌入效用之和） |
| `support` | 包含这个模式的序列个数 |
| `utility_ratio` | 模式总效用除以所有输入事件效用之和。注意：由于模式效用是每个序列中的最大嵌入，分母是所有输入事件的总和，因此这个比例不会加起来等于 1.0，并且可能会对出现在多个模式中的事件重复计数。 |

## 大规模与工业级示例

包内附带了两个可直接运行的示例脚本：
- 基础导览：[demo.R](inst/examples/demo.R)
- 工业级基准：[large_scale.R](inst/examples/large_scale.R)（15 万序列、约 100 万事件、10,000+ SKU、Zipf 长尾分布与对数正态效用，`top_k = 20` 约 **0.76 秒**完成）

```sh
Rscript "$(Rscript -e 'cat(system.file("examples/demo.R", package="huspmRcpp"))')"
Rscript "$(Rscript -e 'cat(system.file("examples/large_scale.R", package="huspmRcpp"))')"
```

## 并行与算法原理

- **并行计算**：`huspmRcpp` 使用基于 `std::thread` 的有界线程池对根项目进行动态并行处理。所有工作线程共享只读的输入序列与动态规划上界表，各自维护独立的线程本地 scratch 空间与局部堆/结果缓存，并通过原子阈值在 Top-K 模式下共享剪枝下界，全部线程结束后在主线程安全合并结果。
- **Pareto frontier 状态剪枝**：同一序列中，若位置更靠前且累计效用更高的状态已存在，则自动淘汰被支配的后续状态，将单节点候选扩展复杂度降至线性扫描级别。
- **长度感知动态规划上界**：结合 `max_length` 计算后缀上界 `g[p][b]`，剪去不可能超越当前阈值的分支。

## 数据格式要求

- 输入数据是长格式（long format），每一行代表一个序列中的一个项目事件
- 每个项目在同一个序列中可以出现多次
- 所有项目的效用必须是正的有限数值
- `sequence_id` 可以是任何类型（整数、字符、因子都可以），算法内部会自动转换为整数索引

## 许可证

MIT License
