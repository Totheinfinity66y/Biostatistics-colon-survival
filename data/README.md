# 数据来源与变量

**来源**　[INT-0035 早期报告](https://doi.org/10.1056/NEJM199002083220602)和[较长随访的最终报告](https://doi.org/10.7326/0003-4819-122-5-199503010-00001)记录了原试验。分析使用 R 包 [survival](https://doi.org/10.32614/CRAN.package.survival) 中的公开数据集 [colon](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/colon.html)，其随访版本最接近 1995 年报告。本仓库未收集新患者，也未接入院内记录。

**CSV 快照**　Vincent Arel-Bundock 维护的 [Rdatasets](https://vincentarelbundock.github.io/Rdatasets/) 提供 [CSV](https://vincentarelbundock.github.io/Rdatasets/csv/survival/colon.csv) 和 [GitHub 源文件](https://github.com/vincentarelbundock/Rdatasets/blob/master/csv/survival/colon.csv)。仓库保留下载时的完整字节，原始文件含 1,858 条记录、929 个研究编号。版本以如下两个值为准。

- SHA-256　`6f3472a64f696e3195daa198f054180c3e4c66408f7fb8c548c6f4c7b8f898ee`
- Git blob　`aa9f8ebcc4997da14d08a60fed0b32ec2996a9d8`

## 分析表

| 字段 | 含义 | 分析约定 |
|---|---|---|
| `rownames`、`id` | 导出行号、公开数据的研究编号 | 按 id 核对每人两个终点。行号不参与建模 |
| `etype` | 1 复发，2 死亡 | 仅保留 2，得到 [os.csv](os.csv) |
| `status`、`time` | 事件标志与随访天数 | 在死亡终点中 1 为死亡，0 为右删失。五年取 1,826.25 天 |
| `rx` | Obs、Lev、Lev+5FU | 观察、左旋咪唑、左旋咪唑联合氟尿嘧啶 |
| `sex`、`age` | 男性为 1、年龄以年计 | Cox 模型纳入性别和线性年龄项 |
| `node4` | 原始受累分组，字典以 >4 枚为高组 | 主分析原样使用 |
| `nodes` | 阳性淋巴结计数 | 有计数者按 >4 和 ≥4 分别重分。另限计数 ≥1 者复算 |
| `discrepancy` | 分析表新增的核查标记 | missing 为计数缺失，conflict 为原分组与计数 >4 不符，ok 为一致 |

数据字典指出两种编码相互矛盾，尚不清楚哪一种更准确。死亡终点中计数缺失 18 人，编码不符 12 人。详见[核查表](../results/node_audit.csv)。本项目没有修正原始字段。其余字段保留供追溯，详见上游字典。

## 归属与使用

请引用试验作者、survival 和 Rdatasets，完整书目见[参考文献](../README.md#references)。[Rdatasets 的说明](https://vincentarelbundock.github.io/Rdatasets/#license)区分了代码与数据的许可，未明确给出所有数据的统一授权。本仓库不对上游数据重新授权，不将软件包或镜像代码的许可证套用到数据上。仅使用公开研究编号，不尝试识别参与者。
