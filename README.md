# 阳性淋巴结越多，结肠癌辅助治疗的获益越大吗？

上海交通大学 BIO3502 生物统计方法课程项目 · INT-0035 随机试验的公开数据再分析

**淋巴结受累较多的患者预后较差，但现有数据不足以确定哪组从联合治疗中获益更多。** 在这项Ⅲ期结肠癌试验中，左旋咪唑联合氟尿嘧啶组的五年总生存率比术后观察组高 **10.8 个百分点**。按原表分组，低受累组和高受累组分别提高 9.8 和 11.9 个百分点。两组获益相差 **2.1 个百分点**，95% 置信区间为 −14.8 至 +19.0 个百分点。

## 项目材料

| 材料 | 文件 | 内容 |
|---|---|---|
| M7 最终研究报告 | [研究报告 PDF](docs/M7/final-report.pdf) | 6 页，含研究背景、统计方法、结果、讨论与参考文献 |
| M6 课堂汇报 | [可编辑 PowerPoint](docs/M6/presentation.pptx) · [在线预览 PDF](docs/M6/slides.pdf) | 第 1–11 页用于约 5 分钟汇报，第 12–14 页为补充分析与文献 |
| M6 逐页讲稿 | [讲稿与答辩备忘](docs/M6/speaker-notes.md) | 与新版 14 页幻灯片一一对应，含分段计时和常见提问 |
| M5 学术海报 | [A1 插画版 PDF](docs/illustrated/Colon_Survival_Illustrated_A1.pdf) · [PNG](docs/illustrated/Colon_Survival_Illustrated_A1.png) · [SVG](docs/illustrated/Colon_Survival_Illustrated_A1.svg) | [绘图程序与医学插画](docs/illustrated/) · [旧版海报](docs/poster.pdf) |
| 分析与复现 | [方法与结果](docs/analysis.md) · [数据字典](data/README.md) · [结果表](results/) · [图形](figures/) | [运行步骤](#reproduce) · [参考文献](#references) |

## 研究问题

Moertel 等先后发表了同一项随机试验的早期结果 [1] 和Ⅲ期患者最终随访结果 [2]。Gill 等合并 7 项试验的 3,302 名患者，发现Ⅲ期患者从氟尿嘧啶方案中获益更多，比较对象是Ⅱ期患者 [3]。本项目进一步追问，**同为Ⅲ期患者，阳性淋巴结的数量能否区分治疗获益？**

我们在每个受累组内比较联合治疗与术后观察，再比较两个受累组的获益。为检验这个结论对分组方式有多敏感，我们把缺失记录、分组编码冲突和恰好 4 枚阳性淋巴结者的归组分开考察。

## 主要结果

### 总体疗效与预后

原始数据来自 R 包 [survival 的 colon 数据集](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/colon.html) [4]，经 Rdatasets 获取 [12]。每人有复发和死亡两条记录。保留死亡终点（`etype == 2`）后，共有 929 人，随访期间 452 人死亡，477 人右删失。中位随访 6.44 年。下表的死亡人数覆盖整个随访期，五年总生存率采用 Kaplan–Meier 法估计。

| 随机分组 | 人数 | 死亡人数 | 五年总生存率（95% CI） |
|---|---:|---:|---:|
| 术后观察 | 315 | 168 | 52.6%（46.9%–57.9%） |
| 左旋咪唑单药 | 310 | 161 | 53.5%（47.8%–58.9%） |
| 左旋咪唑联合氟尿嘧啶（5-FU） | 304 | 123 | 63.4%（57.7%–68.5%） |

三组生存曲线的全随访期 log-rank 检验 P = 0.0029。联合治疗相对观察的五年绝对获益为 10.8 个百分点（95% CI 3.1 至 18.6），相当于每 100 名患者中约多 11 人活到第五年。

合并三种治疗后，低受累组（674 人）和高受累组（255 人）的五年总生存率分别为 **65.5% 和 32.5%**。这 33.0 个百分点描述了预后差距。要判断哪组从治疗中获益更多，还需在各组内找出相应的观察组作为参照。

[五年生存率表](results/year5.csv) · [三组生存曲线及在险人数](figures/KM_All.png) · [按淋巴结受累分组的曲线](figures/KM_burden.png)

### 两组的五年绝对获益

这项比较纳入联合治疗和观察两臂的 **619 人**。同一受累组内，绝对获益等于联合治疗组的五年总生存率减去观察组的五年总生存率。所有差值用未舍入的估计量计算。

| 原表分组 | 观察 | 联合治疗 | 绝对获益（百分点） | 95% CI（百分点） |
|---|---:|---:|---:|---:|
| 低受累 | 61.2%（228 人） | 71.0%（225 人） | +9.8 | +1.1 至 +18.5 |
| 高受累 | 29.9%（87 人） | 41.8%（79 人） | +11.9 | −2.6 至 +26.4 |
| **高组获益减低组获益** | | | **+2.1** | **−14.8 至 +19.0** |

低组的获益区间未跨零，高组的区间跨零。两个组内检验分别回答各组获益是否为零 [8]。直接比较两组获益，**P = 0.808**。高组仅有 166 人，低组有 453 人，估计精度有限。数据仍容许高组少获益约 15 个百分点，或多获益约 19 个百分点。

M7 表 2 采用五年生存伪值回归与 HC0 稳健标准误 [6]，并用四组 Greenwood 方差之和复核。[绝对获益与区间](results/absolute.csv) · [分组生存曲线（低受累）](figures/KM_node0.png) · [分组生存曲线（高受累）](figures/KM_node1.png)

### 全随访期的相对效应

Cox 模型纳入全部 929 人，校正年龄与性别，使用 Efron 法处理并列死亡时间。死亡风险比（HR）反映整个随访期的相对效应，五年生存率差反映固定时点的绝对效应 [7, 11]。

- **预后关联**。高受累相对低受累的调整后死亡 HR 为 2.65（95% CI 2.19–3.20）。受累程度未经随机分配，这一估计描述关联。
- **三臂总体交互**。同时加入两项治疗与受累程度的交互项后，似然比检验 χ²(2) = 0.231，P = 0.891。受累分组的比例风险检验 P = 0.016。允许两组有不同的基线风险后，交互检验 P = 0.850。
- **联合治疗与观察**。低组 HR 为 0.66，高组为 0.72。高组 HR 除以低组 HR 为 1.10（95% CI 0.68–1.77，Wald P = 0.703）。这项检验同样未发现明确的组间差异。

[模型系数](results/cox.csv) · [假设诊断](results/ph.csv) · [嵌套模型比较](results/interaction.csv) · [森林图](figures/forest.png)

## 恰好 4 枚阳性淋巴结，归入哪一组？

原表 `node4` 的字典将高受累定义为 **超过 4 枚** [4]。AJCC 第 8 版 N2 的计数界限为 **至少 4 枚** [5]。我们借用后一条界限做探索性分析，保留原试验分期。

18 人缺少阳性淋巴结计数，另有 12 人的计数与原分组不符。为区分这些因素与分界本身的影响，我们依次改变分析条件。下表人数分别列出三臂总人数和直接参与五年获益比较的两臂人数，获益及其差值均以百分点表示。

| 分组依据 | 三臂 / 两臂人数 | 低组获益 | 高组获益 | 高组减低组（95% CI） |
|---|---:|---:|---:|---:|
| 原表分组，全部患者 | 929 / 619 | 9.8 | 11.9 | 2.1（−14.8 至 19.0） |
| 原表分组，仅保留计数完整者 | 911 / 607 | 9.7 | 13.7 | 4.0（−13.3 至 21.4） |
| 依计数重分，高组 > 4 枚 | 911 / 607 | 9.1 | 15.2 | 6.1（−11.3 至 23.5） |
| 依计数重分，高组 ≥ 4 枚 | 911 / 607 | 5.1 | 18.6 | 13.5（−2.6 至 29.6） |

**只有最后两行单独改变了分组界限。** 恰有 4 枚的 84 人中，37 人接受观察，23 人接受联合治疗，24 人接受单药。前两组合计 **60 人**直接影响五年获益差。把他们划入高组后，低组获益下降，高组获益上升，两组之差从 6.1 扩大到 13.5 个百分点。

按治疗臂对患者做 10,000 次配对重抽样，每次在同一份样本上应用两条规则。获益差的变化估计为 **+7.4 个百分点**（95% CI −3.8 至 +18.5）。区间跨零，现有证据不足以将 4 枚确定为区分治疗获益的界限。

![不同样本与分组规则下两组五年获益之差及其 95% 置信区间](figures/threshold.png)

[阈值分析表](results/sensitivity.csv) · [配对 Bootstrap](results/bootstrap.csv) · [编码核查记录](results/node_audit.csv)

### 结论适用范围

把计数分成两组会丢失组内差异 [9]。M7 第 5.3 节另对计数为正的 909 人进行连续计数分析。阳性结数每翻倍，联合治疗相对观察的 HR 乘以 0.92（95% CI 0.76–1.13，P = 0.431），未见明确的对数线性趋势。判断是否存在局部转折，仍需在独立数据中事先规定分析方法并验证。

本项目比较的是历史试验中的左旋咪唑联合氟尿嘧啶与术后观察。Cohen 等在 ACCENT 合并分析中研究了 4,942 名Ⅲ期患者加用奥沙利铂的效果 [10]。两项研究的治疗与对照不同，本项目的分组结果不宜直接用于当代方案选择。

<a id="reproduce"></a>
## 如何复现

以下命令复现仓库中的主要结果表、图形与阈值敏感性分析。M7 第 5.3 节的连续计数交互模型属于报告补充分析，未包含在 `run.py` 中。已收录[原始 CSV](data/colon.csv)和[分析表](data/os.csv)，依赖装好后可离线重算。建议使用 Python 3.12，数值复现环境为 NumPy 2.3.5、pandas 2.2.3、SciPy 1.17.0、Matplotlib 3.10.8。

```bash
git clone https://github.com/Totheinfinity66y/Biostatistics-colon-survival.git
cd Biostatistics-colon-survival
python -m pip install -r requirements.txt
python run.py
```

- [analyze.py](analyze.py) 生成生存表、风险集、log-rank、Cox 系数、交互检验和比例风险诊断。可选参数 `--download` 会核对上游 CSV 的 SHA-256。
- [sensitivity.py](sensitivity.py) 进行配对重抽样，固定随机种子 20261224。[figures.py](figures.py) 输出七组 PNG 和 PDF 图。[verify.py](verify.py) 核对输入、样本量、主模型和阈值结果。
- **R 交叉核对**。安装 R 和 survival 后，执行 `Rscript replicate.R`。脚本读取相同的 CSV，用 survival 复算主要结果，并与 Python 系数和参考数值比较。仓库附有 [R 4.6.1 / survival 3.8-6 的运行输出](results/R_verified.txt)。
- **A1 插画版海报**。按[绘图说明](docs/illustrated/README.md)准备字体，运行 `python -m pip install -r docs/illustrated/requirements.txt` 和 `python docs/illustrated/draw.py`。新文件保存在 `docs/illustrated/build/`。
- **旧版海报**。在安装了 Noto Sans CJK 和 DejaVu Sans 的 Debian/Ubuntu 环境下运行 `python -m pip install -r requirements-poster.txt`，再运行 `python run.py --poster`。海报是针对本次结果固定排版的版本，脚本会先检查数值。更换数据时需要重新审阅文字及图中标注。

<a id="references"></a>
## 参考文献与数据归属

第 1–10 条与 [M7 最终研究报告](docs/M7/final-report.pdf) 的编号一致。第 11–12 条补充治疗效应异质性研究方法和 CSV 数据来源。

1. Moertel CG, et al. [Levamisole and fluorouracil for adjuvant therapy of resected colon carcinoma](https://doi.org/10.1056/NEJM199002083220602). *N Engl J Med*. 1990, 322, 352–358.
2. Moertel CG, et al. [Fluorouracil plus levamisole as effective adjuvant therapy after resection of stage III colon carcinoma: a final report](https://doi.org/10.7326/0003-4819-122-5-199503010-00001). *Ann Intern Med*. 1995, 122, 321–326. [PubMed](https://pubmed.ncbi.nlm.nih.gov/7847642/).
3. Gill S, et al. [Pooled analysis of fluorouracil-based adjuvant therapy for stage II and III colon cancer: who benefits and by how much?](https://doi.org/10.1200/JCO.2004.09.059) *J Clin Oncol*. 2004, 22, 1797–1806.
4. Therneau TM. [Chemotherapy for Stage C colon cancer](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/colon.html). R 包 [survival](https://doi.org/10.32614/CRAN.package.survival) 的 `colon` 数据字典和编码勘误。
5. National Cancer Institute. [Colon Cancer Treatment (PDQ®), Health Professional Version](https://www.cancer.gov/types/colorectal/hp/colon-treatment-pdq). 表 4，AJCC 第 8 版Ⅲ期结肠癌区域淋巴结分期。
6. Therneau TM. [Pseudo values for survival](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pseudo.html). R 包 survival 的 `pseudo` 函数与一阶影响函数说明。
7. Socha P, Harper S, Hutcheon JA. [Subgroup effects should be examined using both relative and absolute effect measures](https://doi.org/10.1111/ajo.13656). *Aust N Z J Obstet Gynaecol*. 2023, 63, 469–472.
8. Brookes ST, et al. [Subgroup analyses in randomized trials: risks of subgroup-specific analyses; power and sample size for the interaction test](https://doi.org/10.1016/j.jclinepi.2003.08.009). *J Clin Epidemiol*. 2004, 57, 229–236.
9. Royston P, Altman DG, Sauerbrei W. [Dichotomizing continuous predictors in multiple regression: a bad idea](https://doi.org/10.1002/sim.2331). *Stat Med*. 2006, 25, 127–141.
10. Cohen R, et al. [Impact of tumor and node stages on the efficacy of adjuvant oxaliplatin-based chemotherapy in stage III colon cancer patients: an ACCENT pooled analysis](https://doi.org/10.1016/j.esmoop.2025.104481). *ESMO Open*. 2025, 10, 104481.
11. Kent DM, et al. [The Predictive Approaches to Treatment effect Heterogeneity (PATH) Statement](https://doi.org/10.7326/M18-3667). *Ann Intern Med*. 2020, 172, 35–45.
12. Arel-Bundock V. [Rdatasets](https://vincentarelbundock.github.io/Rdatasets/authors.html). [原始 CSV](https://vincentarelbundock.github.io/Rdatasets/csv/survival/colon.csv) · [上游许可说明](https://vincentarelbundock.github.io/Rdatasets/#license)。

引用本项目时请记录使用的提交号，并同时引用原始研究与数据来源。仓库引用信息见 [CITATION.cff](CITATION.cff)，数据版本和校验值见 [data/README.md](data/README.md)。第三方数据沿用上游许可。M6 使用迮佳的上海交通大学《浩瀚星河》模板，[医学示意图](docs/illustrated/assets/colon_lymph_nodes_infusion.png) 由本组使用 ChatGPT 生成，统计图依据试验数据绘制。
