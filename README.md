# 阳性淋巴结越多，结肠癌辅助治疗的获益越大吗？

**上海交通大学 BIO3502 生物统计方法课程项目** · INT-0035 随机试验公开数据二次分析

[A1 插画版 PDF](docs/illustrated/Colon_Survival_Illustrated_A1.pdf) · [PNG 预览](docs/illustrated/Colon_Survival_Illustrated_A1.png) · [SVG 源图](docs/illustrated/Colon_Survival_Illustrated_A1.svg) · [绘图代码与医学插画](docs/illustrated/) · [旧版海报](docs/poster.pdf) · [方法与完整结果](docs/analysis.md) · [数据与变量](data/README.md) · [结果表](results/) · [复现步骤](#reproduce) · [参考文献](#references)

**高受累组的预后较差，但这份数据不足以确定哪一组从联合治疗中获益更多。** 按原始分组，联合治疗相对观察的五年总生存率增益在低受累组为 9.8 个百分点，在高受累组为 11.9 个百分点。两者相差 **2.1 个百分点**，95% 置信区间为 **−14.8 至 +19.0**。这个范围仍允许任一组有较大优势。

## 为什么重新分析这项试验

1990 年的早期报告提到，阳性淋巴结超过 4 枚的患者似乎获得更大的生存获益。作者将其列为探索性亚组发现，并提醒读者谨慎解释 [1]。本项目使用最接近 1995 年最终报告的公开随访数据 [2, 7]，重新评估这一线索。两份报告来自同一试验，研究没有引入独立验证队列。

这个问题适合用来理解**预后与治疗效应之间的区别**。淋巴结受累程度可以帮助描述患者的死亡风险。若想进一步判断它能否区分治疗获益，就要直接比较不同受累组的治疗效应，并明确衡量效应的尺度 [3, 5, 6]。

本项目在课程层面做了两件事。第一，同时估计全随访的相对效应和五年时点的绝对生存获益。第二，把原始数据中的编码冲突和“恰好 4 枚算哪组”分开处理，评估分组选择对结果的影响。阈值比较是查看主结果后开展的探索性分析。

## 数据与主要结果

公开数据来自 R 包 [survival::colon](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/colon.html)，通过 [Rdatasets](https://vincentarelbundock.github.io/Rdatasets/) 获取 [7, 8]。原表每人分别有复发和死亡记录。分析总生存时仅保留 `etype == 2`，共 **929 位患者，452 例死亡，477 例右删失**。所有统计量均由本项目重新计算。下表中的死亡数覆盖全部随访，五年率采用 Kaplan–Meier 估计。

| 随机分组 | 入组人数 | 死亡人数 | 五年总生存率（95% CI） |
|---|---:|---:|---:|
| 观察 | 315 | 168 | 52.6%（46.9%–57.9%） |
| 左旋咪唑 | 310 | 161 | 53.5%（47.8%–58.9%） |
| 左旋咪唑联合氟尿嘧啶（5-FU） | 304 | 123 | 63.4%（57.7%–68.5%） |

三组曲线的 log-rank 检验 P = 0.0029。联合治疗与观察相比，总体五年生存率高 **10.8 个百分点**（95% CI 3.1 至 18.6）。[五年生存率表](results/year5.csv) · [绝对差值](results/absolute.csv) · [生存曲线及在险人数](figures/KM_All.png)

### 同一份数据，三个不同的问题

| 问题 | 方法与估计 | 解释 |
|---|---|---|
| 高受累组的预后是否更差？ | 高组相对低组的调整后死亡 HR 为 2.65（2.19–3.20） | 受累程度与预后相关。受累程度本身未经随机分配 |
| 治疗相对效应是否因受累程度而异？ | 三臂 Cox 交互似然比检验 χ²(2) = 0.231，P = 0.891 | 未观察到明确的总体交互证据 |
| 单看联合治疗与观察，高组的相对获益是否更大？ | 低组 HR 0.66，高组 HR 0.72。高组 HR 除以低组 HR 为 1.10（0.68–1.77），P = 0.703 | 两层的区间是否分别跨过 1，不能代替层间比较 [5] |

Cox 模型调整年龄、性别，使用 Efron 法处理并列事件。主模型中受累分组的比例风险检验 P = 0.016，因此 2.65 只能概括随访期内的关联。允许两个受累层有各自的基线风险后，三臂交互检验 P = 0.850。[模型系数](results/cox.csv) · [假设诊断](results/ph.csv) · [嵌套模型比较](results/interaction.csv) · [森林图](figures/forest.png)

## 恰好 4 枚阳性淋巴结，归入哪一组？

原表 `node4` 的字典用 **>4** 定义高受累 [7]，NCI 分期表给出的 N2 计数界限为 **≥4** [4]。我们借用这一计数边界做敏感性分析，没有为历史患者重新分期。

原始计数缺失 18 人，另有 12 人的计数和原分组不一致。在有计数的 911 人中，84 人恰好有 4 枚阳性淋巴结，其中 37 人来自观察组、23 人来自联合组、24 人来自单药组。下图的样本数包括三臂，获益差仅使用联合组和观察组。

![依次固定样本、改变编码和切点，比较高组减低组的五年绝对生存获益差及其 95% 置信区间](figures/threshold.png)

图中每一行都先在各受累层计算五年生存率之差（联合组减观察组），再用高层获益减去低层获益。最后两行固定同一批 911 人，仅改变计数阈值。点估计从 +6.1 变为 +13.5 个百分点。按治疗臂在患者层面配对重抽 10,000 次，阈值改变对应的估计变化为 **+7.4 个百分点**（95% CI −3.8 至 +18.5）。

区间跨过零。结果既不能证明两个亚组获益相同，也不能据此挑选最佳阈值。研究涉及历史治疗方案，不能直接用于当代患者选药。[阈值分析表](results/sensitivity.csv) · [配对 Bootstrap](results/bootstrap.csv) · [编码核查记录](results/node_audit.csv)

<a id="reproduce"></a>
## 如何复现

从仓库根目录运行。已收录[原始 CSV](data/colon.csv)和[分析表](data/os.csv)，依赖装好后可离线重算。建议使用 Python 3.12，数值复现环境为 NumPy 2.3.5、pandas 2.2.3、SciPy 1.17.0、Matplotlib 3.10.8。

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

1. Moertel CG, et al. [Levamisole and fluorouracil for adjuvant therapy of resected colon carcinoma](https://doi.org/10.1056/NEJM199002083220602). *New England Journal of Medicine*. 1990, 322, 352–358. 早期试验与探索性亚组线索。
2. Moertel CG, et al. [Fluorouracil plus levamisole as effective adjuvant therapy after resection of stage III colon carcinoma: a final report](https://doi.org/10.7326/0003-4819-122-5-199503010-00001). *Annals of Internal Medicine*. 1995, 122, 321–326. [PMID 7847642](https://pubmed.ncbi.nlm.nih.gov/7847642/)。最终随访报告。
3. Gill S, et al. [Pooled analysis of fluorouracil-based adjuvant therapy for stage II and III colon cancer: who benefits and by how much?](https://doi.org/10.1200/JCO.2004.09.059) *Journal of Clinical Oncology*. 2004. 不同人群获益的汇总研究。
4. National Cancer Institute. [Colon Cancer Treatment (PDQ®), Health Professional Version](https://www.cancer.gov/types/colorectal/hp/colon-treatment-pdq). TNM 分期表，N2 的阳性淋巴结计数定义。
5. Brookes ST, et al. [Subgroup analyses in randomized trials: risks of subgroup-specific analyses; power and sample size for the interaction test](https://doi.org/10.1016/j.jclinepi.2003.08.009). *Journal of Clinical Epidemiology*. 2004. 亚组比较与交互检验。
6. Kent DM, et al. [The Predictive Approaches to Treatment effect Heterogeneity (PATH) Statement](https://doi.org/10.7326/M18-3667). *Annals of Internal Medicine*. 2020. 治疗效应异质性的度量。
7. Therneau TM. [survival: Survival Analysis](https://doi.org/10.32614/CRAN.package.survival). R package. [colon 数据字典及已知问题](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/colon.html)。试验数据、字段定义和 R 复算。
8. Arel-Bundock V. [Rdatasets](https://vincentarelbundock.github.io/Rdatasets/authors.html). 2026. [CSV 来源](https://vincentarelbundock.github.io/Rdatasets/csv/survival/colon.csv)与[上游许可说明](https://vincentarelbundock.github.io/Rdatasets/#license)。

引用本项目时请记录使用的提交号，并同时引用原始研究与数据来源。仓库引用信息见 [CITATION.cff](CITATION.cff)。数据版本、校验值和使用说明见 [data/README.md](data/README.md)。本项目不对第三方数据重新授权。
