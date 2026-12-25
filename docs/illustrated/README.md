# 阳性淋巴结越多，化疗获益越大吗？

[打印版 PDF](Colon_Survival_Illustrated_A1.pdf) · [预览图 PNG](Colon_Survival_Illustrated_A1.png) · [可编辑 SVG](Colon_Survival_Illustrated_A1.svg) · [绘图程序](draw.py) · [医学插画原图](assets/colon_lymph_nodes_infusion.png)

这张 A1 竖版海报（594 × 841 mm）展示 INT-0035 试验的五年总生存率、两组联合治疗获益之差，以及改变阳性淋巴结分组界限后的估计。打印时请选择 PDF 和实际尺寸。SVG 内嵌插画，保留文字和分组矢量图形。编辑 SVG 时请安装下方字体。

![A1 插画版海报](Colon_Survival_Illustrated_A1.png)

## 从数据重绘

使用 Python 3.12，在仓库根目录运行下列命令。绘图依赖与统计分析依赖分开管理。

```bash
python -m pip install -r docs/illustrated/requirements.txt
python docs/illustrated/draw.py
```

请准备 [Noto Sans CJK](https://github.com/notofonts/noto-cjk/tree/main/Sans/OTC) 的 NotoSansCJK-Regular.ttc 和 NotoSansCJK-Bold.ttc，以及 [Lato](https://www.latofonts.com/lato-free-fonts/) 的 Lato-Regular.ttf 和 Lato-Bold.ttf。程序会查找系统字体目录，也可以将四个文件放在 `docs/illustrated/fonts/` 下，或将环境变量 `POSTER_FONT_DIR` 设为字体所在目录。不同版本的字体可能影响排版。

脚本从 `data/os.csv` 计算 Kaplan–Meier 曲线，核对五年生存率，并从 `results/` 读取 year5、absolute、interaction、sensitivity 和 bootstrap 五张 CSV 表。文字结论对应本次分析。程序会检查人数、置信区间和分组顺序。生成的 PDF、PNG 和 SVG 写入 `docs/illustrated/build/`，保留已发布的三个文件。[SHA256SUMS](SHA256SUMS) 记录发布文件和插画的校验值。重新导出的 PDF 可能因文档标识不同产生不同的校验值。

## 素材与引用

右上方结肠、淋巴结和输液装置为本项目使用 ChatGPT 图像生成工具制作的医学示意插画，原图为 1536 × 1024 像素。下方四枚淋巴结由脚本中的 `node()` 绘制。生存曲线和置信区间图由统计数据绘制。

- 数据来自 R survival 包的 [colon 数据集](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/colon.html)。[项目仓库](https://github.com/Totheinfinity66y/Biostatistics-colon-survival) 收录变量定义、分析代码和完整参考文献。
- Moertel CG 等，1990 年[试验早期报告](https://doi.org/10.1056/NEJM199002083220602)，N Engl J Med。
- Moertel CG 等，1995 年[最终随访报告](https://pubmed.ncbi.nlm.nih.gov/7847642/)，Ann Intern Med。
