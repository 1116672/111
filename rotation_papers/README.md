# 旋转调制与舒拉周期：第二篇、第三篇论文及程序

按 `paper_program/论文初稿_长航时速度辅助惯导误差预算与器件指标反推.docx`（《导航定位与授时》模板）的样式新建，原稿未改动。

```
rotation_papers/
├── 文献调研_旋转调制与舒拉周期三篇论文.md / .docx   三篇论文的文献调研（含核实说明与待查条目）
├── common/
│   ├── ins_err_model.py     静基座 7 维线性误差模型（含地球自转/傅科耦合），零阶保持精确离散 + 模态分解快速递推；转台角度剖面
│   └── plot_style.py        绘图样式
├── paper2_phase/            第二篇：转动事件（起转/换向/变速）的舒拉激励与时序设计
│   ├── 论文二_旋转调制转动事件的舒拉激励与启动换向时序设计.docx / .md
│   ├── sim_paper2.py        全部工况仿真 → results/
│   ├── plot_paper2.py       图 1~4 → figures/
│   ├── results/             cases_paper2.csv（表 2 数据）、start_phase_sweep.csv（图 2）等
│   └── figures/
└── paper3_sequence/         第三篇：转停序列矩条件设计 + 内框翻转时序
    ├── 论文三_旋转调制转位序列的矩条件设计与内框翻转时序.docx / .md
    ├── sim_paper3.py        python3 sim_paper3.py A（转停序列）/ B（翻转间隔扫描，约 3 min）
    ├── plot_paper3.py       图 1~4 → figures/
    ├── results/             partA_schemes.csv（表 1）、partB_flip_sweep.csv（表 2、图 3）、search_8step_equal_dwell.csv（186 种次序穷举）
    └── figures/
```

## 运行

```bash
pip install numpy scipy matplotlib
cd rotation_papers/paper2_phase && python3 sim_paper2.py && python3 plot_paper2.py
cd ../paper3_sequence && python3 sim_paper3.py all && python3 plot_paper3.py
```

docx 由 Markdown 源文件经 pandoc 生成，参考样式取自原稿（去掉了原稿的正文与图片）：

```bash
pandoc 论文二_....md -f markdown -t docx --reference-doc=<去掉正文的原稿.docx> --resource-path=. -o 论文二_....docx
```

## 待办（投稿前）

* 作者、单位、基金、中图分类号为模板占位符。
* 参考文献中标注"请核对"的条目需在 CNKI / 出版社页面复核卷期页码与作者；建议按文献调研文档第四、五节的检索式补充中文期刊文献。
* 公式为 Word 公式对象（OMML），用 Word 打开可正常显示与编辑；LibreOffice 预览可能不显示。
* 仿真为静基座、常值零偏、无随机误差的机理验证，动基座与转台实验验证尚未进行。
