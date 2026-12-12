# 有限组合工具 · Finite obstruction tools

三组有限实验可使用 Python 3.12 和标准库独立复现。运行时请保留断言。程序不访问 GitHub 或研究台，无需任何凭证。

| 工具 | 输入与用途 | 使用边界 |
|---|---|---|
| [共同约束求交](conflict/intersection.py) | Table 接收每个变量的有限取值，通过 restrict 建立每条约束，用 solve 找共同解或冲突组 | 删除任意一条后可行，只说明该组按包含关系极小。最少条数需要另证下界。枚举规模随各变量域大小的乘积增长。 |
| [三元组环消去](cycle/cycle_tool.py) | 从点集生成等差三元组，或读入三元组族，寻找局部打包与覆盖证书 | 度数必须取自完整三元组族。检测器没有找到证书时仍可能存在其他消去办法。 |
| [Sidon 前缀余数预算](sidon/verify.py) | 联合比较前缀配额的最低成本和可用短差标签的最高容量，排除预算冲突的分支 | 专用于有限参数，详见[数学说明](sidon/result.md)和[独立枚举](sidon/independent.py)。 |

## 本地复现

从仓库根目录运行以下命令。Windows 可将 python 换成 py -3。

~~~sh
python -B -X utf8 conflict/replay.py
python -B -X utf8 cycle/replay.py
python -B -X utf8 cycle/cycle_tool.py detect --points 0 1 2 3 6
python -B -X utf8 cycle/cycle_tool.py verify cycle/ap-certificate.json
python -B -X utf8 sidon/verify.py
python -B -X utf8 sidon/independent.py
~~~

[复现记录](checks.json) 列出命令、退出码和输出哈希。有限测试不能证明 Erdős #66、Tuza 猜想或 Erdős #1191 第一问。

## 方法索引

[19 张方法卡](methods.csv) 记录适用条件、结论、限制与线索。T01 至 T09 来自内部笔记，仅保留来源定位。T10 至 T19 指向第三方公开源码，使用前需核实假设与许可。这些卡片供研究选用，不表示已独立验证或归属本项目。

整理于 2026-12-12。代码与实验使用 AI 辅助开发和复核。未包含第三方 Lean 源码。
