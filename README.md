# 多卫星共轨正多边形猜想

本仓库保存平面、等质量、无碰撞共轨极限模型的证明工作稿、计算证书与复算记录。项目主张，当卫星数 $N\ge 9$ 时，角向平衡方程的解在整体旋转和重新编号后均为正多边形。

| 文件 | 内容 |
|---|---|
| [证明总稿](coorbital_final_closure_2026_12_08.md) | 方程、模型范围、唯一性推导，以及 32 个残余集合为空的证明 |
| [攻击性审查报告](攻击性审查报告.md) | 对主结论的反例搜索、证书核查、已发现问题及其影响 |
| [完整证明归档](coorbital_complete_proof_2026_12_08.zip) | 原始输入、数学分稿、覆盖树、检查程序、冻结结果及复现说明 |
| [审查复算摘录](审查复算摘录.json) | 本轮与前次重放的结果及覆盖范围 |
| [六棵第一阶段树的复算记录](first_axis_replay/summary.json) | 六棵覆盖检查、五棵完整算术结果、16 颗中止时的进度，以及全部空盒的有理数证据 |

完整归档的 SHA-256 为 `22fb43265b874ff049c84af4a8c975148faf20490154fcd5c9754e18c60c83eb`。原包的文件清单由 `proof/FINAL_MANIFEST.json` 给出。复算使用启用断言的 Python 3.10 或更高版本。

## 复算证明

从仓库根目录解压归档，核对清单，并建立单独的输出目录。

~~~sh
python -m zipfile -e coorbital_complete_proof_2026_12_08.zip proof
python proof/replay_final.py
python -c "from pathlib import Path; Path('replay_local').mkdir(exist_ok=True)"
~~~

逐叶算术重放的程序和完整树路径见解压后的 `REPLAY_INDEX.md`（9 至 12 颗）和 `REPLAY_FINAL.md`（13 至 16 颗）。例如，以下两条命令分别重放 14 颗第一阶段的全部叶判据，并从同一棵树独立检查每次收缩、分裂和判空。

~~~sh
python proof/coorbital_round4/numerical/n14/first_axis_certificate.py --tree proof/coorbital_round4/numerical/n14/first_axis_250k_tree.jsonl --output replay_local/leaf_N14.json --workers 4
python audit_first_axis_coverage.py --root proof --size 14 --output replay_local/coverage_N14.json
~~~

[独立覆盖检查程序](audit_first_axis_coverage.py)支持 10、11、12、14、15、16 颗，每次运行写入一个新 JSON 文件。原包的 12 颗算术调度程序还会在其脚本目录写入进度及预检记录，本次在专用的归档解压副本中运行了它。Windows 上解析重放入口的路径分隔符问题及比较方法见审查报告。

对全部被丢弃的空盒，[边界盒复核程序](audit_boundary_boxes.py)从终端节点反向重建原始切分路径，调用 SymPy 的有理线性规划求出精确最小间隔和。它还为 12 颗历史树修复的六个盒给出满足几何条件的有理点。[边界复算记录](first_axis_replay/boundary_lp.json)

~~~sh
python audit_boundary_boxes.py --root proof --records first_axis_replay --output replay_local/boundary_lp.json
~~~

归档中的证明检查器和独立覆盖检查程序使用 Python 标准库。[数值反例搜索程序](audit_equilibria.py)使用 NumPy 和 SciPy，直接运行可复现原方程的多初值搜索。
