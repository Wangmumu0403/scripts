# SSE / ASSB 材料研发助手（OpenCode Agent + MCP server，Mock 版）

在 OpenCode 中通过 MCP 工具复刻 “固态电解质 (SSE) 材料研发助手” 的能力：
界面/热力学筛选、MLIP-MD 力学“真算”工作流、配方反向扫描。

> **重要：当前所有工具都是 MOCK 演示后端。**
> 所有返回值都带 `"mock": true`，数据来自 `data/materials.json` 里的合成 fixture 或确定性伪随机公式，
> **不是** Materials Project / 文献 / DFT / MD 的真实结果，不能用于科研结论。接入真实后端的方法见文末。

## 目录结构

```text
.opencode/
  opencode.jsonc              # 注册本地 MCP server `ssb`，默认 agent = ssb-mechanics
  agents/ssb-mechanics.md     # Agent 角色、能力说明、红线约束
sse-agent/
  server.py                   # MCP stdio server（FastMCP），14 个 mock 工具
  data/materials.json         # 合成 mock 数据库（明确标注不可用于科研）
  tests/smoke_test.py         # 流程 smoke test
  requirements.txt            # mcp>=1.9,<2
```

## 快速开始

```bash
# 1. 安装依赖（可装在项目 venv 中；见下方说明）
python3 -m pip install -r sse-agent/requirements.txt

# 2. 在仓库根目录启动 OpenCode
opencode

# 3. 检查 MCP 连接（应显示 ssb connected）
#    在 OpenCode 里输入 /mcps 或运行：
opencode mcp list
```

默认 agent 已设为 `ssb-mechanics`，直接提问即可，例如：

- “算 LLZO 的抗枝晶 / 力学性质”
- “Zr 换 Ta 25% 的剪切模量”
- “Li3InCl6 和锂金属的界面稳不稳”
- “Li3InCl6 沿 Cl-Br 怎么配才抗氧化？”

### 使用独立 venv

如果不想污染系统 Python：

```bash
cd sse-agent
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

然后把 `.opencode/opencode.jsonc` 里的 `command` 改为：

```jsonc
"command": ["sse-agent/.venv/bin/python", "sse-agent/server.py"]
```

修改配置后 OpenCode 会自动重载；也可执行 `/reload`，不需要重启。

## 工具清单（server 名：`ssb`）

界面与热力学（即时返回）：

| 工具 | 说明 |
| --- | --- |
| `interface_reaction` | 电解质/电极反应 ΔG、是否自发、产物相 |
| `classify_interface` | 界面分类：良性 / 可涂层 / 恶性 / 存疑 |
| `material_summary` | band gap、电导、模量、电化学窗口汇总 |
| `electrochemical_window_vs_Li` | Li 还原/氧化侧相变与电压 |
| `ionic_conductivity` | 室温离子电导 (mS/cm) |
| `mechanical_check` | 剪切模量查表 + Monroe-Newman 粗筛 |
| `cathode_energy_density` | 正极理论能量密度 (Wh/kg)、平均电压、比容量 |

MLIP-MD 四步工作流（异步、串行）：

| 工具 | 说明 |
| --- | --- |
| `prepare_md_structure` | 建结构：基体、掺杂、空位、超胞 |
| `submit_md_job` | 提交 MD 任务（一次只提交一个） |
| `check_md_job` | 查进度（6 个应变模式：queued → running → completed） |
| `mechanical_check_from_md` | 完成后出剪切模量 + 置信区间 + Monroe-Newman 报告 |

配方反向设计：

| 工具 | 说明 |
| --- | --- |
| `scan_substitution_window` | 即时反解满足约束的掺杂分数区间 |
| `submit_scan_job` | 提交密集异步扫描 |
| `check_scan_job` | 查扫描进度；完成后返回采样点与可行区间 |

环境变量（见 `.opencode/opencode.jsonc`）：

- `SSB_DATA_DIR`：mock 数据目录（默认 `sse-agent/data`）
- `SSB_STATE_DIR`：任务状态文件目录（默认 `sse-agent/.state`，已 gitignore）
- `SSB_MOCK_JOB_SECONDS`：mock MD 任务完成所需秒数（默认 3）
- `SSB_MOCK_SCAN_SECONDS`：mock 扫描任务完成所需秒数（默认 2）

> 注：OpenCode 默认以 Code Mode 暴露 MCP 工具，调用形式形如 `tools.ssb.interface_reaction(...)`，工具名与上表一致。

## 测试

```bash
cd sse-agent
.venv/bin/python tests/smoke_test.py
```

覆盖：14 个工具注册、即时工具、未知材料报错、MD 四步流程、扫描流程。

## 如何接入真实后端

当前 `server.py` 中每个 `@mcp.tool()` 函数就是接口契约。替换步骤建议：

1. 保持函数名、参数名/类型不变（Agent prompt 依赖它们）。
2. 逐个把 mock 实现换成真实实现：
   - 相图/热力学：接 pymatgen / Materials Project / 自建数据库；
   - 结构：接 ASE / pymatgen 生成真实结构文件；
   - MD：`submit_md_job` 调用你的队列提交脚本（Slurm/K8s/HTTP），`check_md_job` 查询真实状态；
   - 扫描：接真实批量提交与结果回收。
3. 真实数据返回时把 `_meta()` 中的 `mock` 改为 `False`，并把 `data_source` 换成真实来源说明（保留空值/报错语义，材料不在库中就返回 `unknown_material`，不要猜）。
4. 把 `data/materials.json` 换成真实数据导出或删除，改为实时查询。
5. 保持 Agent 红线：数值只来自工具；Monroe-Newman 必要非充分；随机掺杂/空位仅用于快速筛选；MD 串行提交。

在接入真实计算前，请不要把本 mock 数据当作任何科研判断依据。
