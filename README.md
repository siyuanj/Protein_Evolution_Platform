# 集成化分子进化分析平台

这是一个自动化的生物信息学分析流程，旨在简化从序列数据准备到系统发育分析和基序（Motif）探索的全过程。

## 功能特性

本平台将多个关键的生物信息学分析步骤串联起来，形成一个可配置的工作流：

1.  **数据预处理 (`step_1_data_prep`)**:
    *   序列文件清洗和格式化。
    *   使用 CD-HIT 去除冗余序列。
2.  **系统发育分析 (`step_2_phylo`)**:
    *   使用 MAFFT 进行多序列比对。
    *   比对结果的质量控制和过滤。
    *   使用 trimAl 对多序列比对结果进行剪切。
    *   使用 IQ-TREE 构建系统发育树。
3.  **基序分析与可视化 (`step_3_and_4_analysis`)**:
    *   从序列中提取保守的基序。
    *   结合物种信息分析基序的演化谱系。
    *   生成用于可视化的数据文件。

## 项目结构

```
Protein_Evolution_Platform/
│
├── main.py                   # 主程序入口
├── configs/                  # 存放不同项目的配置文件
│   └── nct_config.py.template  # 配置文件模板
│
└── analysis_engine/          # 核心分析模块
    ├── __init__.py
    ├── filenames.py            # 文件名和路径管理器
    ├── step_1_data_prep.py     # 数据预处理脚本
    ├── step_2_phylo.py         # 系统发育分析脚本
    └── step_3_and_4_analysis.py # 基序分析和可视化脚本
```

## 如何使用

### 1. 环境配置

确保您已安装 Python 以及流程中所需的外部工具，例如：
*   CD-HIT
*   MAFFT
*   trimAl
*   IQ-TREE

同时，安装所需的 Python 库：
```sh
pip install biopython pandas numpy matplotlib
```

### 2. 创建配置文件

1.  在 `configs` 文件夹中，复制一份配置文件模板（如果存在）或创建一个新的 Python 文件，例如 `my_project_config.py`。
2.  编辑该文件，设置您的项目参数，最重要的是设置 `TASK_*` 系列的布尔值（`True` 或 `False`）来决定要运行哪些分析步骤。
3.  **重要**: 如果您要运行基序分析 (`TASK_ANALYZE_MOTIF = True`)，请务必将 `ENTREZ_EMAIL` 设置为您自己的有效邮箱地址。

### 3. 运行分析流程

打开终端，进入项目根目录，执行以下命令：

```sh
python main.py -c your_config_name
```

将 `your_config_name` 替换为您在 `configs` 目录下创建的配置文件名（无需 `.py` 后缀）。

例如，如果您的配置文件是 `configs/my_project_config.py`，则运行：
```sh
python main.py -c my_project_config
```

程序将根据配置文件中的设置，自动按顺序执行指定的分析任务，并生成相应的结果文件。