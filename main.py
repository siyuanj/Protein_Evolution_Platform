# main.py
import argparse
import importlib

# 导入我们的核心模块
from analysis_engine.filenames import Filenames
from analysis_engine import step_1_data_prep
from analysis_engine import step_2_phylo
from analysis_engine import step_3_and_4_analysis

def main():
    """
    主程序，项目的唯一入口。
    通过命令行参数加载指定的配置文件，并按顺序执行分析流程。
    """
    # --- 1. 设置命令行参数解析 ---
    parser = argparse.ArgumentParser(description="集成化分子进化分析平台")
    parser.add_argument(
        "-c", "--config", 
        required=True, 
        help="要使用的配置文件名 (无需.py后缀), 例如: 'nct_config'"
    )
    args = parser.parse_args()

    # --- 2. 动态加载指定的配置文件 ---
    try:
        config_module_name = f"configs.{args.config}"
        cfg = importlib.import_module(config_module_name)
        print(f"成功加载配置文件: {config_module_name}")
    except ImportError:
        print(f"错误：找不到配置文件 'configs/{args.config}.py'！请检查文件名是否正确。")
        return

    # --- 3. 初始化文件名管理器 ---
    fm = Filenames(cfg)

    # --- 4. 检查邮箱配置 ---
    if cfg.ENTREZ_EMAIL == "your_real_email@example.com" and cfg.TASK_ANALYZE_MOTIF:
        print("错误: 在运行基序分析前，请在配置文件中设置您自己的邮箱地址 (ENTREZ_EMAIL)！")
        return
        
    print(f"\n开始分析项目: {cfg.PROJECT_NAME}")

    # --- 5. 根据任务开关，按顺序调用各个模块的函数 ---
    if cfg.TASK_RUN_CLEANING:
        step_1_data_prep.run_cleaning(fm, cfg) # 注意传递config对象
    
    if cfg.TASK_RUN_CDHIT:
        step_1_data_prep.run_cdhit(fm, cfg)

    if cfg.TASK_RUN_MAFFT:
        step_2_phylo.run_mafft(fm, cfg)

    if cfg.TASK_RUN_QC_FILTER:
        step_2_phylo.run_qc_filter(fm, cfg)

    if cfg.TASK_RUN_TRIMAL:
        step_2_phylo.run_trimal(fm, cfg)

    if cfg.TASK_RUN_IQTREE:
        step_2_phylo.run_iqtree(fm, cfg)

    if cfg.TASK_EXTRACT_MOTIF:
        step_3_and_4_analysis.extract_motif(fm, cfg)

    if cfg.TASK_ANALYZE_MOTIF:
        step_3_and_4_analysis.analyze_motif_lineage(fm, cfg)

    if cfg.TASK_CREATE_VISUALIZATIONS:
        step_3_and_4_analysis.create_visualization_files(fm, cfg)

    print("\n集成化分子进化分析流程成功完成！")

if __name__ == "__main__":
    main()