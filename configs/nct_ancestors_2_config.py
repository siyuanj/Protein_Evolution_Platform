# configs/nct_ancestors_2_config.py

# --- [ 1. 项目标识与路径 ] ---
PROJECT_NAME = "NCT&ancestors_2" 
# 【修改】现在我们只有一个手动合并好的原始文件
RAW_FASTA_FILENAME = "NCT&ancestors_2.txt" 

# --- [ 2. 任务开关 ] ---
# 【修改】我们将跳过基序质控，其他照常运行
TASK_RUN_CLEANING      = True
TASK_RUN_CDHIT         = True
TASK_RUN_MAFFT         = True
TASK_RUN_QC_FILTER     = False  # !!! 关闭这一步 !!!
TASK_RUN_TRIMAL        = True
TASK_RUN_IQTREE        = True
TASK_EXTRACT_MOTIF     = True
TASK_ANALYZE_MOTIF     = True
TASK_CREATE_VISUALIZATIONS = True
TASK_FIND_KEY_NODES    = True

# --- [ 3. 通用配置 ] ---
ENTREZ_EMAIL = "siyuanjiang67@gmail.com"
CPU_THREADS = 8

# --- [ 4. 蛋白特异性参数 ] ---
REFERENCE_ID = "Homo_sapiens_1" 

# 【修改】外群现在是您找到的、经过验证的祖先
# 您需要先运行TASK_RUN_CLEANING，然后在生成的_cleaned.fasta文件中找到A2V759被赋予的新ID
# 假设它的物种名是 Methanoculleus marisnigri，那么新ID可能是 Methanoculleus_marisnigri_1
OUTGROUP_IDS = "Aneurinibacillus_sp._1" # !!! 这是一个示例ID，请务必在运行IQ-TREE前替换为真实的ID !!!

# 基序相关的参数保持不变，我们仍然要提取和分析它们
KEY_RESID_POSITIONS = [164, 333, 336, 337, 338, 339, 340]
REFERENCE_MOTIF_ITOL = "WEDYIGS"

# --- [ 5. 工具参数 ] ---
CDHIT_CUTOFF = 0.95 
IQTREE_MODEL = "LG+R10"
IQTREE_UFBOOT_REPS = 1000
# MIN_ALIGNED_CHARS_QC 已被关闭，无需关心

# --- [ 6. 可视化配置 ] ---
# 【修改】我们按“界”或“域”来定义扇区颜色
SECTOR_DEFINITIONS = {
    'Eukaryota': ('domain', 'Eukaryota', '#4682B4'),   # 真核生物 - 钢蓝色
    'Bacteria': ('domain', 'Bacteria', '#FF6347'),      # 细菌 - 番茄红
    'Archaea': ('domain', 'Archaea', '#32CD32'),        # 古菌 - 酸橙绿
}