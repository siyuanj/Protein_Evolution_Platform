# configs/nct_config.py

# --- [ 项目标识与路径 ] ---
PROJECT_NAME = "NCT_SOP_v1"
RAW_FASTA_FILENAME = "NCT(同源)_2.txt"

# --- [ 任务开关 ] ---
TASK_RUN_CLEANING      = False
TASK_RUN_CDHIT         = False
TASK_RUN_MAFFT         = False
TASK_RUN_QC_FILTER     = False # 假设我们已经有了 qc_filtered 文件
TASK_RUN_TRIMAL        = False
TASK_RUN_IQTREE        = False
TASK_EXTRACT_MOTIF     = True  # 我们要从这里开始
TASK_ANALYZE_MOTIF     = True
TASK_CREATE_VISUALIZATIONS = True

# --- [ 通用配置 ] ---
ENTREZ_EMAIL = "siyuanjiang67@gmail.com"
CPU_THREADS = 8

# --- [ 蛋白特异性参数 ] ---
REFERENCE_ID = "Homo_sapiens_1"
OUTGROUP_IDS = "Bacteroidales_bacterium_1,Draconibacterium_sp._1"
KEY_RESIDUE_POSITIONS = [164, 333, 336, 337, 338, 339, 340]
REFERENCE_MOTIF_ITOL = "WEDYIGS"

# --- [ 工具参数 ] ---
CDHIT_CUTOFF = 0.98
IQTREE_MODEL = "Q.YEAST+R10"
IQTREE_UFBOOT_REPS = 1000
MIN_ALIGNED_CHARS_QC = 3

# --- [ 可视化配置 ] ---
SECTOR_DEFINITIONS = {
    'Vertebrates': ('phylum', 'Chordata', '#87CEEB'),
    'Arthropods': ('phylum', 'Arthropoda', '#F08080'),
    'Plants': ('kingdom', 'Viridiplantae', '#228B22'),
    'Fungi': ('kingdom', 'Fungi', '#FFA500'),
    'Other Animals': ('kingdom', 'Metazoa', '#D3D3D3'),
}