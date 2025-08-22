# analysis_engine/filenames.py
import os

class Filenames:
    def __init__(self, config):
        # 定义数据根目录
        self.input_dir = os.path.join("data", config.PROJECT_NAME.lower(), "input")
        self.output_dir = os.path.join("data", config.PROJECT_NAME.lower(), "output")
        self.cache_dir = "data/cache" # 缓存可以共享

        # 确保目录存在
        os.makedirs(self.output_dir, exist_ok=True)
        os.makedirs(self.cache_dir, exist_ok=True)

        # --- 构建所有文件的完整路径 ---
        self.raw_fasta = os.path.join(self.input_dir, config.RAW_FASTA_FILENAME)
        
        # 所有输出文件都将带有项目前缀，并位于output目录
        prefix = config.PROJECT_NAME
        self.cleaned_fasta = os.path.join(self.output_dir, f"{prefix}_cleaned.fasta")
        self.id_map_csv = os.path.join(self.output_dir, f"{prefix}_id_map.csv")
        self.cdhit_fasta = os.path.join(self.output_dir, f"{prefix}_cdhit.fasta")
        self.aligned_fasta = os.path.join(self.output_dir, f"{prefix}_aligned.fasta")
        self.qc_filtered_fasta = os.path.join(self.output_dir, f"{prefix}_qc_filtered.fasta")
        self.trimmed_fasta = os.path.join(self.output_dir, f"{prefix}_trimmed.fasta")
        self.tree_file = os.path.join(self.output_dir, f"{prefix}.treefile")
        self.constellation_csv = os.path.join(self.output_dir, f"{prefix}_constellation.csv")
        self.merged_taxonomy_csv = os.path.join(self.output_dir, f"{prefix}_merged_taxonomy.csv")
        self.itol_motif_colors = os.path.join(self.output_dir, f"{prefix}_itol_motif_colors.txt")
        self.itol_sectors = os.path.join(self.output_dir, f"{prefix}_itol_sectors.txt")
        self.interactive_treemap = os.path.join(self.output_dir, f"{prefix}_treemap.html")

        # 缓存文件
        self.taxonomy_cache = os.path.join(self.cache_dir, "taxonomy_cache.json")