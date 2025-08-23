# analysis_engine/step_3_and_4_analysis.py

import os
import re
import csv
import json
import time
import matplotlib
import pandas as pd
from Bio import AlignIO, Entrez
from Bio.Align import MultipleSeqAlignment, substitution_matrices
from tqdm import tqdm
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import plotly.express as px

# 导入公共函数
# 假设 print_header 在 step_1_data_prep 中定义，我们从那里导入
# 这是一个常见的Python包内导入方式
from .step_1_data_prep import print_header

# ==============================================================================
# ---                        模块 3: 功能基序分析                           ---
# ==============================================================================

def extract_motif(fm, config):
    """
    步骤 3.1: 提取功能星座 (7-aa motif) 特征。
    从【质控后】的比对文件中，精确定位并提取每一条序列在
    多个关键位点上的氨基酸，拼接成一个特征字符串。
    """
    print_header("步骤 3.1: 提取功能星座 (7-aa motif) 特征")

    # --- 1. 使用质控后的文件作为输入 ---
    try:
        alignment = AlignIO.read(fm.qc_filtered_fasta, "fasta")
    except FileNotFoundError:
        print(f"错误: 找不到质控后的比对文件 '{fm.qc_filtered_fasta}'！")
        print("请确保步骤 2.1.5 (质控筛选) 已成功运行。")
        exit()

    # --- 2. 找到参考序列 ---
    reference_record = next((record for record in alignment if record.id == config.REFERENCE_ID), None)
    if not reference_record:
        print(f"错误: 在比对文件 '{fm.qc_filtered_fasta}' 中找不到参考序列ID '{config.REFERENCE_ID}'！")
        exit()

    # --- 3. 为每一个关键残基位置，找到其在比对文件中的列号 ---
    key_columns = []
    print(f"正在基于参考序列 '{config.REFERENCE_ID}' 定位功能星座的列号...")
    for pos in config.KEY_RESIDUE_POSITIONS:
        aa_count, column_index = 0, -1
        for i, char in enumerate(reference_record.seq):
            if char != '-': aa_count += 1
            if aa_count == pos:
                column_index = i
                break
        if column_index == -1:
            print(f"错误: 无法在参考序列中定位到第 {pos} 个氨基酸！")
            exit()
        key_columns.append(column_index)
    
    print(f"成功定位! 关键残基位置 {config.KEY_RESIDUE_POSITIONS} 对应比对列: {[c + 1 for c in key_columns]}")

    # --- 4. 遍历所有序列，提取特征并写入CSV文件 ---
    with open(fm.constellation_csv, 'w', encoding='utf-8', newline='') as f_out:
        writer = csv.writer(f_out)
        header = ["SPECIES"] + [f"Pos_{pos}" for pos in config.KEY_RESIDUE_POSITIONS] + ["Constellation_Motif"]
        writer.writerow(header)
        for record in alignment:
            feature_chars = [record.seq[col] for col in key_columns]
            constellation_motif = "".join(feature_chars)
            writer.writerow([record.id] + feature_chars + [constellation_motif])

    print(f"成功为 {len(alignment)} 条序列提取了功能星座特征。")
    print(f"输出文件: {fm.constellation_csv}")


def analyze_motif_lineage(fm, config):
    """
    步骤 3.2: 分析基序的谱系特异性。
    读取提取出的基序数据，结合NCBI分类信息，按不同层级
    统计各种基序的分布频率，并为后续可视化准备一个合并后的总表。
    """
    print_header("步骤 3.2: 分析基序的谱系特异性")

    try:
        df = pd.read_csv(fm.constellation_csv)
    except FileNotFoundError:
        print(f"错误: 找不到功能星座特征文件 '{fm.constellation_csv}'！"); exit()

    df['clean_species'] = df['SPECIES'].apply(lambda x: re.sub(r'_\d+$', '', x).replace('_', ' '))
    
    cache = {}
    if os.path.exists(fm.taxonomy_cache):
        with open(fm.taxonomy_cache, 'r') as f: cache = json.load(f)
    print(f"已加载 {len(cache)} 条物种分类缓存。")
    
    Entrez.email = config.ENTREZ_EMAIL # 设定Entrez邮箱
    
    all_unique_species = df['clean_species'].unique()
    species_to_query = [s for s in all_unique_species if s not in cache]
    if species_to_query:
        print(f"发现 {len(species_to_query)} 个新物种，正在从NCBI在线查询...")
        for species in tqdm(species_to_query, desc="正在查询NCBI分类库"):
            try:
                handle = Entrez.esearch(db="taxonomy", term=f'"{species}"[Organism]')
                record = Entrez.read(handle); handle.close()
                if not record["IdList"]:
                    cache[species] = None; continue
                tax_id = record["IdList"][0]
                handle = Entrez.efetch(db="taxonomy", id=tax_id, retmode="xml")
                records = Entrez.read(handle); handle.close()
                if not records:
                    cache[species] = None; continue
                lineage = records[0].get("LineageEx", [])
                tax_dict = {entry["Rank"]: entry["ScientificName"] for entry in lineage if "Rank" in entry}
                tax_dict['species_name_from_ncbi'] = records[0].get('ScientificName', species)
                cache[species] = tax_dict
                time.sleep(0.35)
            except Exception: cache[species] = None
        with open(fm.taxonomy_cache, 'w') as f: json.dump(cache, f, indent=4)
        print("分类信息查询完成，缓存已更新。")
    else:
        print("所有物种分类信息均在本地缓存中找到。")

    tax_data = [{'clean_species': name, **info} for name, info in cache.items() if info]
    tax_df = pd.DataFrame(tax_data)
    merged_df = pd.merge(df, tax_df, on='clean_species', how='left')
    merged_df.to_csv(fm.merged_taxonomy_csv, index=False)
    print(f"已将包含完整分类信息的合并数据表保存至: {fm.merged_taxonomy_csv}")
    
# ==============================================================================
# ---                        模块 4: 可视化文件生成                         ---
# ==============================================================================
def create_visualization_files(fm, config):
    """
    步骤 4: 生成所有可视化所需的文件，包括iTOL注释和交互式HTML图表。
    """
    print_header("步骤 4: 生成可视化文件")
    if not os.path.exists(fm.merged_taxonomy_csv):
        print(f"错误: 找不到合并后的数据文件 '{fm.merged_taxonomy_csv}'，无法生成可视化文件。"); return

    df = pd.read_csv(fm.merged_taxonomy_csv)

    # --- 任务 4.1: 生成iTOL注释文件 ---
    print("\n--- 任务 4.1: 正在生成iTOL注释文件... ---")
    
    def calc_score(motif, ref_motif):
        blosum62 = substitution_matrices.load("BLOSUM62")
        gap_penalty = -5
        score = 0
        if not isinstance(motif, str): return None
        for aa1, aa2 in zip(motif, ref_motif):
            if aa1 == '-' or aa2 == '-':
                score += gap_penalty; continue
            try: score += blosum62[aa1, aa2]
            except KeyError: score += -1
        return score

    df_valid = df.dropna(subset=['Constellation_Motif']).copy()
    df_valid['SCORE'] = df_valid['Constellation_Motif'].apply(lambda m: calc_score(m, config.REFERENCE_MOTIF_ITOL))
    df_valid.dropna(subset=['SCORE'], inplace=True)

    cmap = matplotlib.colormaps.get_cmap('coolwarm')
    min_score, max_score = df_valid['SCORE'].min(), df_valid['SCORE'].max()
    norm = mcolors.Normalize(vmin=min_score, vmax=max_score)
    df_valid['COLOR'] = df_valid['SCORE'].apply(lambda s: mcolors.to_hex(cmap(norm(s))))

    with open(fm.itol_motif_colors, 'w', encoding='utf-8') as f:
        f.write("DATASET_COLORSTRIP\nSEPARATOR COMMA\nDATASET_LABEL,Motif_BLOSUM_Score\n")
        f.write("LEGEND_TITLE,Similarity to Ref. Motif (BLOSUM62)\n")
        legend_scores = [min_score, (min_score + 0) / 2, 0, (max_score + 0) / 2, max_score]
        legend_labels = [f"{s:.1f}" for s in legend_scores]
        legend_colors = [mcolors.to_hex(cmap(norm(s))) for s in legend_scores]
        f.write(f"LEGEND_SHAPES,{','.join(['1']*5)}\n")
        f.write(f"LEGEND_COLORS,{','.join(legend_colors)}\n")
        f.write(f"LEGEND_LABELS,{','.join(legend_labels)}\n")
        f.write("DATA\n")
        for _, row in df_valid.iterrows():
            f.write(f"{row['SPECIES']},{row['COLOR']}\n")
    print(f"  - iTOL基序颜色文件已生成: {fm.itol_motif_colors}")

    with open(fm.itol_sectors, 'w', encoding='utf-8') as f:
        f.write("DATASET_COLORSTRIP\nSEPARATOR COMMA\nDATASET_LABEL,Taxonomic_Clades\nSTRIP_WIDTH,50\n")
        legend_labels = ','.join(config.SECTOR_DEFINITIONS.keys())
        legend_colors = ','.join([v[2] for v in config.SECTOR_DEFINITIONS.values()])
        f.write(f"LEGEND_TITLE,Major Clades\n")
        f.write(f"LEGEND_SHAPES,{','.join(['1']*len(config.SECTOR_DEFINITIONS))}\n")
        f.write(f"LEGEND_COLORS,{legend_colors}\n")
        f.write(f"LEGEND_LABELS,{legend_labels}\n")
        f.write("DATA\n")
        for _, row in df.iterrows():
            assigned_color = None
            for _, (rank, name, color) in config.SECTOR_DEFINITIONS.items():
                if rank in row and pd.notna(row[rank]) and row[rank] == name:
                    assigned_color = color
                    break
            if assigned_color:
                f.write(f"{row['SPECIES']},{assigned_color}\n")
    print(f"  - iTOL物종扇区文件已生成: {fm.itol_sectors}")

    # --- 任务 4.2: 生成交互式Treemap图表 ---
    print("\n--- 任务 4.2: 正在生成交互式Treemap HTML图表... ---")
    
    ranks = ['kingdom', 'phylum', 'class', 'order']
    df_plot_ready = df.copy()
    df_plot_ready[ranks] = df_plot_ready[ranks].fillna('Unknown')
    plot_data = df_plot_ready.groupby(ranks + ['Constellation_Motif']).size().reset_index(name='count')
    color_mapping_data = df_valid[['Constellation_Motif', 'SCORE']].drop_duplicates()
    plot_data = pd.merge(plot_data, color_mapping_data, on='Constellation_Motif', how='left')
    plot_data = plot_data[plot_data['kingdom'] != 'Unknown']
    plot_data.dropna(subset=['SCORE'], inplace=True)

    fig = px.treemap(
        plot_data,
        path=[px.Constant("All Eukaryotes"), 'kingdom', 'phylum', 'class', 'Constellation_Motif'],
        values='count', color='SCORE', color_continuous_scale='RdBu_r',
        hover_data={'count': True, 'SCORE': ':.1f'}, custom_data=['Constellation_Motif']
    )
    fig.update_traces(hovertemplate='<b>%{customdata[0]}</b><br>Kingdom: %{parent}<br>Count: %{value}<br>BLOSUM62 Score: %{color:.1f}')
    fig.update_layout(
        title_text='<b>Nicastrin功能星座的谱系分布与进化距离</b><br><i>矩形大小代表物种数量, 颜色代表与人类基序的相似性得分</i>',
        coloraxis_colorbar_title_text='BLOSUM62 Score'
    )
    fig.write_html(fm.interactive_treemap)
    print(f"  - 交互式Treemap图表已保存至: {fm.interactive_treemap}")