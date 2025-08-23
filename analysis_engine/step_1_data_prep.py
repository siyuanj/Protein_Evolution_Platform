# analysis_engine/step_1_data_prep.py
import os
import re
import csv
from collections import defaultdict
import subprocess

# --- [ 公共函数 ] ---
def print_header(title):
    print("\n" + "="*80)
    print(f"--- {title} ---")
    print("="*80)

def execute_command(command, description):
    print(f"正在执行: {description}...")
    print(f"命令行: {command}")
    try:
        result = subprocess.run(command, shell=True, check=True, text=True, capture_output=True)
        print(f"成功完成: {description}。")
    except subprocess.CalledProcessError as e:
        print(f"错误: {description} 失败！")
        print(f"错误码: {e.returncode}")
        print(f"错误信息:\n{e.stderr}")
        exit()

# --- [ 模块 1 的函数 ] ---
def run_cleaning(fm, config):
    print_header("步骤 1.2: 清理与规范化原始FASTA文件 (v1.1 - 修正版)")
    if not os.path.exists(fm.raw_fasta):
        print(f"错误：找不到原始输入文件 '{fm.raw_fasta}'！"); exit()
    species_counter = defaultdict(int)
    mapping_data = []
    with open(fm.cleaned_fasta, 'w', encoding='utf-8') as fa_out, open(fm.id_map_csv, 'w', encoding='utf-8', newline='') as csv_out:
        csv_writer = csv.writer(csv_out)
        csv_writer.writerow(['Normalized_ID', 'Species_Name', 'Original_Header'])
        header, seq_parts, count = None, [], 0
        with open(fm.raw_fasta, 'r', encoding='utf-8') as fa_in:
            for line in fa_in:
                line = line.strip()
                if not line: continue
                if line.startswith('>'):
                    if header:
                        seq = "".join(seq_parts).replace(" ", "")
                        match = re.search(r'\[(.*?)\]', header)
                        s_name = match.group(1).strip() if match else "Unknown_Species"
                        
                        # --- 【核心修正】---
                        # 1. 先用一个更宽容的正则移除真正的非法字符，但保留空格(\s)
                        temp_safe_name = re.sub(r'[^a-zA-Z0-9_.\s]', '', s_name)
                        # 2. 然后，再将所有空格替换为下划线
                        safe_name = temp_safe_name.replace(' ', '_')
                        
                        species_counter[safe_name] += 1
                        norm_id = f"{safe_name}_{species_counter[safe_name]}"
                        fa_out.write(f">{norm_id}\n")
                        for i in range(0, len(seq), 60): fa_out.write(seq[i:i+60] + '\n')
                        mapping_data.append([norm_id, s_name, header])
                        count += 1
                    header, seq_parts = line, []
                else:
                    seq_parts.append(line)
            if header:
                seq = "".join(seq_parts).replace(" ", "")
                match = re.search(r'\[(.*?)\]', header)
                s_name = match.group(1).strip() if match else "Unknown_Species"
                
                # --- 【核心修正】(同样应用于最后一条序列) ---
                temp_safe_name = re.sub(r'[^a-zA-Z0-9_.\s]', '', s_name)
                safe_name = temp_safe_name.replace(' ', '_')

                species_counter[safe_name] += 1
                norm_id = f"{safe_name}_{species_counter[safe_name]}"
                fa_out.write(f">{norm_id}\n")
                for i in range(0, len(seq), 60): fa_out.write(seq[i:i+60] + '\n')
                mapping_data.append([norm_id, s_name, header])
                count += 1
        csv_writer.writerows(mapping_data)
    print(f"成功处理 {count} 条序列。")
    print(f"输出文件:\n  - {fm.cleaned_fasta}\n  - {fm.id_map_csv}")

def run_cdhit(fm, config):
    print_header("步骤 1.4: 使用CD-HIT去除冗余序列")
    command = f"cd-hit -i {fm.cleaned_fasta} -o {fm.cdhit_fasta} -c {config.CDHIT_CUTOFF}"
    execute_command(command, "使用CD-HIT去除冗余序列")