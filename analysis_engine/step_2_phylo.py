# analysis_engine/step_2_phylo.py
import subprocess
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
from .step_1_data_prep import print_header, execute_command

def run_mafft(fm, config):
    print_header("步骤 2.1: 使用MAFFT进行多序列比对")
    command = f"mafft --auto --thread {config.CPU_THREADS} {fm.cdhit_fasta} > {fm.aligned_fasta}"
    execute_command(command, "使用MAFFT(快速模式)进行多序列比对")

def run_qc_filter(fm, config):
    print_header("步骤 2.1.5: 基于关键残基的对齐后质控")
    try:
        alignment = AlignIO.read(fm.aligned_fasta, "fasta")
    except FileNotFoundError:
        print(f"错误: 找不到比对文件 '{fm.aligned_fasta}'！"); exit()
    
    ref_rec = next((r for r in alignment if r.id == config.REFERENCE_ID), None)
    if not ref_rec:
        print(f"错误: 在比对文件中找不到参考序列ID '{config.REFERENCE_ID}'！"); exit()

    key_columns = []
    for pos in config.KEY_RESIDUE_POSITIONS:
        aa_count, col = 0, -1
        for i, char in enumerate(ref_rec.seq):
            if char != '-': aa_count += 1
            if aa_count == pos: col = i; break
        if col == -1:
            print(f"错误: 无法在参考序列中定位到第 {pos} 个氨基酸！"); exit()
        key_columns.append(col)
    
    print(f"成功定位! 关键残基位置 {config.KEY_RESIDUE_POSITIONS} 对应比对列: {[c + 1 for c in key_columns]}")

    kept_records = [rec for rec in alignment if sum(1 for col in key_columns if rec.seq[col] != '-') > config.MIN_ALIGNED_CHARS_QC]
    
    filtered_alignment = MultipleSeqAlignment(kept_records)
    AlignIO.write(filtered_alignment, fm.qc_filtered_fasta, "fasta")
    print(f"质控完成: 共保留 {len(kept_records)} / {len(alignment)} 条序列。")
    print(f"输出文件: {fm.qc_filtered_fasta}")

def run_trimal(fm, config):
    print_header("步骤 2.2: 使用Trimal修剪比对文件")
    command = f"trimal -in {fm.qc_filtered_fasta} -out {fm.trimmed_fasta} -gappyout"
    execute_command(command, "使用Trimal修剪比对文件")

def run_iqtree(fm, config):
    print_header("步骤 2.3: 使用IQ-TREE构建进化树")
    command = (
        f"iqtree -s {fm.trimmed_fasta} "
        f"-o {config.OUTGROUP_IDS} "
        f"-m {config.IQTREE_MODEL} "
        f"-bb {config.IQTREE_UFBOOT_REPS} "
        f"-alrt {config.IQTREE_UFBOOT_REPS} "
        f"-nt {config.CPU_THREADS} "
        f"-pre {config.PROJECT_NAME}" # 使用项目名作为前缀
    )
    # IQ-TREE的输出文件会带有前缀，我们需要找到.treefile
    # 注意：这里的 Filenames 类需要更新以处理IQ-TREE的输出
    execute_command(command, "使用IQ-TREE构建进化树")