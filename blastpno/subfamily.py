#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import subprocess
import pandas as pd
from pathlib import Path
from itertools import combinations
from Bio import SeqIO
from tqdm import tqdm
from concurrent.futures import ThreadPoolExecutor, as_completed

# 提取比对序列差异位置的辅助函数
def find_differences(seq1, seq2):
    diffs = []
    for i, (c1, c2) in enumerate(zip(seq1, seq2)):
        if c1 != c2:
            diffs.append((i + 1, c1, c2))
    return diffs

# 根据比对后的序列计算两两一致性 (Identity %)
def calc_alignment_identity(seq1, seq2):
    total = 0
    matches = 0
    for c1, c2 in zip(seq1, seq2):
        if c1 == '-' and c2 == '-':
            continue
        total += 1
        if c1 == c2:
            matches += 1
    return (matches / total * 100) if total > 0 else 100.0

# 干净利落地解析 MMseqs2 返回的 Header 描述
def clean_header_text(header):
    if pd.isna(header) or str(header).strip() == "": 
        return "Hypothetical protein (No match)"
    header_str = str(header)
    # 针对 Swiss-Prot 格式切除 OS=... 等杂质
    if " OS=" in header_str:
        header_str = header_str.split(" OS=")[0]
    # 切除可能残存的本地 ID 前缀
    parts = header_str.split(" ", 1)
    if len(parts) > 1:
        return parts[1].strip()
    return header_str

# 核心函数：处理单个家族的微观比对与特征提取
def process_cluster(clu, members, clu_dir, all_faa, all_ffn):
    unaligned_faa = clu_dir / "unaligned.faa"
    unaligned_ffn = clu_dir / "unaligned.ffn"
    aligned_faa = clu_dir / "aligned.faa"
    aligned_ffn = clu_dir / "aligned.ffn"
    
    # 1. 写入未比对文件 (此时 ID 已天然带有 Strain| 前缀)
    with open(unaligned_faa, "w") as f_faa, open(unaligned_ffn, "w") as f_ffn:
        for m in members:
            f_faa.write(f">{m}\n{all_faa.get(m, '')}\n")
            f_ffn.write(f">{m}\n{all_ffn.get(m, '')}\n")
            
    # 2. 调用 mafft 进行核心比对
    subprocess.run(f"mafft --auto --quiet --thread 1 {unaligned_faa} > {aligned_faa}", shell=True, check=True)
    subprocess.run(f"mafft --auto --quiet --thread 1 {unaligned_ffn} > {aligned_ffn}", shell=True, check=True)
    
    # 3. 读取比对结果
    aln_faa_dict = {rec.id: str(rec.seq) for rec in SeqIO.parse(aligned_faa, "fasta")}
    aln_ffn_dict = {rec.id: str(rec.seq) for rec in SeqIO.parse(aligned_ffn, "fasta")}
    
    max_aa_diff = 0
    max_nt_diff = 0
    min_identity = 100.0
    sum_identity = 0.0
    pairwise_count = 0
    
    most_divergent_pair = "None"
    cluster_edges = [] # 收集当前家族的所有边数据
    
    # 4. 家族内部两两比对循环
    for p1, p2 in combinations(members, 2):
        seq1_aa, seq2_aa = aln_faa_dict.get(p1, ""), aln_faa_dict.get(p2, "")
        seq1_nt, seq2_nt = aln_ffn_dict.get(p1, ""), aln_ffn_dict.get(p2, "")
        
        diffs_aa = find_differences(seq1_aa, seq2_aa) if seq1_aa and seq2_aa else []
        diffs_nt = find_differences(seq1_nt, seq2_nt) if seq1_nt and seq2_nt else []
        current_identity = calc_alignment_identity(seq1_aa, seq2_aa)
        
        # 统计特征累加
        if len(diffs_aa) > max_aa_diff: max_aa_diff = len(diffs_aa)
        if len(diffs_nt) > max_nt_diff: max_nt_diff = len(diffs_nt)
        
        sum_identity += current_identity
        pairwise_count += 1
        
        # 锁定分化极值与 Most_Divergent_Pair 外键
        if current_identity < min_identity:
            min_identity = current_identity
            most_divergent_pair = f"{p1}<->{p2}"
            
        # 存入微观边列表
        cluster_edges.append({
            "Cluster_ID": clu,
            "Protein_A": p1,
            "Protein_B": p2,
            "Identity (%)": round(current_identity, 2),
            "AA_Difference": len(diffs_aa),
            "NT_Difference": len(diffs_nt)
        })
        
    avg_identity = (sum_identity / pairwise_count) if pairwise_count > 0 else 100.0
    if most_divergent_pair == "None" and len(members) == 2:
        most_divergent_pair = f"{members[0]}<->{members[1]}"
        
    # 选定第一个作为代表蛋白并抓取其物理长度
    rep_protein = members[0]
    rep_len = len(all_faa.get(rep_protein, ''))
    
    summary_data = {
        "Cluster_ID": clu,
        "Cluster_Size": len(members),
        "Representative_Protein": rep_protein,
        "Rep_Length_AA": rep_len,
        "Members": ",".join(members),
        "Max_AA_Diff": max_aa_diff,
        "Max_NT_Diff": max_nt_diff,
        "Most_Divergent_Pair": most_divergent_pair,
        "Min_Identity_Pairwise": round(min_identity, 2),
        "Avg_Identity_Pairwise": round(avg_identity, 2)
    }
    
    return summary_data, cluster_edges

def run_subfamily(cfg, logger, checkpoint):
    if checkpoint.done("subfamily"):
        logger.info("Subfamily skipped (checkpoint)")
        return

    out_dir = cfg.subfamily_dir
    out_dir.mkdir(exist_ok=True)

    logger.info("Loading orthogroups from og.tsv...")
    og_df = pd.read_csv(cfg.og_table, sep="\t", header=None, names=["cluster", "protein"])
    cluster_sizes = og_df.groupby("cluster").size()
    valid_clusters = cluster_sizes[cluster_sizes >= 2].index.tolist()
    
    logger.info("Loading all FAA and FFN sequences into memory...")
    all_faa, all_ffn = {}, {}
    for f in cfg.annotation_dir.glob("*/*.faa"):
        for rec in SeqIO.parse(f, "fasta"): all_faa[rec.id] = str(rec.seq)
    for f in cfg.annotation_dir.glob("*/*.ffn"):
        for rec in SeqIO.parse(f, "fasta"): all_ffn[rec.id] = str(rec.seq)

    # ========================================================
    # 阶段 1: 满血并发处理家族比对与特征矩阵拍平
    # ========================================================
    logger.info(f"Processing {len(valid_clusters)} clusters with {cfg.threads} workers...")
    global_summaries = []
    global_edges = []
    reps_fasta_path = out_dir / "representatives.faa"

    with ThreadPoolExecutor(max_workers=cfg.threads) as executor:
        futures = []
        for clu in valid_clusters:
            members = og_df[og_df["cluster"] == clu]["protein"].tolist()
            clu_dir = out_dir / clu
            clu_dir.mkdir(exist_ok=True)
            futures.append(executor.submit(process_cluster, clu, members, clu_dir, all_faa, all_ffn))

        for future in tqdm(as_completed(futures), total=len(futures), desc="Aligning & Processing"):
            try:
                summary, edges = future.result()
                global_summaries.append(summary)
                global_edges.extend(edges)
            except Exception as e:
                logger.error(f"Cluster processing failed: {e}")

    summary_df = pd.DataFrame(global_summaries)
    
    # 写入代表序列文件，准备双库瀑布流鉴定
    with open(reps_fasta_path, "w") as f_reps:
        for rep_id in summary_df["Representative_Protein"]:
            f_reps.write(f">{rep_id}\n{all_faa.get(rep_id, '')}\n")

    # ========================================================
    # 阶段 2: 瀑布流双本地库极速鉴定 (Swiss-Prot + UniRef90)
    # ========================================================
    sprot_tsv = out_dir / "mmseqs_sprot.tsv"
    uniref_tsv = out_dir / "mmseqs_uniref90.tsv"
    tmp_dir = out_dir / "search_tmp"
    
    # 2.1 轰击高质量精选库 Swiss-Prot 提取核心功能
    logger.info("Waterfall Hit 1: Searching against Swiss-Prot for high-quality Function...")
    cmd_sprot = (
        f"mmseqs easy-search {reps_fasta_path} {cfg.annotation_db} {sprot_tsv} {tmp_dir} "
        f"--format-output 'query,theader' -e 0.001 --threads {cfg.threads} -v 1"
    )
    subprocess.run(cmd_sprot, shell=True, check=True)
    
    # 2.2 轰击全谱同源库 UniRef90 提取物理最近邻与三维质控指标
    logger.info("Waterfall Hit 2: Searching against UniRef90 for Closest Homolog & Evidence...")
    cmd_uniref = (
        f"mmseqs easy-search {reps_fasta_path} {cfg.homology_db} {uniref_tsv} {tmp_dir} "
        f"--format-output 'query,target,fident,qcov,evalue,theader' -e 0.001 --threads {cfg.threads} -v 1"
    )
    subprocess.run(cmd_uniref, shell=True, check=True)

    # ========================================================
    # 阶段 3: 关系型数据精密融合与双轨制表格输出
    # ========================================================
    logger.info("Integrating data into Knowledge Table and Edge List...")
    
    # 3.1 解析 Swiss-Prot 数据 (只留第一名，提取功能)
    if sprot_tsv.exists() and sprot_tsv.stat().st_size > 0:
        sprot_df = pd.read_csv(sprot_tsv, sep="\t", header=None, names=["query", "raw_header"])
        sprot_df = sprot_df.drop_duplicates(subset=["query"])
        sprot_df["Function"] = sprot_df["raw_header"].apply(clean_header_text)
        sprot_df = sprot_df[["query", "Function"]]
    else:
        sprot_df = pd.DataFrame(columns=["query", "Function"])
        
    # 3.2 解析 UniRef90 数据 (只留第一名，提取同源物、Identity、Coverage、E-value)
    if uniref_tsv.exists() and uniref_tsv.stat().st_size > 0:
        uniref_df = pd.read_csv(uniref_tsv, sep="\t", header=None, 
                                names=["query", "target", "fident", "qcov", "evalue", "theader"])
        uniref_df = uniref_df.drop_duplicates(subset=["query"])
        uniref_df["Closest_Homolog"] = uniref_df["theader"].apply(clean_header_text)
        uniref_df["DB_Identity (%)"] = uniref_df["fident"] * 100
        uniref_df["DB_Coverage (%)"] = uniref_df["qcov"] * 100
        uniref_df = uniref_df[["query", "Closest_Homolog", "DB_Identity (%)", "DB_Coverage (%)", "evalue"]]
        uniref_df.rename(columns={"evalue": "DB_Evalue"}, inplace=True)
    else:
        uniref_df = pd.DataFrame(columns=["query", "Closest_Homolog", "DB_Identity (%)", "DB_Coverage (%)", "DB_Evalue"])

    # 3.3 将特征矩阵与双库证据进行多表左连接 (Left Join)
    final_df = pd.merge(summary_df, sprot_df, left_on="Representative_Protein", right_on="query", how="left")
    final_df = pd.merge(final_df, uniref_df, left_on="Representative_Protein", right_on="query", how="left")
    
    # 3.4 空白字段兜底
    final_df["Function"] = final_df["Function"].fillna("Hypothetical protein (No match)")
    final_df["Closest_Homolog"] = final_df["Closest_Homolog"].fillna("None")
    final_df["DB_Identity (%)"] = final_df["DB_Identity (%)"].fillna(0.0).round(1)
    final_df["DB_Coverage (%)"] = final_df["DB_Coverage (%)"].fillna(0.0).round(1)
    final_df["DB_Evalue"] = final_df["DB_Evalue"].fillna("-")
    
    # 3.5 严格对齐你规划的 15 列终极 Schema
    ordered_columns = [
        "Cluster_ID", "Cluster_Size", "Representative_Protein", "Rep_Length_AA", "Members",
        "Max_AA_Diff", "Max_NT_Diff", "Most_Divergent_Pair", "Min_Identity_Pairwise", "Avg_Identity_Pairwise",
        "Function", "Closest_Homolog", "DB_Identity (%)", "DB_Coverage (%)", "DB_Evalue"
    ]
    final_df = final_df[ordered_columns]
    
    # 按变异潜力双重降序排序
    final_df = final_df.sort_values(by=["Max_AA_Diff", "Max_NT_Diff"], ascending=[False, False])
    
    # 3.6 输出轨道一：正交组知识总表
    summary_out = out_dir / "global_difference_summary.tsv"
    final_df.to_csv(summary_out, sep="\t", index=False)
    
    # 3.7 输出轨道二：微观图论边列表
    edges_out = out_dir / "cluster_pairwise_identity.tsv"
    if global_edges:
        edges_df = pd.DataFrame(global_edges)
        edges_df.to_csv(edges_out, sep="\t", index=False)
    else:
        pd.DataFrame(columns=["Cluster_ID", "Protein_A", "Protein_B", "Identity (%)", "AA_Difference", "NT_Difference"]).to_csv(edges_out, sep="\t", index=False)

    logger.info(f"💎 KNOWLEDGE TABLE SAVED: {summary_out}")
    logger.info(f"🕸️ EDGE LIST SAVED: {edges_out}")
    checkpoint.mark("subfamily")