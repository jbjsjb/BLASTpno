#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pyrodigal
from Bio import SeqIO

def run_annotation(cfg, logger, checkpoint):

    if checkpoint.done("annotation"):
        logger.info("Annotation skipped (checkpoint)")
        return

    out_dir = cfg.annotation_dir
    out_dir.mkdir(exist_ok=True)

    genomes = list(cfg.genomes.glob("*.fna")) + \
              list(cfg.genomes.glob("*.fa")) + \
              list(cfg.genomes.glob("*.fasta"))

    if len(genomes) == 0:
        raise ValueError("No genomes found")
        
    orf_finder = pyrodigal.GeneFinder(meta=True)

    for g in genomes:
        sample = g.stem
        sample_out = out_dir / sample
        sample_out.mkdir(exist_ok=True)
        
        # 增加三种输出文件的路径定义
        faa_out = sample_out / f"{sample}.faa"  # 蛋白质序列
        ffn_out = sample_out / f"{sample}.ffn"  # 基因序列(核苷酸)
        gff_out = sample_out / f"{sample}.gff"  # 位置坐标文件

        logger.info(f"Pyrodigal predicting genes for: {sample}")
        
        records = list(SeqIO.parse(g, "fasta"))
        gene_count = 0
        
        # 同时打开三个文件进行写入
        with open(faa_out, "w") as f_faa, \
             open(ffn_out, "w") as f_ffn, \
             open(gff_out, "w") as f_gff:
             
            # 写入 GFF 文件的标准表头
            f_gff.write("##gff-version 3\n")

            for record in records:
                # record.id 是原始基因组的 contig 名字，GFF 需要用它来定位
                for gene in orf_finder.find_genes(str(record.seq)):
                    gene_count += 1
                    # 构造统一的 ID，保证 .faa, .ffn, .gff 三者完全互通
                    gene_id = f"{sample}_{gene_count}"
                    
                    # 1. 写入蛋白序列
                    f_faa.write(f">{gene_id}\n{gene.translate()}\n")
                    
                    # 2. 写入基因核苷酸序列
                    f_ffn.write(f">{gene_id}\n{gene.sequence()}\n")
                    
                    # 3. 构造并写入 GFF 行
                    strand = "+" if gene.strand == 1 else "-"
                    # GFF 格式: seqid, source, type, start, end, score, strand, phase, attributes
                    gff_line = f"{record.id}\tPyrodigal\tCDS\t{gene.begin}\t{gene.end}\t.\t{strand}\t0\tID={gene_id};\n"
                    f_gff.write(gff_line)
                    
        logger.info(f"Found {gene_count} genes (FAA, FFN, GFF) in {sample}")

    checkpoint.mark("annotation")