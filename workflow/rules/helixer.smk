# submit to cluster: --reason --cluster "sbatch -p {resources.partition} --qos {resources.qos} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 0 --latency-wait 120  --max-jobs-per-second 10 --max-status-checks-per-second 10
# submit to gpu: --reason --cluster "sbatch -p {resources.partition} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.mem_mb} --qos {resources.qos} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --max-jobs-per-second 10 --max-status-checks-per-second 10 --keep-going
# Version: master


from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import os, re, glob, csv
from collections import defaultdict
from snakemake.utils import min_version

# module makeProject:
#     snakefile:
#         # here, it is also possible to provide a plain raw URL like "https://github.com/snakemake-workflows/dna-seq-gatk-variant-calling/raw/v2.0.1/workflow/Snakefile"
#         # "make_project2.smk"
#         "/home/pgsb/thomas.lux/workbench/pananno/workflow/rules/make_project2.smk"
#     config: config

# # use rule * from makeProject as makeProject_*

# use rule split_genome from makeProject as makeProject_split_genome
# use rule decompres from makeProject as makeProject_decompres


min_version("6.0")



def aggregate_helixer(wildcards):
    checkpoint_output = checkpoints.split_genome.get(**wildcards).output[0]
    file_names = []
    for line in open(checkpoint_output).readlines():
        l = line.split("\t")
        filename = l[0].split('/')
        genotype = filename[0]
        chromosome = filename[2].split('.')[0]
        file_names.append(f'{genotype}/helixer/{genotype}.{chromosome}.helixer.gff')
    return file_names

WRK_DIR = os.getcwd()

rule all:
    input:
        # expand("{genotype}/genome_chunks/contigs.fa", genotype=config['GENOME']),
        expand("{genotype}/{genotype}.lengths", genotype = config['GENOME']),
        expand("{genotype}/{genotype}.helixer.combined.gff3", genotype = config['GENOME']),
        expand("{genotype}/{genotype}.helixer.combined.cds.fa", genotype = config['GENOME']),
        expand("{genotype}/{genotype}.helixer.combined.aa.fa", genotype = config['GENOME']),


# Write lengths of genome to file
checkpoint split_genome:
    input:
        # genome = lambda wildcards: config['GENOME'][wildcards.genotype]
        genome = "{genotype}/{genotype}.fa",
        # genome="{genotype}/{genotype}.fa",
    output:
        lengths="{genotype}/{genotype}.lengths",
        contigs="{genotype}/genome_chunks/contigs.fa"
    params:
        job_name="split_genome",
        loge="logs/{genotype}.splitgenome.log.e",
        logo="logs/{genotype}.splitgenome.log.o",
    threads: 1
    resources:
        mem_mb=32000,
        nodes=1,
        partition='cpu_p',
        qos="cpu_normal",
        XTRA="",
        load=1,
        threads=1,
        time=480,
    message:
        "Splitting genome into chunks"
    log:
        "logs/{genotype}.splitgenome.log"
    run:
        shell("mkdir -p {wildcards.genotype}/genome_chunks")

        with open(f"{wildcards.genotype}/{wildcards.genotype}.lengths", "a") as length_file:
            for current_seq in SeqIO.parse(input.genome, "fasta"):
                seq_id = current_seq.id
                seq_length = len(current_seq.seq)

                if seq_length >= 500001:
                    with open(f"{wildcards.genotype}/genome_chunks/{seq_id}.fa", "w") as out:
                        print(f">{seq_id}\n{current_seq.seq}", file=out)
                    print(f"{wildcards.genotype}/genome_chunks/{seq_id}.fa\t1\t{seq_length}", file=length_file)
                else:
                    with open(f"{wildcards.genotype}/genome_chunks/contigs.fa", "a") as out:
                        print(f">{seq_id}\n{current_seq.seq}", file=out)

# Run Helixer on genome partitions
rule run_helixer:
    input:
        fasta="{genotype}/genome_chunks/{chrom}.fa",
    output:
        outfile="{genotype}/helixer/{genotype}.{chrom}.helixer.gff",
    params:
        job_name="helixer",
        species= "{genotype}",
        lineage="land_plant",
        threshold="0.9",
        threads=4,
        loge="logs/{genotype}.{chrom}.helixer.log.e",
        logo="logs/{genotype}.{chrom}.helixer.log.o",
    threads: 4
    resources:
        mem_mb=64000,
        nodes=1,
        partition='gpu_p',
        qos="gpu_normal",
        XTRA="--gres=gpu:1",
        load=4,
        threads=4,
        time=480,
    message:
        "Running Helixer gene prediction"
    log:
        "logs/{genotype}.{chrom}.helixer.log"
    shell:
        "Helixer.py "
        "--lineage {params.lineage} "
        "--fasta-path {input.fasta} "
        "--gff-output-path {wildcards.genotype}/helixer/{wildcards.genotype}.{wildcards.chrom}.helixer.gff "
        "--peak-threshold {params.threshold} "
        "--species {params.species} "

# combine augustus runs
rule combine_helixer:
    input:
        gffs  = aggregate_helixer,
        # gff = "{genotype}/{genotype}.{chrom}.helixer.gff",
    output:
        gff = "{genotype}/{genotype}.helixer.combined.gff3",
    params:
        job_name = "combining",
        threads = 1,
        loge = "logs/{genotype}.helixer_combine.log.e",
        logo = "logs/{genotype}.helixer_combine.log.o",
    threads: 1
    resources:
        mem_mb = 32000,
        nodes = 1,
        partition = "cpu_p",
        qos = 'cpu_normal',
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Combining augustus outputs"
    log:
        "logs/{genotype}.helixer_combine.log",
    shell:
        "cat {input.gffs} > {output.gff}"


rule write_cds:
    input:
         gff = "{genotype}/{genotype}.helixer.combined.gff3",
         genome = "{genotype}/{genotype}.fa",
    output:
        cds = "{genotype}/{genotype}.helixer.combined.cds.fa",
    params:
        job_name = "write_cds",
        loge = "logs/helixer.write_cds.log.e",
        logo = "logs/helixer.write_cds.log.o",
        threads = 1,
    threads: 1
    resources:
        mem_mb = 32000,
        nodes = 1,
        partition = "cpu_p",
        qos = 'cpu_normal',
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,     
    message:
        "writing cds "
    log:
        "logs/{genotype}.helixer.write_cds.log"
    shell:
        "gffread "
        "-g {input.genome} "
        "{input.gff} "
        "-x {output.cds} "


rule write_proteins:
    input:
        cds = "{genotype}/{genotype}.helixer.combined.cds.fa",
    output:
        prot = "{genotype}/{genotype}.helixer.combined.aa.fa",
    params:
        job_name = "write_cds",
        loge = "logs/helixer.write_prot.log.e",
        logo = "logs/helixer.write_prot.log.o",
        threads = 1,
    threads: 1
    resources:
        mem_mb = 32000,
        nodes = 1,
        partition = "cpu_p",
        qos = 'cpu_normal',
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,          
    message:
        "writing protein"
    log:
        "logs/{genotype}.helixer.write_aa.log"
    run:
        with open(output.prot, "w") as outfile:
            for record in SeqIO.parse(input.cds, "fasta"):
                if len(str(record.seq)) % 3 == 0:
                    tmprecord = SeqRecord(record.seq.translate(), id=record.id, description="")
                    SeqIO.write(tmprecord, outfile, "fasta")
