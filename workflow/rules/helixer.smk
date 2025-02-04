# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# submit to gpu: --reason --cluster "sbatch -p {resources.partition} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} --qos {resources.Q}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os, re, glob, csv
from collections import defaultdict
from snakemake.utils import min_version

min_version("6.0")

WRK_DIR = os.getcwd()

rule all:
    input:
        expand("{genotype}/genome_chunks/contigs.fa", genotype=config['GENOME']),
        expand("{genotype}/{genotype}.lengths", genotype = config['GENOME']),
        # expand("{genotype}/{genotype}.helixer.gff", genotype=config['GENOME']), 

# Write lengths of genome to file
rule split_genome:
    input:
        genome="{genotype}/{genotype}.fa",
    output:
        lengths="{genotype}/{genotype}.lengths",
        contigs="{genotype}/genome_chunks/contigs.fa"
    params:
        job_name="split_genome",
        loge="logs/{genotype}.splitgenome.log.e",
        logo="logs/{genotype}.splitgenome.log.o",
    threads: 1
    resources:
        MB=32000,
        nodes=1,
        partition='cpu_p',
        Q="cpu_normal",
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
        outfile="{genotype}/{genotype}.{chrom}.helixer.gff",
    params:
        job_name="helixer",
        species=lambda wildcards: config['SPECIES'][wildcards.genotype],
        lineage="land_plant",
        threshold="0.9",
        threads=4,
        loge="logs/{genotype}.{chrom}.helixer.log.e",
        logo="logs/{genotype}.{chrom}.helixer.log.o",
    threads: 4
    resources:
        MB=64000,
        nodes=1,
        partition='gpu_p',
        Q="gpu_normal",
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
        "--gff-output-path {output.outfile} "
        "--peak-threshold {params.threshold} "
        "--species {params.species}"
