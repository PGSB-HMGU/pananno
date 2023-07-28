# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re, glob
from snakemake.utils import min_version
min_version("6.0")

BLASTFASTA = config['REFPROT']['sprot_plants']


WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{genotype}/stringtie.mix.gtf",genotype = config['ISOSEQ']),
        expand("{genotype}/{genotype}.transcripts.mik.tbl", genotype = config['RNASEQ']),
        expand("{genotype}/configuration.transcripts.mik.yaml", genotype = config['RNASEQ']),
        expand("{genotype}/mikado_transcripts.prepared.gtf", genotype = config['RNASEQ']),
        expand("{genotype}/mikado_transcripts.prepared.fasta", genotype = config['RNASEQ']),
        expand("{genotype}/mikado_transcripts.orfs.gff", genotype = config['RNASEQ']),
        expand("{genotype}/blast_sensitive.mikado_transcripts.tsv.gz", genotype =  config['RNASEQ']),
        expand("{genotype}/mikado_transcripts.db", genotype =  config['RNASEQ']),
        expand("{genotype}/mikado_transcripts.monoloci.gff3",genotype =  config['RNASEQ']),
        expand("{genotype}/mikado_transcripts.loci.gff3",genotype =  config['RNASEQ']),

# assembling transcripts
rule stringtie_mixed:
    input:
        bam_sr = "{genotype}/allsamples.bam",
#         
    output:
        gtf = "{genotype}/stringtie.mix.gtf",
    params:
        job_name = "stringtie_mixed",
        bam_lr = "{genotype}/allsamples.lr.bam",
        loge = "logs/{genotype}.stringtie.mix.log.e",
        logo = "logs/{genotype}.stringtie.mix.log.o",
    threads: 8
    resources:
        MB = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480
    message:
        "Assembling transcripts from long-read and short-reads: {wildcards.genotype}"
    log:
        "logs/{genotype}.stringtie.mix.log"
    run:
        print(wildcards.genotype)
        print(config['ISOSEQ'].keys())
        if wildcards.genotype in config['ISOSEQ'].keys():
            shell("stringtie  "
            "--mix "
            "-m 150 "
            "-t "
            "-f 0.3 "
            "-p {resources.threads} "
            "{input.bam_sr} "
            "{params.bam_lr} "
            "-o {output.gtf}")
        else:
            shell("cp "
            "{wildcards.genotype}/stringtie.merged.gtf "
            "{output.gtf}")

rule write_tbl:
    input:
#         trg = lambda wildcards: config['RNASEQ'],
        gtf = "{genotype}/stringtie.mix.gtf",
    output:
        tbl = "{genotype}/{genotype}.transcripts.mik.tbl",
    params:
        job_name = "write_table",
        gtf = "{genotype}/stringtie.merged.gtf",
        logo = "logs/{genotype}.transcripts_mik.write_tbl.log.o",
        loge = "logs/{genotype}.transcripts_mik.write_tbl.log.e",
    threads: 1
    resources:
        MB = 2000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 60        
    message:
        "writing input table off"
    log:
        "logs/{genotype}.transcripts_mik.write_tbl.log"
    run:
        with open(output.tbl, "w") as fout:
                print(input.gtf,"st","True","1","False","True","True",sep='\t',file=fout)            


rule configure:
    input:
        lst = "{genotype}/{genotype}.transcripts.mik.tbl",
        genome = "{genotype}/{genotype}.fa",
        junc = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        yaml = "{genotype}/configuration.transcripts.mik.yaml"
    params:
        job_name = "configure",
        mode = "permissive",
        score = "plant.yaml",
        bt = BLASTFASTA,
        loge = "logs/{genotype}.mikado.transcripts_mik.config.log.e",
        logo = "logs/{genotype}.mikado.transcripts_mik.config.log.o",
        outdir = "{genotype}",
        threads = 1
    threads: 1
    resources:
        MB = 2000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 60        
    message:
        "Configuring mikado "
    log:
        "logs/{genotype}.mikado.transcripts_mik.config.log"
    shell:
        "mikado "
        "configure "
        "--list {input.lst} "
        "--reference {input.genome} "
        "--mode {params.mode} "
        "--scoring {params.score} "
        "--copy-scoring {params.score} "
        "-bt {params.bt} "
        "--junctions {input.junc} "
        "-od {params.outdir} "
        "{output.yaml}"



rule prepare:
    input:
        yaml = "{genotype}/configuration.transcripts.mik.yaml",
    output:
        gtf = "{genotype}/mikado_transcripts.prepared.gtf",
        fasta = "{genotype}/mikado_transcripts.prepared.fasta",
        log = "{genotype}/prepare.log"
    params:
        job_name = "prepare",
        loge = "logs/mikado.transcripts_mik.prepare.log.e",
        logo = "logs/mikado.transcripts_mik.prepare.log.o",
        threads = 8
    threads: 8
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480        
    message:
        "Preparing mikado "
    log:
        "logs/{genotype}.mikado.transcripts_mik.prepare.log"
    shell:
        "mikado "
        "prepare "
        "-p {resources.threads} "
        "--out {output.gtf} "
        "--out_fasta {output.fasta} "
        "--json-conf {input.yaml}"

rule prodigal:
    input:
        fasta = "{genotype}/mikado_transcripts.prepared.fasta",
    output:
        orfs = "{genotype}/mikado_transcripts.orfs.gff",
    params:
        job_name = "prodigal",
        threads = 1,
        logo = "logs/{genotype}.prodigal.log.o",
        loge = "logs/{genotype}.prodigal.log.e",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480        
    message:
        "identifing ORFs"
    log:
        "logs/{genotype}.prodigal.log"
    shell:
        "prodigal "
        "-i {input.fasta} "
        "-g 1 "
        "-o {output.orfs} "
        "-f gff "


rule diamond:
    input:
        fasta = "{genotype}/mikado_transcripts.prepared.fasta"
    output:
        blx = "{genotype}/blast_sensitive.mikado_transcripts.tsv.gz"
    params:
        job_name = "blofelding",
        DB = BLASTFASTA,
        threads = 16,
        logo = "logs/{genotype}.blofelding.log.o",
        loge = "logs/{genotype}.blofelding.log.e",
    threads: 16
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 16,
        threads = 16,
        time = 480        
    message:
        "blofelding"
    log:
        "logs/{genotype}.blofelding.log"
    shell:
        "diamond "
        "blastx "
        "--threads {resources.threads} "
        "--query {input.fasta} "
        "--outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore ppos btop "
        "--max-target-seqs 10 "
        "--matrix blosum62 "
        "--evalue 1.0e-03 "
        "--db {params.DB}.dmnd "
        "--salltitles "
        "--sensitive "
        "--compress 1 "
        "--out {output.blx} "


rule serialise:
    input:
         blx = "{genotype}/blast_sensitive.mikado_transcripts.tsv.gz",
         orfs = "{genotype}/mikado_transcripts.orfs.gff",
         yaml = "{genotype}/configuration.transcripts.mik.yaml",
         fasta = "{genotype}/mikado_transcripts.prepared.fasta",
         gtf = "{genotype}/mikado_transcripts.prepared.gtf",
         junc = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        db = "{genotype}/mikado_transcripts.db",
    params:
        job_name = "serialise",
        loge = "logs/mikado.transcripts_mik.serialise.log.e",
        logo = "logs/mikado.transcripts_mik.serialise.log.o",
        threads = 8,
        blastdb = BLASTFASTA,
    threads: 8
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480        
    message:
        "mikado serialise"
    log:
        "logs/{genotype}.mikado.transcripts_mik.serialise.log"
    shell:
        "mikado "
        "serialise "
        "-p {params.threads} "
        " --json-conf {input.yaml} "
        "--tsv {input.blx} "
        "--orfs {input.orfs} "
        "--transcripts {input.fasta} "
        "--blast_targets {params.blastdb} "
        "--junctions {input.junc} "
        "{wildcards.genotype}/mikado_transcripts.db "

rule pick:
    input:
         yaml = "{genotype}/configuration.transcripts.mik.yaml",
         db = "{genotype}/mikado_transcripts.db",
    output:
        loci = "{genotype}/mikado_transcripts.loci.gff3",
        mono = "{genotype}/mikado_transcripts.monoloci.gff3",
    params:
        job_name = "picking",
        loge = "logs/mikado.transcripts_mik.pick.log.e",
        logo = "logs/mikado.transcripts_mik.pick.log.o",
        threads = 8,
        mono = "mikado_transcripts.monoloci.gff3",
        loci = "mikado_transcripts.loci.gff3",
        outdir = "{genotype}",
    threads: 8
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480        
    message:
        "mikado picking "
    log:
        "logs/{genotype}.mikado.transcripts_mik.pick.log"
    shell:
        "mikado "
        "pick "
        "-p {params.threads} "
        " --json-conf {input.yaml} "
        "-db {input.db} "
        "--monoloci-out {params.mono} "
        "--loci-out {params.loci} "
        "-od {params.outdir} "

