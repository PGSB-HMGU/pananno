# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


import Bio.SeqIO
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import os,re, glob
from snakemake.utils import min_version
min_version("6.0")

BLASTFASTA = config['REFPROT']['uniref_plants_c50']
# BLASTFASTA = config['REFPROT']['sprot_plants']

def getStringtieAssemblies():
    file_list = []
    for i in config['RNASEQ']:
#         print(i)
        for x in config['RNASEQ'][i].keys():
            file_list.append(i+"/stringtie/"+x)
    return file_list






WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{genotype}/stringtie.merged.gtf", genotype = config['RNASEQ']),
        expand("{genotype}/stringtie.merged.junc_flt.gtf", genotype = config['RNASEQ']),

#         expand("{genotype}/transcripts/{genotype}.mikado.tbl", genotype = config['RNASEQ']),
#         expand("{genotype}/transcripts/{genotype}.mikado.config.yaml", genotype = config['RNASEQ']),
#         expand("{genotype}/transcripts/mikado_prepared.gtf", genotype = config['RNASEQ']),
#         expand("{genotype}/transcripts/mikado_prepared.fasta", genotype = config['RNASEQ']),
#         expand("{genotype}/transcripts/mikado_transcripts.orfs.gff", genotype = config['RNASEQ']),
#         expand("{genotype}/transcripts/blast_sensitive.mikado_transcripts.tsv.gz", genotype =  config['RNASEQ']),
#         expand("{genotype}/transcripts/mikado.db", genotype =  config['RNASEQ']),
#         expand("{genotype}/mikado_transcripts.monoloci.gff3",genotype =  config['RNASEQ']),
#         expand("{genotype}/mikado_transcripts.loci.gff3",genotype =  config['RNASEQ']),
#         expand("{genotype}/mikado_transcripts.loci.cds.fa",genotype =  config['RNASEQ']),
#         expand("{genotype}/mikado_transcripts.loci.aa.fa",genotype =  config['RNASEQ']),
# # 


# assembling stringtie transcripts
rule stringtie_star:
    input:
        bam = "{genotype}/star/{sample}_Aligned.sortedByCoord.out.bam",
    output:
        gtf = "{genotype}/stringtie/{sample}.stringtie.gtf",
#         dir = directory("{genotype}/stringtie")
    params:
        job_name = "stringtie",
        loge = "logs/{genotype}.{sample}.stringtie.log.e",
        logo = "logs/{genotype}.{sample}.stringtie.log.o",
    threads: 8
    resources:
        mem_mb = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480
    message:
        "Assembling transcripts {wildcards.genotype} {wildcards.sample} using stringtie @ {resources.threads} threads and {resources.mem_mb} MB"
    log:
        "logs/{genotype}.{sample}.stringtie.log"
    shell:
        "stringtie  "
        "-m 150 "
        "-t "
        "-f 0.3 "
        "-p {resources.threads} "
        "{input.bam} "
        "-o {output.gtf}"


def getStringtieMergeFiles():
    file_list = []
    for i in config['RNASEQ']:
        # print(i)
        if i not in config['ISOSEQ']:
            for x in config['RNASEQ'][i].keys():
                file_list.append(i+"/stringtie/"+x+".stringtie.gtf")
        else:
            file_list.append(i+"/allsamples.lr.bam")
    # print(file_list)
    return file_list


# merge stringtie assemblies
rule merge_stringtie:
    input:
        f1 = expand("{sample}",sample = getStringtieMergeFiles()),
        bam_sr = "{genotype}/allsamples.bam",
        junc = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        gtf = "{genotype}/stringtie.merged.gtf"
    params:
        job_name = "stringtie_merge",
        loge = "logs/{genotype}.stringtie_merge.log.e",
        logo = "logs/{genotype}.stringtie_merge.log.o",
        gtf = "{genotype}/stringtie",
        bam_lr = "{genotype}/allsamples.lr.bam"
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480
    message:
        "merging stringtie assemblies from {wildcards.genotype}"
    log:
        "logs/{genotype}.stringtie_merge.log"
    run:
#         print(input.f1)
#         print(wildcards.genotype)
#         print(config['ISOSEQ'].keys())
#         if {wildcards.genotype} not in config['ISOSEQ'].keys():
        files = glob.glob(params.gtf+"/*.gtf")
        # print(files)
        if wildcards.genotype not in config['ISOSEQ'].keys():
            shell("stringtie  "
            "--merge "
            "-o {output.gtf} "
            "{files} ")
        else:
            shell("stringtie  "
            "--mix "
            "-m 150 "
            "-t "
            "-f 0.3 "
            "-p {resources.threads} "
            "{input.bam_sr} "
            "{params.bam_lr} "
            "-o {output.gtf}")
#   
  
# run filter stringtie assemblies with portcullis splice junctions
rule portcullis_filter_stringtie:
    input:
        gtf = "{genotype}/stringtie.merged.gtf",
        bed = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        gtf = "{genotype}/stringtie.merged.junc_flt.gtf"
    params:
        job_name = "portcullis_flt",
        loge = "logs/{genotype}.flt_stringtie.log.e",
        logo = "logs/{genotype}.flt_stringtie.log.o",
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Filtering stringtie assemblies with portcullis junc {wildcards.genotype}"
    log:
        "logs/{genotype}.stringtie_flt.log"
    shell:
        "junctools "
        "gtf "
        "-j {input.bed} "
        "filter " 
        "{input.gtf} "
        "-o {output.gtf} "
#
rule write_tbl:
    input:
#         trg = lambda wildcards: config['RNASEQ'],
        gtf = "{genotype}/stringtie.merged.gtf",
    output:
        tbl = "{genotype}/transcripts/{genotype}.mikado.tbl",
    params:
        job_name = "write_table",
        gtf = "{genotype}/stringtie.merged.gtf",
        logo = "logs/{genotype}.transcripts_mik.write_tbl.log.o",
        loge = "logs/{genotype}.transcripts_mik.write_tbl.log.e",
    threads: 1
    resources:
        mem_mb = 2000,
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
# # 
# 
rule configure:
    input:
        lst = "{genotype}/transcripts/{genotype}.mikado.tbl",
        genome = "{genotype}/{genotype}.fa",
        junc = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        yaml = "{genotype}/transcripts/{genotype}.mikado.config.yaml"
    params:
        job_name = "configure",
        mode = "permissive",
        score = "plant.yaml",
        bt = BLASTFASTA,
        loge = "logs/{genotype}.mikado.transcripts_mik.config.log.e",
        logo = "logs/{genotype}.mikado.transcripts_mik.config.log.o",
        outdir = "{genotype}/transcripts",
        threads = 1
    threads: 1
    resources:
        mem_mb = 2000,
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

 
# 
rule prepare:
    input:
        yaml = "{genotype}/transcripts/{genotype}.mikado.config.yaml",
    output:
        gtf = "{genotype}/transcripts/mikado_prepared.gtf",
        fasta = "{genotype}/transcripts/mikado_prepared.fasta",
#         log = "{genotype}/prepare.log"
    params:
        job_name = "prepare",
        loge = "logs/mikado.transcripts_mik.prepare.log.e",
        logo = "logs/mikado.transcripts_mik.prepare.log.o",
        threads = 8
    threads: 8
    resources:
        mem_mb = 16000,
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
        fasta = "{genotype}/transcripts/mikado_prepared.fasta",
    output:
        orfs = "{genotype}/transcripts/mikado_transcripts.orfs.gff",
    params:
        job_name = "prodigal",
        threads = 1,
        logo = "logs/{genotype}.prodigal.log.o",
        loge = "logs/{genotype}.prodigal.log.e",
    threads: 1
    resources:
        mem_mb = 16000,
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
        fasta = "{genotype}/transcripts/mikado_prepared.fasta"
    output:
        blx = "{genotype}/transcripts/blast_sensitive.mikado_transcripts.tsv.gz"
    params:
        job_name = "blofelding",
        DB = BLASTFASTA,
        threads = 16,
        logo = "logs/{genotype}.blofelding.log.o",
        loge = "logs/{genotype}.blofelding.log.e",
    threads: 16
    resources:
        mem_mb = 16000,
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
         blx = "{genotype}/transcripts/blast_sensitive.mikado_transcripts.tsv.gz",
         orfs = "{genotype}/transcripts/mikado_transcripts.orfs.gff",
         yaml = "{genotype}/transcripts/{genotype}.mikado.config.yaml",
         fasta = "{genotype}/transcripts/mikado_prepared.fasta",
         gtf = "{genotype}/transcripts/mikado_prepared.gtf",
         junc = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        db = "{genotype}/transcripts/mikado.db",
    params:
        job_name = "serialise",
        loge = "logs/mikado.transcripts_mik.serialise.log.e",
        logo = "logs/mikado.transcripts_mik.serialise.log.o",
        threads = 4,
        blastdb = BLASTFASTA,
    threads: 4
    resources:
        mem_mb = 64000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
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
        "{wildcards.genotype}/transcripts/mikado.db "

rule pick:
    input:
         yaml = "{genotype}/transcripts/{genotype}.mikado.config.yaml",
         db = "{genotype}/transcripts/mikado.db",
    output:
        loci = "{genotype}/mikado_transcripts.loci.gff3",
        mono = "{genotype}/mikado_transcripts.monoloci.gff3",
    params:
        job_name = "picking",
        loge = "logs/mikado.transcripts_mik.pick.log.e",
        logo = "logs/mikado.transcripts_mik.pick.log.o",
        threads = 4,
        mono = "mikado_transcripts.monoloci.gff3",
        loci = "mikado_transcripts.loci.gff3",
        outdir = "{genotype}",
    threads: 4
    resources:
        mem_mb = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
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
        
 
rule write_cds:
    input:
         loci = "{genotype}/mikado_transcripts.loci.gff3",
         genome = "{genotype}/{genotype}.fa",
    output:
        cds = "{genotype}/mikado_transcripts.loci.cds.fa",
    params:
        job_name = "write_cds",
        loge = "logs/mikado.transcripts_mik.write_cds.log.e",
        logo = "logs/mikado.transcripts_mik.write_cds.log.o",
        threads = 1,
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480        
    message:
        "writing cds "
    log:
        "logs/{genotype}.mikado.transcripts_mik.write_cds.log"
    shell:
        "gffread "
        "-g {input.genome} "
        "{input.loci} "
        "-x {output.cds} "


rule write_proteins:
    input:
        cds = "{genotype}/mikado_transcripts.loci.cds.fa",
    output:
        prot = "{genotype}/mikado_transcripts.loci.aa.fa",
    params:
        job_name = "write_cds",
        loge = "logs/mikado.transcripts_mik.write_prot.log.e",
        logo = "logs/mikado.transcripts_mik.write_prot.log.o",
        threads = 1,
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480        
    message:
        "writing protein"
    log:
        "logs/{genotype}.mikado.transcripts_mik.write_aa.log"
    run:
        with open(output.prot, "w") as outfile:
            for record in SeqIO.parse(input.cds, "fasta"):
                if len(str(record.seq)) % 3 == 0:
                    tmprecord = SeqRecord(record.seq.translate(), id=record.id, description="")
                    SeqIO.write(tmprecord, outfile, "fasta")

