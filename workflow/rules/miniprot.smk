# Version: master


from Bio import SeqIO
import os,re
from snakemake.utils import min_version
min_version("6.0")



WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{genome}/{genome}.{prots}.miniprot.gff", genome = config['GENOME'], prots = config['REFPROT']),



# run miniport 
rule miniprot:
    input:
        mpi = "{genome}/{genome}.mpi",
        prots = lambda wildcards: config['REFPROT'][wildcards.prots],
    output:
        gff = "{genome}/{genome}.{prots}.miniprot.gff"
    params:
        job_name = "miniprot",
        loge = "logs/{genome}.{prots}.miniprot.log.e",
        logo = "logs/{genome}.{prots}.miniprot.log.o",
    threads: 8
    resources:
        MB = 128000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 1440,
    message:
        "Aligning {wildcards.prots} against {wildcards.genome} with miniprot @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genome}.{prots}.miniprot.log"
    shell:
        "miniprot "
        "-t {resources.threads} "
        "--gff "
        "{input.mpi} "
        "{input.prots} "
        "> {output.gff} "
