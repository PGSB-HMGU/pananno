<<<<<<< HEAD
=======
# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
>>>>>>> 8d72def (sync)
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
<<<<<<< HEAD
        MB = 128000,
=======
        MB = 64000,
>>>>>>> 8d72def (sync)
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
<<<<<<< HEAD
        time = 1440,
=======
        time = 960,
>>>>>>> 8d72def (sync)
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
