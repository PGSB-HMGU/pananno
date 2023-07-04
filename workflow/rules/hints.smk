# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re,glob,csv
from snakemake.utils import min_version
min_version("6.0")




WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{genome}/{genome}.{prots}.miniprot.hints.gff", genome = config['GENOME'], prots = config['REFPROT']),

 
# run portcullis prepare
rule convert_miniprot2hints:
    input:
        gff = "{genome}/{genome}.{prots}.miniprot.gff",
    output:
#         dir = directory("{genotype}/portcullis"),
        hints = "{genome}/{genome}.{prots}.miniprot.hints.gff"
    params:
        job_name = "aln2hints",
        loge = "logs/{genome}.{prots}.aln2hints.log.e",
        logo = "logs/{genome}.{prots}.log.o",
    threads: 1
    resources:
        MB = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Converting miniprot alignments to hints"
    log:
        "logs/{genome}.{prots}.aln2hints.log"
    shell:
        " ~/tools/GALBA/scripts/aln2hints.pl "
        "--in={input.gff} "
        "--out={output.hints} "
        "--prg=miniprot "

