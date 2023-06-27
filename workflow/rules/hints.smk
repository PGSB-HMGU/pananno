# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re,glob,csv
from snakemake.utils import min_version
min_version("6.0")




WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{samples}_Aligned.sortedByCoord.out.bam", samples=getSTARMappings()),
 
# run portcullis prepare
rule portcullis_prep:
    input:
        bam = "{genotype}/allsamples.bam",
        fasta = "{genotype}/{genotype}.fa"
    output:
#         dir = directory("{genotype}/portcullis"),
        csi = "{genotype}/portcullis/portcullis.sorted.alignments.bam.csi",
    params:
        job_name = "portcullis_prep",
        loge = "logs/{genotype}.portcullis_prep.log.e",
        logo = "logs/{genotype}.portcullis_prep.log.o",
        prep = "{genotype}/portcullis"
    threads: 8
    resources:
        MB = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480,
    message:
        "Preparing portcullis {wildcards.genotype}"
    log:
        "logs/{genotype}.portcullis_prep.log"
    shell:
        "portcullis "
        "prep "
        "-c "
        "-t {resources.threads} " 
        "{input.fasta} "
        "{input.bam} " 
        "-o {params.prep} "

