# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re, glob
from snakemake.utils import min_version
min_version("6.0")



WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{samples}.mm2.bam", samples = getIsoSeqMappings()),

# merge BAM files
rule minimap_sammerge:
    input:
        bam_sr = "{genotype}/allsamples.bam",
        bam_lr = "{genotype}/allsamples.lr.bam"
    output:
        gtf = "{genotype}/stringtie.mix.gtf",
    params:
        job_name = "stringtie_mixed",
        loge = "logs/{genotype}.stringtie.mix.log.e",
        logo = "logs/{genotype}.stringtie.mix.log.o",
        bam = "{genotype}/star",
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
    shell:
        "stringtie  "
        "-m 150 "
        "-t "
        "-f 0.3 "
        "-p {resources.threads} "
        "{input.bam} "
        "-o {output.gtf}"



        