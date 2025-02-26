# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re,glob,csv
from snakemake.utils import min_version
min_version("6.0")




WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{genotype}/portcullis/portcullis.sorted.alignments.bam.csi", genotype = config['ISOSEQ']),
        expand("{genotype}/portcullis/portcullis.junctions.bed",genotype = config['ISOSEQ']),
        expand("{genotype}/portcullis/portcullis.flt.pass.junctions.bed",genotype = config['ISOSEQ']),
 

# run portcullis prepare
rule portcullis_prep:
    input:
        bam = "{genotype}/allsamples.lr.bam",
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


# run portcullis splice junctions
rule portcullis_junc:
    input:
        csi = "{genotype}/portcullis/portcullis.sorted.alignments.bam.csi"
    output:
        out = multiext("{genotype}/portcullis/portcullis.junctions", ".bed", ".tab")
    params:
        job_name = "portcullis_junc",
        loge = "logs/{genotype}.portcullis_junc.log.e",
        logo = "logs/{genotype}.portcullis_junc.log.o",
        prefix = "{genotype}/portcullis/portcullis",
        prep = "{genotype}/portcullis" 
    threads: 8
    resources:
        MB = 128000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480,
    message:
        "Running portcullis junc {wildcards.genotype}"
    log:
        "logs/{genotype}.portcullis_junc.log"
    shell:
        "portcullis "
        "junc "
        "-c "
        "-v "
        "-t {resources.threads} " 
        "-o {params.prefix} "
        "{params.prep} "

# run portcullis splice junctions
rule portcullis_filter:
    input:
        tab = "{genotype}/portcullis/portcullis.junctions.tab"
    output:
        out = multiext("{genotype}/portcullis/portcullis.flt.pass.junctions", ".bed", ".tab"),
    params:
        job_name = "portcullis_flt",
        loge = "logs/{genotype}.portcullis_flt.log.e",
        logo = "logs/{genotype}.portcullis_flt.log.o",
        prefix = "{genotype}/portcullis/portcullis.flt",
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
        "Filtering portcullis junc {wildcards.genotype}"
    log:
        "logs/{genotype}.portcullis_flt.log"
    shell:
        "portcullis "
        "filter "
        "-v "
        "-t {resources.threads} " 
        "-o {params.prefix} "
        "{params.prep} "
        "{input.tab} "

