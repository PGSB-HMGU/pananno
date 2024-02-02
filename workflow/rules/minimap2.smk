<<<<<<< HEAD
=======
# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
>>>>>>> 8d72def (sync)
# Version: master


from Bio import SeqIO
import os,re, glob
from snakemake.utils import min_version
min_version("6.0")

def getIsoSeqMappings():
    file_list = []
    for i in config['ISOSEQ']:
#         print(i)
        for x in config['ISOSEQ'][i].keys():
#             print(i+"/isoseq/"+x)
            file_list.append(i+"/isoseq/"+x)
    return file_list



WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{samples}.mm2.bam", samples = getIsoSeqMappings()),
        expand("{samples}.mm2.gtf", samples = getIsoSeqMappings()),
        expand("{genotype}/allsamples.lr.bam", genotype = config['ISOSEQ']),



rule minimap2_hq:
    input:
        mmi = "{genotype}/{genotype}.mmi",
        bed = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
        reads = lambda wildcards: config['ISOSEQ'][wildcards.genotype][wildcards.sample],
    output:
        bam = "{genotype}/isoseq/{sample}.mm2.bam"
    params:
        job_name = "minimap2",
        loge = "logs/{genotype}.{sample}.minimap2.log.e",
        logo = "logs/{genotype}.{sample}.minimap2.log.o",
    threads: 8
    resources:
<<<<<<< HEAD
        MB = 64000,
=======
        MB = 32000,
>>>>>>> 8d72def (sync)
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 360,
    message:
        "Mapping {wildcards.sample} to {wildcards.genotype} @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genotype}.{sample}.minimap2.log"
    shell:
        "minimap2 "
        "-ax splice:hq "
        "--junc-bed {input.bed} "
        "--cs=long "
        "-t {resources.threads} "
        "-uf "
        "-L "
        "--eqx "
        "-2 "
        "--secondary=no "
        "{input.mmi} "
        "{input.reads} "
        "| samtools sort -O BAM - > {output.bam} "

# merge BAM files
rule minimap_sammerge:
    input:
        f1 = expand("{samples}.mm2.bam", samples=getIsoSeqMappings()),
    output:
        bam = "{genotype}/allsamples.lr.bam"
    params:
        job_name = "sam_merge",
        loge = "logs/{genotype}.sam_merge.lr.log.e",
        logo = "logs/{genotype}.sam_merge.lr.log.o",
        bam = "{genotype}/isoseq",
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
        "Merging bam files from {wildcards.genotype}"
    log:
        "logs/{genotype}.sam_merge.lr.log"
    run:
        files = glob.glob(params.bam+"/*.bam")
        shell("samtools "
        "merge "
        "-@ {resources.threads}"
        " {output.bam} "
        "{files} ")


rule convert_to_GTF:
    input:
        bam = "{genotype}/isoseq/{sample}.mm2.bam",
        fai = "{genotype}/{genotype}.fa.fai"
    output:
        bed = "{genotype}/isoseq/{sample}.mm2.bed",
        gp = "{genotype}/isoseq/{sample}.mm2.gp",
        gtf = "{genotype}/isoseq/{sample}.mm2.gtf",
        psl = "{genotype}/isoseq/{sample}.mm2.psl",
    params:
        job_name = "minimap2TOGTF",
        loge = "logs/{genotype}.{sample}.minimap2TOGTF.log.e",
        logo = "logs/{genotype}.{sample}.minimap2TOGTF.log.o",
    threads: 1
    resources:
        MB = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 60,
    message:
        "Converting {input.bam} to {output.gtf} @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genotype}.{sample}.minimap2TOGTF.log"
    run:
        shell("bedtools "
        "bamtobed -bed12 "
        "-i {input.bam} > "
        "{output.bed} ")
        shell("bedToGenePred "
        "{output.bed} "
        "{output.gp} ")
        shell("genePredToGtf "
        "file "
        "-source=minimap2 "
        "{output.gp} "
        "{output.gtf} ")
        shell("bedToPsl "
        "-keepQuery "
        "{input.fai} "
        "{output.bed} "
        "{output.psl} ")
        