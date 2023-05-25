# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re
from snakemake.utils import min_version
min_version("6.0")



def getSTARMappings():
    file_list = []
    for i in config['RNASEQ']:
#         print(i)
        for x in config['RNASEQ'][i].keys():
            file_list.append(i+"/star/"+x)
    return file_list



WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{samples}_Aligned.sortedByCoord.out.bam", samples=getSTARMappings()),



        
# mapping RNAseq with STAR
rule star_mapping:
    input:
        idx = multiext("{genotype}/STAR_idx/", 'chrName.txt','chrLength.txt','chrStart.txt','chrNameLength.txt','genomeParameters.txt','Genome','SA','SAindex'),
        fq1 = lambda wildcards: config['RNASEQ'][wildcards.genotype][wildcards.sample]['fq1'],
        fq2 = lambda wildcards: config['RNASEQ'][wildcards.genotype][wildcards.sample]['fq2'],
    output:
        f1 = "{genotype}/star/{sample}_Aligned.sortedByCoord.out.bam",
#         dir = directory("{genotype}/star/{sample}")
    params:
        job_name = "STAR",
        genomeDir = "{genotype}/STAR_idx",
        outSAMtype = "BAM SortedByCoordinate",
        alignIntronMax = 50000,
        tmpDir = "/Users/thomaslux/localscratch/{genotype}_tmp",
        loge = "logs/{genotype}.{sample}.mapping.log.e",
        logo = "logs/{genotype}.{sample}.mapping.log.o",
    threads: 8
    resources:
        MB = 128000, #110,129,765,838
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480,
    message:
        "Running STAR on {wildcards.genotype} {wildcards.sample} using {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genotype}.{sample}.mapping.log"
    run:
        out = re.sub("Aligned.sortedByCoord.out.bam","",output.f1)
        input_str_fq1 = ",".join(input.fq1)
        input_str_fq2 = ",".join(input.fq2) if input.fq2 is not None else ""
        input_str =  " ".join([input_str_fq1, input_str_fq2])
        print(input_str)
        if input_str_fq1.endswith('.gz'):
            shell("STAR "
            "--genomeDir {params.genomeDir}  "
            "--genomeLoad NoSharedMemory "
            "--limitBAMsortRAM 3200000000 "
            "--runThreadN {resources.threads} "
            "--readFilesIn {input_str} "
            "--readFilesCommand zcat "
            "--outSAMtype {params.outSAMtype} "
            "--outFileNamePrefix {out} "
            "--alignIntronMax {params.alignIntronMax} "
            # "--outWigType {params.outWigType} "
            # "--outWigStrand {params.outWigStrand} "
            "--outSAMstrandField intronMotif "
            )
        if input_str_fq1.endswith('.bz2'):
            shell("STAR "
            "--genomeDir {params.genomeDir}  "
            "--genomeLoad NoSharedMemory "
            "--limitBAMsortRAM 3200000000 "
            "--runThreadN {resources.threads} "
            "--readFilesIn {input_str} "
            "--readFilesCommand bzcat "
            "--outSAMtype {params.outSAMtype} "
            "--outFileNamePrefix {out} "
            "--alignIntronMax {params.alignIntronMax} "
            # "--outWigType {params.outWigType} "
            # "--outWigStrand {params.outWigStrand} "
            "--outSAMstrandField intronMotif "
            )
        if input_str_fq1.endswith('.fastq'):
            shell("STAR "
            "--genomeDir {params.genomeDir}  "
            "--genomeLoad NoSharedMemory "
            "--limitBAMsortRAM 3200000000 "
            "--runThreadN {resources.threads} "
            "--readFilesIn {input_str} "
            "--outSAMtype {params.outSAMtype} "
            "--outFileNamePrefix {out} "
            "--alignIntronMax {params.alignIntronMax} "
            # "--outWigType {params.outWigType} "
            # "--outWigStrand {params.outWigStrand} "
            "--outSAMstrandField intronMotif "
            )
        if input_str_fq1.endswith('.fq'):
            shell("STAR "
            "--genomeDir {params.genomeDir}  "
            "--genomeLoad NoSharedMemory "
            "--limitBAMsortRAM 3200000000 "
            "--runThreadN {resources.threads} "
            "--readFilesIn {input_str} "
            "--outSAMtype {params.outSAMtype} "
            "--outFileNamePrefix {out} "
            "--alignIntronMax {params.alignIntronMax} "
            # "--outWigType {params.outWigType} "
            # "--outWigStrand {params.outWigStrand} "
            "--outSAMstrandField intronMotif "
            )
