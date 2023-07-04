# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re,glob,csv
from snakemake.utils import min_version
min_version("6.0")



def getSTARMappings():
    file_list = []
    for i in config['RNASEQ']:
#         print(i)
        for x in config['RNASEQ'][i].keys():
            file_list.append(i+"/star/"+x)
    return file_list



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
        expand("{samples}_Aligned.sortedByCoord.out.bam", samples=getSTARMappings()),
#         expand("{genotype}/allsamples.bam", genotype = config['RNASEQ']),
#         expand("{genotype}/stringtie.merged.gtf", genotype = config['RNASEQ']),
#         expand("{genotype}/portcullis/portcullis.sorted.alignments.bam.csi", genotype = config['RNASEQ']),
#         expand("{genotype}/portcullis/portcullis.junctions.bed",genotype = config['RNASEQ']),
#         expand("{genotype}/portcullis/portcullis.flt.pass.junctions.bed",genotype = config['RNASEQ']),
#         expand("{genotype}/stringtie.merged.junc_flt.gtf", genotype = config['RNASEQ']),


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



# merge BAM files
rule star_sammerge:
    input:
        f1 = expand("{samples}_Aligned.sortedByCoord.out.bam", samples=getSTARMappings()),
#         bam = f"{{genotype}}/star/{{sample}}_Aligned.sortedByCoord.out.bam",
    output:
        bam = "{genotype}/allsamples.bam"
    params:
        job_name = "sam_merge",
        loge = "logs/{genotype}.sam_merge.log.e",
        logo = "logs/{genotype}.sam_merge.log.o",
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
        "Merging bam files from {wildcards.genotype}"
    log:
        "logs/{genotype}.sam_merge.log"
    run:
        files = glob.glob(params.bam+"/*.bam")
        shell("samtools "
        "merge "
        "-@ {resources.threads}"
        " {output.bam} "
        "{files} ")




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
        MB = 32000,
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




# assembling stringtie transcripts
rule stringtie:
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
        MB = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480
    message:
        "Assembling transcripts {wildcards.genotype} {wildcards.sample} using stringtie @ {resources.threads} threads and {resources.MB} MB"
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



# merge stringtie assemblies
rule merge_stringtie:
    input:
        f1 = expand("{samples}.stringtie.gtf", samples = getStringtieAssemblies()),
    output:
        gtf = "{genotype}/stringtie.merged.gtf"
    params:
        job_name = "stringtie_merge",
        loge = "logs/{genotype}.stringtie_merge.log.e",
        logo = "logs/{genotype}.stringtie_merge.log.o",
        gtf = "{genotype}/stringtie",
    threads: 1
    resources:
        MB = 8000,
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
        files = glob.glob(params.gtf+"/*.gtf")
        shell("stringtie  "
        "--merge "
        "-o {output.gtf} "
        "{files} ")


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
        MB = 8000,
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


