<<<<<<< HEAD
=======
# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
>>>>>>> 8d72def (sync)
# Version: master


from Bio import SeqIO
import os,re,glob,csv
from collections import defaultdict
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
        # protein hints
        expand("{genome}/{genome}.uniref_plants_c50.miniprot.aln", genome = config['GENOME']),
        expand("{genome}/{genome}.uniref_plants_c50.miniprot_scored.gff", genome = config['GENOME']),
<<<<<<< HEAD
        # expand("{genome}/{genome}_uniref_plants_c50_miniprothints/miniprot.gtf", genome = config['GENOME']),
        # expand("{genome}/{genome}_uniref_plants_c50.miniprot_scored.hints.gff",genome = config['GENOME']),
        # expand("{genome}/{genome}_uniref_plants_c50.miniprot_scored.hc.hints.gff",genome = config['GENOME']),
        expand("{genome}/miniprot.hints.gff",genome = config['GENOME']),

        # # intron/ep hints based on RNASEQ
=======
        expand("{genome}/{genome}_uniref_plants_c50_miniprothints/miniprot.gtf", genome = config['GENOME']),
        expand("{genome}/{genome}_uniref_plants_c50.miniprot_scored.hints.gff",genome = config['GENOME']),
        expand("{genome}/{genome}_uniref_plants_c50.miniprot_scored.hc.hints.gff",genome = config['GENOME']),
        expand("{genome}/miniprot.hints.gff",genome = config['GENOME']),

        # intron/ep hints based on RNASEQ
>>>>>>> 8d72def (sync)
        expand("{genome}/allsamples.s.bam", genome = config['GENOME']),
        expand("{genome}/allsamples.flt.bam", genome = config['GENOME']),
        expand("{genome}/allsamples.flt.s.bam", genome = config['GENOME']),
        expand("{genome}/intron_hints.gff", genome = config['GENOME']),
        expand("{genome}/intron_hints.flt.gff", genome = config['GENOME']),
        expand("{genome}/allsamples.flt.s.wig", genome = config['GENOME']),
        expand("{genome}/ep_hints.gff", genome = config['GENOME']),
        expand("{genome}/hints.intron_extrinsic.gff", genome = config['GENOME']),

<<<<<<< HEAD
        # # insoseq hints
        expand("{genome}/hints.isoseq.mm2.gff", genome = config['ISOSEQ']),

        # # TE "anti"-hints
        expand("{genome}/hints.EDTA.gff", genome = config['EDTA']),

        # # combine all
=======
        # insoseq hints
        expand("{genome}/hints.isoseq.mm2.gff", genome = config['ISOSEQ']),

        # TE "anti"-hints
        expand("{genome}/hints.EDTA.gff", genome = config['EDTA']),

        # combine all
>>>>>>> 8d72def (sync)
        expand("{genome}/hints.all_combined.gff", genome = config['EDTA'])
# 
# 
# run miniport 
rule miniprot:
    input:
        mpi = "{genome}/{genome}.mpi",
        prots = config['REFPROT']['uniref_plants_c50'],
    output:
        aln = "{genome}/{genome}.uniref_plants_c50.miniprot.aln"
    params:
        job_name = "miniprot",
        loge = "logs/{genome}.uniref_plants_c50.miniprot_hints.log.e",
        logo = "logs/{genome}.uniref_plants_c50.miniprot_hints.log.o",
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
        time = 960,
=======
        time = 480,
>>>>>>> 8d72def (sync)
    message:
        "Aligning uniref_plants_c50 against {wildcards.genome} with miniprot @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genome}.uniref_plants_c50.miniprot_hints.log"
    shell:
        "miniprot "
        "-I "
        "-u "
        "--outn=1 "
        "--aln "        
        "-t {resources.threads} "
        "{input.mpi} "
        "{input.prots} "
        "> {output.aln} "

# run miniprot_boundary_scorer
rule miniprot_boundary_scorer:
    input:
        aln = "{genome}/{genome}.uniref_plants_c50.miniprot.aln"
    output:
        gff = "{genome}/{genome}.uniref_plants_c50.miniprot_scored.gff"
    params:
        job_name = "miniprot_boundary_scorer",
        loge = "logs/{genome}.uniref_plants_c50.miniprot_boundary_scorer.log.e",
        logo = "logs/{genome}.uniref_plants_c50.miniprot_boundary_scorer.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Scoring miniprot alignments"
    log:
        "logs/{genome}.uniref_plants_c50.miniprot_boundary_scorer.log"
    shell:
        "~/tools/miniprot-boundary-scorer/miniprot_boundary_scorer "
        "-s ~/tools/miniprot-boundary-scorer/blosum62.csv "
        "-o  {output.gff} "
        "< {input.aln} "
        

# run miniprothints
rule miniprothints:
    input:
        gff = "{genome}/{genome}.uniref_plants_c50.miniprot_scored.gff"
    output:
        out = "{genome}/{genome}_uniref_plants_c50_miniprothints/miniprot.gtf",
        hc = "{genome}/{genome}_uniref_plants_c50_miniprothints/hc.gff"
    params:
        job_name = "miniprothints",
        loge = "logs/{genome}.uniref_plants_c50.miniprothints.log.e",
        logo = "logs/{genome}.uniref_plants_c50.miniprothints.log.o",
        out = "{genome}/{genome}_uniref_plants_c50_miniprothints"
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running miniprothints"
    log:
        "logs/{genome}.uniref_plants_c50.miniprothints.log"
    shell:
        "~/tools/miniprothint/miniprothint.py "
        "--workdir {params.out} "
        "{input.gff} "
        "--ignoreCoverage "


# run aln2hints
rule aln2hints:
    input:
<<<<<<< HEAD
        # gff = "{genome}/{genome}_uniref_plants_c50_miniprothints/miniprot.gtf"
        gff = "{genome}/{genome}.uniref_plants_c50.miniprot_scored.gff"
=======
        gff = "{genome}/{genome}_uniref_plants_c50_miniprothints/miniprot.gtf"
>>>>>>> 8d72def (sync)
    output:
        gff = "{genome}/{genome}_uniref_plants_c50.miniprot_scored.hints.gff"
    params:
        job_name = "aln2hints",
        loge = "logs/{genome}.uniref_plants_c50.aln2hints.log.e",
        logo = "logs/{genome}.uniref_plants_c50.aln2hints.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running aln2hints"
    log:
        "logs/{genome}.uniref_plants_c50.aln2hints.log"
    shell:
        "~/tools/GALBA/scripts/aln2hints.pl "
        "--in={input.gff} "
        "--out={output.gff} "
        "--prg=miniprot"

rule aln2hints_hc:
    input:
        gff = "{genome}/{genome}_uniref_plants_c50_miniprothints/hc.gff"
    output:
        gff = "{genome}/{genome}_uniref_plants_c50.miniprot_scored.hc.hints.gff"
    params:
        job_name = "aln2hints",
        loge = "logs/{genome}.uniref_plants_c50.aln2hints.log.e",
        logo = "logs/{genome}.uniref_plants_c50.aln2hints.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running aln2hints"
    log:
        "logs/{genome}.uniref_plants_c50.aln2hints.log"
    run:
        d = defaultdict(list)
        grp = 1
        with open(input.gff, "r") as fdh:
            lines = csv.reader(fdh,delimiter="\t")
            header = next(lines)
            if header != None:
                for line in lines:
                    line[8] = line[8].replace(" ", "")
                    tags = line[8].split(";")
                    tags = {x.split('=')[0] : x.split('=')[1] for x in tags if '=' in x}
        #                     print(tags,tags.keys())
        #                     print(tags['prots'])
                    d[tags['prots']].append(line)
#             print()
#             print(len(d))
            with open(output.gff,"w") as fout:
                for i in d:
                    for n in d[i]:
                        n[2] = re.sub('_codon','',n[2])
#                         print(i,n[0:8],grp)
                        print(*n[0:8],"grp=c"+str(grp)+";src=C;pri=4;",sep='\t',file=fout)
#                     print(i,*d[i],"grp="+str(grp)+";src=C;pri=4;")
                    grp += 1
#                     for n in d[i]:
#                         print(n)
#                     print(*d[i],sep='\t')
#                         print(,sep='\t')
# 


                
# run aln2hints
rule join_prothints:
    input:
        gff = "{genome}/{genome}_uniref_plants_c50.miniprot_scored.hints.gff",
<<<<<<< HEAD
        # gff_hc = "{genome}/{genome}_uniref_plants_c50.miniprot_scored.hc.hints.gff",
=======
        gff_hc = "{genome}/{genome}_uniref_plants_c50.miniprot_scored.hc.hints.gff",
>>>>>>> 8d72def (sync)
    output:
        gff = "{genome}/miniprot.hints.gff"
    params:
        job_name = "join_prothints",
        loge = "logs/{genome}.join_prothints.log.e",
        logo = "logs/{genome}.join_prothints.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running join_prothints"
    log:
        "logs/{genome}.join_prothints.log"
    shell:
<<<<<<< HEAD
        # "cat {input.gff} {input.gff_hc} "
        "cat {input.gff} "
=======
        "cat {input.gff} {input.gff_hc} "
>>>>>>> 8d72def (sync)
        "| sort -n -k 4,4 | sort -s -n -k 5,5 | sort -s -k 3,3 | sort -s -k 1,1 | "
        "~/tools/Augustus/scripts/join_mult_hints.pl "
        "> {output.gff}"
                

### RNASeq hints
rule sortBambyreads:
    input:
        bam = "{genome}/allsamples.bam",
    output:
        bam = "{genome}/allsamples.s.bam"
    params:
        job_name = "sortBambyreads",
        loge = "logs/{genome}.sortBambyreads.log.e",
        logo = "logs/{genome}.sortBambyreads.log.o",
    threads: 4
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
        time = 480,
    message:
        "Sorting BAM by reads"
    log:
        "logs/{genome}.sortBambyreads.log"
    shell:
        "samtools "
        "sort "
        "-@ {resources.threads} "
        "-n "
        "-m 2G "
        "-o {output.bam} "
        "{input.bam} "




# run filterBAM
rule filterbam:
    input:
        bam = "{genome}/allsamples.s.bam",
    output:
        bam = "{genome}/allsamples.flt.bam"
    params:
        job_name = "filterBAM",
        loge = "logs/{genome}.filterBAM.log.e",
        logo = "logs/{genome}.filterBAM.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
<<<<<<< HEAD
        time = 960,
=======
        time = 480,
>>>>>>> 8d72def (sync)
    message:
        "Running filterBAM"
    log:
        "logs/{genome}.filterBAM.log"
    shell:
        "filterBam "
        "--uniq "
        "--paired "
        "--pairwiseAlignments "
        "--in "
        "{input.bam} "
        "--out "
        "{output.bam} "


rule sort_flt_BAM:
    input:
        bam = "{genome}/allsamples.flt.bam",
    output:
        bam = "{genome}/allsamples.flt.s.bam"
    params:
        job_name = "sort_flt_bam",
        loge = "logs/{genome}.sort_flt_bam.log.e",
        logo = "logs/{genome}.sort_flt_bam.log.o",
    threads: 4
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
        time = 480,
    message:
        "Sorting BAM"
    log:
        "logs/{genome}.sort_flt_bam.log"
    shell:
        "samtools "
        "sort "
        "-@ {resources.threads} "
        "-m 2G "
        "-o {output.bam} "
        "{input.bam} "





# run bam2hints
rule bam2hints:
    input:
        bam = "{genome}/allsamples.flt.s.bam",
    output:
        gff = "{genome}/intron_hints.gff"
    params:
        job_name = "bam2hints",
        loge = "logs/{genome}.bam2hints.log.e",
        logo = "logs/{genome}.bam2hints.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running bam2hints"
    log:
        "logs/{genome}.bam2hints.log"
    shell:
        "bam2hints "
        "--intronsonly "
        "--in={input.bam} "
        "--out={output.gff} "


# filterIntronsFindStrand.pl
rule filterIntronsFindStrand:
    input:
        gff = "{genome}/intron_hints.gff",
        fasta = "{genome}/{genome}.fa"
    output:
        flt = "{genome}/intron_hints.flt.gff"
    params:
        job_name = "filterIntronsFindStrand",
        loge = "logs/{genome}.filterIntronsFindStrand.log.e",
        logo = "logs/{genome}.filterIntronsFindStrand.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running filterIntronsFindStrand"
    log:
        "logs/{genome}.filterIntronsFindStrand.log"
    shell:
        "~/tools/GALBA/scripts/filterIntronsFindStrand.pl "
        "{input.fasta} "
        "{input.gff} "
        "--score 1 "
        "> {output.flt}"



# run bam2wig
rule bam2wig:
    input:
        bam = "{genome}/allsamples.flt.s.bam",
    output:
        wig = "{genome}/allsamples.flt.s.wig"
    params:
        job_name = "bam2wig",
        loge = "logs/{genome}.bam2wig.log.e",
        logo = "logs/{genome}.bam2wig.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running bam2wig"
    log:
        "logs/{genome}.bam2wig.log"
    shell:
        "bam2wig "
        "{input.bam} "
        "> {output.wig} "


# run wig2hints
rule wig2hints:
    input:
        wig = "{genome}/allsamples.flt.s.wig"
    output:
        ephints = "{genome}/ep_hints.gff"
    params:
        job_name = "bam2wig",
        loge = "logs/{genome}.wig2hints.log.e",
        logo = "logs/{genome}.wig2hints.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running wig2hints"
    log:
        "logs/{genome}.wig2hints.log"
    shell:
        "~/tools/Augustus/scripts/wig2hints.pl "
        "--margin=10 "
        "--minthresh=2 "
        "--minscore=4 "
        "--prune=0.1 "
        "--src=W "
        "--type=ep "
        "--radius=4.5 "
        "--pri=4 "
        "--strand=\".\" "
        "< {input.wig} "
        ">  {output.ephints}"



# merging hints from rnaseq
rule merge_extrinsic_hints:
    input:
        intron = "{genome}/intron_hints.flt.gff",
        ep = "{genome}/ep_hints.gff"
    output:
        gff = "{genome}/hints.intron_extrinsic.gff"
    params:
        job_name = "merge_intron_ep",
        loge = "logs/{genome}.merge_extrinsic_hints.log.e",
        logo = "logs/{genome}.merge_extrinsic_hints.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "merging intron and ep hints"
    log:
        "logs/{genome}.merge_extrinsic_hints.log"
    shell:
        "cat {input.intron} {input.ep} "
        "| sort -n -k 4,4 "
        "| sort -s -n -k 5,5 "
        "| sort -s -k 3,3 "
        "| sort -s -k 1,1 "
        "| join_mult_hints.pl > {output.gff} "



### IsoSeq hints
rule blat2hints:
    input:
        psl = expand("{sample}.mm2.psl", sample = getIsoSeqMappings())
    output:
        gff = "{genome}/hints.isoseq.mm2.gff",
    params:
        job_name = "blat2hints",
        loge = "logs/{genome}.blat2hints.log.e",
        logo = "logs/{genome}.blat2hints.log.o",
    threads: 1
    resources:
<<<<<<< HEAD
        MB = 32000,
=======
        MB = 4000,
>>>>>>> 8d72def (sync)
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Make hints from isoseq"
    log:
        "logs/{genome}.blat2hints.log"
    shell:
        "find {wildcards.genome}/isoseq -name \"*.psl\" -exec cat {{}} \; | "
        "sort -n -k 16,16 | "
        "sort -s -k 14,14 | "
#         "perl -ne '@f=split; print if ($f[0]>=100)' | "
        "blat2hints.pl --source=PB --nomult --ep_cutoff=20 --in=/dev/stdin --out={output.gff}"




# make hints from EDTA TEs
rule EDTA2hints:
    input:
        TE = lambda wildcards: config['EDTA'][wildcards.genome],
    output:
        hints = "{genome}/hints.EDTA.gff"
    params:
        job_name = "TE2hints",
        loge = "logs/{genome}.EDTA2hints.log.e",
        logo = "logs/{genome}.EDTA2hints.log.e",
    threads: 1
    resources:
<<<<<<< HEAD
        MB = 16000,
=======
        MB = 4000,
>>>>>>> 8d72def (sync)
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Converting {input.TE}"
    log:
        "logs/{genome}.EDTA2hints.log"
        
    run:
        with open(output.hints,"w") as fout:
            with open(input.TE,"r") as fdh:
                reader = csv.reader(fdh, delimiter="\t")
                for line in reader:
                    if len(line) == 9:
                        print(line[0],"RepeatMasker\tnonexonpart",line[3],line[4],"0\t.\t.\tsrc=RM",sep="\t", file = fout)




# combine all hints
def hints_combine_input(wildcards):
    tmpgffs = []
    if "REFPROT" in config.keys():
        tmpgffs.append("{genome}/miniprot.hints.gff")
    if "RNASEQ" in config.keys():
        tmpgffs.append("{genome}/hints.intron_extrinsic.gff")
    if "ISOSEQ" in config.keys():
        tmpgffs.append("{genome}/hints.isoseq.mm2.gff")
    if "EDTA" in config.keys():
        tmpgffs.append("{genome}/hints.EDTA.gff")
    return(tmpgffs)



rule combine_all_hints:
    input:
        gffs = hints_combine_input,
    output:
        hints = "{genome}/hints.all_combined.gff"
    params:
        job_name = "combinehints",
        loge = "logs/{genome}.combinehints.log.e",
        logo = "logs/{genome}.combinehints.log.e",
    threads: 1
    resources:
        MB = 4000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Combine all hints"
    log:
        "logs/{genome}.combinehints.log"
    shell:
        "cat {input.gffs} "
        "| sort -n -k4,4 "
        "| sort -s -n -k5,5 "
        "| sort -s -k1,1 "
        "> {output.hints} "


