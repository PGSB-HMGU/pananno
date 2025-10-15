# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import os,re,csv
from snakemake.utils import min_version
min_version("6.0")

RUN = 'run1'

WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{genome}/{genome}.mikado_refined_prediction."+RUN+".loci.aa.fa", genome = config['GENOME']),
        expand("{genome}/{genome}.mikado_refined_prediction."+RUN+".loci.flt.aa.fa", genome = config['GENOME']),
        expand("{genome}/consolidate/{genome}.{anno}.miniprot.gff", genome = config['GENOME'], anno = config['GENOME']),
#         expand("{genome}/consolidate/{genome}.{anno}.mm2.bam", genome = config['GENOME'], anno = config['GENOME']),


rule removeNonSenseProts:
    input:
        prot =  "{genome}/{genome}.mikado_refined_prediction."+RUN+".loci.aa.fa",
        # tsv = "{genome}.mikado_refined_prediction."+RUN+".loci.aa.tsv",
    output:
        prot =  "{genome}/{genome}.mikado_refined_prediction."+RUN+".loci.flt.aa.fa",
    params:
        job_name = "removenonsensprots",
        loge = "logs/{genome}.consolidate.removenonsensprots.log.e",
        logo = "logs/{genome}.consolidate.removenonsensprots.log.o",
    threads: 1
    resources:
        MB = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 960,
    message:
        "Remove non-sense prots"
    log:
        "logs/{genome}.consolidate.removenonsensprots.log"
    run:
        ids = set()
        with open(input.tsv, "r") as fdh:
            lines = csv.reader(fdh, delimiter="\t")
            for line in lines:
#                 print(line)            
                ids.add(line[0])
        with open(input.prot, "r") as infile:
            with open(output.prot, "w") as outfile:
                for record in SeqIO.parse(infile, "fasta"):
            #                     print(record.id)
                    if record.seq.startswith("M") and record.seq.endswith("*") and record.id in ids:
            #                         print(record)
            #                 tmprecord = SeqRecord(record.seq.translate(), id=record.id, description="")
                        SeqIO.write(record, outfile, "fasta")


# run miniport 
rule miniprot:
    input:
        mpi = "{genome}/{genome}.mpi",
        prots = "{anno}/{anno}.mikado_refined_prediction."+RUN+".loci.flt.aa.fa",
    output:
        gff = "{genome}/consolidate/{genome}.{anno}.miniprot.gff"
    params:
        job_name = "miniprot",
        loge = "logs/{genome}.{anno}.consolidate.miniprot.log.e",
        logo = "logs/{genome}.{anno}.consolidate.miniprot.log.o",
    threads: 8
    resources:
        MB = 64000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 960,
    message:
        "Aligning {wildcards.anno} against {wildcards.genome} with miniprot @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genome}.{anno}.consolidate.miniprot.log"
    shell:
        "miniprot "
        "-t {resources.threads} "
        "--gff "
        "{input.mpi} "
        "{input.prots} "
        "> {output.gff} "



rule minimap2_hq:
    input:
        mmi = "{genome}/{genome}.mmi",
        cds = "{anno}/{anno}.mikado_refined_prediction."+RUN+".loci.cds.fa"
    output:
        bam = "{genome}/consolidate/{genome}.{anno}.mm2.bam"
    params:
        job_name = "minimap2",
        loge = "logs/{genome}.{anno}.consolidate.minimap2.log.e",
        logo = "logs/{genome}.{anno}.consolidate.minimap2.log.o",
    threads: 8
    resources:
        MB = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 360,
    message:
        "Mapping {wildcards.anno} to {wildcards.genome} @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genome}.{anno}.consolidate.minimap2.log"
    shell:
        "minimap2 "
        "-a "
        "--eqx "
        "--end-bonus 5 "
        "-N 50 "
        "-p 0.5 "
        "> {output.bam} "
        
