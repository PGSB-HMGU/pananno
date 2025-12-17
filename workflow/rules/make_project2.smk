# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10 --cluster-cancel scancel --keep-going
# Version: master


from Bio import SeqIO
import os,re
from snakemake.utils import min_version
min_version("6.0")


GENOME = config['GENOME']

WRK_DIR = os.getcwd()


rule all:
    input:
        expand("{genome}/{genome}.fa", genome = GENOME),
        expand("{genotype}/{genotype}.lengths", genotype = config['GENOME']),

        # expand("{genome}/STAR_idx/{ext}", genome = GENOME, ext = ['chrName.txt','chrLength.txt','chrStart.txt','chrNameLength.txt','genomeParameters.txt','Genome','SA','SAindex']),
        # expand("{genome}/{genome}.mpi", genome = GENOME),
        # expand("{genome}/{genome}.mmi", genome = GENOME),
        # expand("{genome}/{genome}.fa.fai", genome = GENOME),


#decompress
rule decompres:
    input:
        fasta = lambda wildcards: GENOME[wildcards.genome],
    output:
        fasta = "{genome}/{genome}.fa",
    params:
        job_name = "decompressing",
        logo = "logs/{genome}.decompressing.log.o",
        loge = "logs/{genome}.decompressing.log.e",
    threads: 8
    resources:
        mem_mb=8000,
        runtime=120,
        slurm_partition=config['CLUSTER']['slurm_partition'],
        qos=config['CLUSTER']['qos'],
    message:
        "decompressing and/or copying {wildcards.genome}"
    log:
        "logs/{genome}.decompress.log"
    run:
        if input.fasta.endswith(".gz"):
            shell("pigz "
            "-d "
            "-c "
            "{input.fasta} "
            "> {output.fasta} ")
        else:
            shell("cp "
            "{input.fasta} "
            "{output.fasta} ")

# Write lengths of genome to file
rule split_genome:
    input:
        genome = lambda wildcards: config['GENOME'][wildcards.genotype]
    output:
        # directory("{genotype}/genome_chunks"),
        lengths="{genotype}/{genotype}.lengths",

    params:
        job_name="split_genome",
        loge="logs/{genotype}.splitgenome.log.e",
        logo="logs/{genotype}.splitgenome.log.o",
    threads: 1
    resources:
        mem_mb=32000,
        runtime=120,
        slurm_partition=config['CLUSTER']['slurm_partition'],
        qos=config['CLUSTER']['qos'],
    message:
        "Splitting genome into chunks"
    log:
        "logs/{genotype}.splitgenome.log"
    run:
        shell("mkdir -p {wildcards.genotype}/genome_chunks")

        with open(f"{wildcards.genotype}/{wildcards.genotype}.lengths", "a") as length_file:
            for current_seq in SeqIO.parse(input.genome, "fasta"):
                seq_id = current_seq.id
                seq_length = len(current_seq.seq)
                if seq_length >= 500001:
                    with open(f"{wildcards.genotype}/genome_chunks/{seq_id}.fa", "w") as out:
                        print(f">{seq_id}\n{current_seq.seq}", file=out)
                    print(f"{wildcards.genotype}/genome_chunks/{seq_id}.fa\t1\t{seq_length}", file=length_file)
                else:
                    with open(wildcards.genotype+"/genome_chunks/contigs.fa","a") as out:
                        print(">"+current_seq.id+"\n"+current_seq.seq,file = out)


# build STAR index
rule STAR_idx:
    input:
        fasta =  "{genome}/{genome}.fa"
    output:
        # idx = directory(STAR_DIR)
        idx = multiext("{genome}/STAR_idx/", 'chrName.txt','chrLength.txt','chrStart.txt','chrNameLength.txt','genomeParameters.txt','Genome','SA','SAindex')
    params:
        idx_dir = "{genome}/STAR_idx/",
        tmpdir = "{genome}/STAR_tmp/",
        genomeChrBinNbits = '18',
        genomeSAindexNbases = '13',
        limitGenomeGenerateRAM = '512000000000',
        threads = 8,
        job_name = "STAR_idx",
    threads: 8
    resources:
        mem_mb = 512000,
        slurm_partition=config['CLUSTER']['slurm_partition'],
        qos=config['CLUSTER']['qos_reservation'],
        slurm_extra=config['CLUSTER']['reservation']
    message:
        "Building STAR index for {wildcards.genome}"
    log:
        "logs/{genome}.STAR_idx.log"
    run:
        shell("STAR --runThreadN {params.threads} "
        " --runMode genomeGenerate "
        "--outTmpDir {params.tmpdir} "
        "--genomeFastaFiles {input.fasta} "
        "--genomeDir {params.idx_dir} "
        "--genomeChrBinNbits {params.genomeChrBinNbits} "
        "--genomeSAindexNbases {params.genomeSAindexNbases} "
        "--limitGenomeGenerateRAM {params.limitGenomeGenerateRAM} ")


# build miniport index
rule miniprotidx:
    input:
        fasta = lambda wildcards: GENOME[wildcards.genome],
    output:
        mpi = "{genome}/{genome}.mpi"
    params:
        job_name = "miniprotidx",
        loge = "logs/{genome}.miniprotidx.log.e",
        logo = "logs/{genome}.miniprotidx.log.o",
    threads: 4
    resources:
        MB = 128000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
        time = 120,
    message:
        "Building miniprot index for {wildcards.genome} @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genome}.miniprotidx.log"
    shell:
        "miniprot "
        "-t {resources.threads} "
        "-d {output.mpi} "
        "{input.fasta} "

# build miniport index
rule minimap2_idx:
    input:
        fasta = lambda wildcards: GENOME[wildcards.genome],
    output:
        mmi = "{genome}/{genome}.mmi"
    params:
        job_name = "minimapidx",
        loge = "logs/{genome}.minimapidx.log.e",
        logo = "logs/{genome}.minimapidx.log.o",
    threads: 4
    resources:
        MB = 128000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
        time = 120,
    message:
        "Building minimap2 index for {wildcards.genome} @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genome}.minimapidx.log"
    shell:
        "minimap2 "
        "-I 16G "
        "-t {resources.threads} "
        "-d {output.mmi} "
        "{input.fasta} "

# build miniport index
rule fasta_idx:
    input:
        fasta = "{genome}/{genome}.fa"
    output:
        fai = "{genome}/{genome}.fa.fai"
    params:
        job_name = "minimapidx",
        loge = "logs/{genome}.fastaidx.log.e",
        logo = "logs/{genome}.fastaidx.log.o",
    threads: 4
    resources:
        MB = 128000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
        time = 120,
    message:
        "Building fasta index for {wildcards.genome} @ {resources.threads} threads and {resources.MB} MB"
    log:
        "logs/{genome}.fastaidx.log"
    shell:
        "samtools "
        "faidx "
        "{input.fasta} "
        "-o {output.fai} "
