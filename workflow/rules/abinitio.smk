# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master


from Bio import SeqIO
import os,re,glob,csv,gffutils
from collections import defaultdict
from snakemake.utils import min_version
min_version("6.0")


def aggregate_augustus(wildcards):
    checkpoint_output = checkpoints.abinitio_joblist.get(**wildcards).output[0]
    file_names = []
    for line in open(checkpoint_output).readlines():
            l = line.split(" ")
            tmp = re.sub("--outfile=","",l[5])
            file_names.append(tmp)
    return file_names


WRK_DIR = os.getcwd()



rule all:
    input:
        expand("{genotype}/genome_chunks/contigs.fa", genotype = config['GENOME']),
        expand("{genotype}/{genotype}.lengths", genotype = config['GENOME']),
        expand("{genotype}/abinitio_jobs.lst", genotype = config['GENOME']),
        expand("{genotype}/augustus.contigs.gff", genotype = config['GENOME']),
        expand("{genotype}/augustus.hints.all_combined.gff3", genotype = config['GENOME']),
        expand("{genotype}/augustus.hints.all_combined.supported.gff3", genotype = config['GENOME']),
        expand("{genotype}/augustus.hints.all_combined.tsebra.gff", genotype = config['GENOME']),
        expand("{genotype}/augustus.hints.all_combined.tsebra.gff3", genotype = config['GENOME']),


# write lengths of genome to file
rule split_genome:
    input:
        genome = "{genotype}/{genotype}.fa",
    output:
        lengths = "{genotype}/{genotype}.lengths",
        contigs = "{genotype}/genome_chunks/contigs.fa"
    params:
        job_name = "split_genome",
        loge = "logs/{genotype}.splitgenome.log.e",
        logo = "logs/{genotype}.splitgenome.log.o",
    threads: 1
    resources:
        mem_mb = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Splitting genome into chunks"
    log:
        "logs/{genotype}.splitgenome.log"
    run:
        shell("mkdir -p {wildcards.genotype}/genome_chunks" )
        for current_seq in SeqIO.parse(input.genome, "fasta"):
            if len(current_seq.seq) >= 500001:
                with open(wildcards.genotype+"/genome_chunks/"+current_seq.id+".fa","w") as out:
                    print(">"+current_seq.id+"\n"+current_seq.seq,file = out)
            else:
                with open(wildcards.genotype+"/genome_chunks/contigs.fa","a") as out:
                    print(">"+current_seq.id+"\n"+current_seq.seq,file = out)
        for current_seq in SeqIO.parse(input.genome, "fasta"):
            if len(current_seq.seq) >= 500001:
                with open(wildcards.genotype+"/"+wildcards.genotype+".lengths","a") as out:
                    print(wildcards.genotype+"/genome_chunks/"+current_seq.id+".fa\t1\t", len(current_seq.seq),file = out)


# write job list for augustus
checkpoint abinitio_joblist:
    input:
        lengths = "{genotype}/{genotype}.lengths"
    output:
        joblist = "{genotype}/abinitio_jobs.lst"
    params:
        job_name = "split_genome",
        jobs_dir = "{genotype}/abinitio",
        chunksize = 500000,
        overlap = 50000,
        loge = "logs/{genotype}.abinitio_jobs.log.e",
        logo = "logs/{genotype}.abinitio_jobs.log.o",
    threads: 1
    resources:
        mem_mb = 4000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Creating job list for augustus"
    log:
        "logs/{genotype}.abinitio_jobs.log"
    run:
        shell("mkdir -p {wildcards.genotype}/abinitio")
        shell("createAugustusJoblist.pl "
        "--sequences {input.lengths} "
        "--outputdir {params.jobs_dir} "
        "--command \"augustus \" "
        "--joblist {output.joblist} "
        "--chunksize={params.chunksize} "
        "--overlap={params.overlap} ")


# run augustus on genome partitions
rule run_augustus:
    input:
        fasta = '{genotype}/genome_chunks/{chrom}.fa',
        hints = "{genotype}/hints.all_combined.gff",
        # joblist = 'augustus_jobs.lst',
    output:
        outfile = '{genotype}/abinitio/{x}.{y}.{chrom}.fa.{start}..{end}.gff',
    params:
        job_name = "augustusing",
        species = lambda wildcards: config['SPECIES'][wildcards.genotype],
        threads = 1,
        extrinsic = "/home/pgsb/thomas.lux/pananno/extrinsic.cfg",
        loge = "logs/{genotype}.augustus.{x}.{y}.{chrom}.{start}.{end}.log.e",
        logo = "logs/{genotype}.augustus.{x}.{y}.{chrom}.{start}.{end}.log.o",
    threads: 1
    resources:
        mem_mb = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Running Augustus gene prediction"
    log:
        "logs/{genotype}.augustus.{x}.{y}.{chrom}.{start}.{end}.log",
    shell:
        "augustus "
        "--species={params.species} "
        "--hintsfile={input.hints} "
        "--extrinsicCfgFile={params.extrinsic} "
        "--UTR=on "
        # "--print_utr=on "
#         "--gff3=on "
        "--alternatives-from-evidence=true "
        "--allow_hinted_splicesites=atac "
        '--predictionStart={wildcards.start} '
        '--predictionEnd={wildcards.end} '
        '{input.fasta} '
        '--outfile={wildcards.genotype}/abinitio/{wildcards.x}.{wildcards.y}.{wildcards.chrom}.fa.{wildcards.start}..{wildcards.end}.gff '
        '--errfile={wildcards.genotype}/abinitio/{wildcards.x}.{wildcards.y}.{wildcards.chrom}.fa.{wildcards.start}..{wildcards.end}.err'


# run augustus on contigs
rule run_augustus_contigs:
    input:
        fasta = "{genotype}/genome_chunks/contigs.fa",
        hints = "{genotype}/hints.all_combined.gff",
        # joblist = 'augustus_jobs.lst',
    output:
        outfile = '{genotype}/augustus.contigs.gff',
    params:
        job_name = "augustusing",
        species = lambda wildcards: config['SPECIES'][wildcards.genotype],
        threads = 1,
        extrinsic = "/home/pgsb/thomas.lux/pananno/extrinsic.cfg",
        loge = "logs/{genotype}.augustus.contigs.log.e",
        logo = "logs/{genotype}.augustus.contigs.log.o",
    threads: 1
    resources:
        mem_mb = 64000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 4320,
    message:
        "Running Augustus gene prediction on contigs"
    log:
        "logs/{genotype}.augustus.contigs.log",
    shell:
        "augustus "
        "--species={params.species} "
        "--hintsfile={input.hints} "
        "--extrinsicCfgFile={params.extrinsic} "
        "--UTR=on "
        # "--print_utr=on "
#         "--gff3=on "
        "--alternatives-from-evidence=true "
        "--allow_hinted_splicesites=atac "
        "{input.fasta} "
        "--outfile={wildcards.genotype}/augustus.contigs.gff "
        "--errfile={wildcards.genotype}/augustus.contigs.err"


# combine augustus runs
rule combine_augustus:
    input:
        gffs  = aggregate_augustus,
        contigs = '{genotype}/augustus.contigs.gff',
    output:
        gff = "{genotype}/augustus.hints.all_combined.gff",
        gff3 = "{genotype}/augustus.hints.all_combined.gff3"
    params:
        job_name = "combining",
        threads = 1,
        loge = "logs/{genotype}.augustus_combine.log.e",
        logo = "logs/{genotype}.augustus_combine.log.o",
    threads: 1
    resources:
        mem_mb = 32000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Combining augustus outputs"
    log:
        "logs/{genotype}.augustus_combine.log",
    run:
        # shell("ls -1v {wildcards.genotype}/abinitio/*.gff > {wildcards.genotype}/abinitio_pred.lst")
        shell("find {wildcards.genotype}/abinitio/ -type f -name \"*.gff\" | sort -V > {wildcards.genotype}/abinitio_pred.lst")
        # shell("cat $(cat {wildcards.genotype}/abinitio_pred.lst) {input.contigs} > {wildcards.genotype}/augustus.tmp.gff")
        shell("cat {wildcards.genotype}/abinitio_pred.lst | xargs cat > {wildcards.genotype}/augustus.tmp.gff && cat {input.contigs} >> {wildcards.genotype}/augustus.tmp.gff")
        shell("join_aug_pred.pl "
        "< {wildcards.genotype}/augustus.tmp.gff "
        " > {output.gff}")
        shell("gtf2gff.pl "
        "< {output.gff} "
        "--gff3 "
        "--printExon "
        "--printUTR "
        "--out={output.gff3}")

# extract augustus supported
rule extract_supported:
    input:
        gff = "{genotype}/augustus.hints.all_combined.gff",
        gff3 = "{genotype}/augustus.hints.all_combined.gff3"
    output:
        gff3 = "{genotype}/augustus.hints.all_combined.supported.gff3"
    params:
        job_name = "combining",
        threads = 1,
        loge = "logs/{genotype}.augustus_supported.log.e",
        logo = "logs/{genotype}.augustus_supported.log.o",
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480,
    message:
        "Combining augustus outputs"
    log:
        "logs/{genotype}.augustus_supported.log",
    run:
        feature_list = []
        gff = input.gff
        gff3 = input.gff3
        print(gff3)    
        db_fn = os.path.join(gff3+".db")
        print(db_fn)
#         fout_name =  os.path.join(os.path.splitext(gff3)[0]+".supported.gff3")
        fout_name = output.gff3
        print(fout_name)
     
        try:
            db = gffutils.create_db(gff3, db_fn,keep_order=True,merge_strategy="create_unique",disable_infer_genes=True,disable_infer_transcripts=True)
        except:
            db  = gffutils.FeatureDB(db_fn)

        with open(input.gff, 'r') as input:
            for line in input:
                if line.startswith("# start gene"):
                    g = line.split(" ")[3].strip()
                if line.startswith("# % of transcript"):
                    support = float(line.split(": ")[1])
                    if support > 0:
                        feature_list.append(g)
                    
        with open(fout_name,'w') as fout:
            print("##gff-version 3",file=fout)
            for gene in db.features_of_type("gene"):
                if gene.id in feature_list:
                    print(gene,file=fout)
                    for isoform in db.children(gene, featuretype='mRNA'):
                        print(isoform,file=fout)
                        for exon in db.children(isoform, featuretype="exon",order_by='start'):
                            print(exon,file=fout)
                        for cds in db.children(isoform, featuretype="CDS",order_by='start'):
                            print(cds,file=fout)
                        for UTR5 in db.children(isoform, featuretype="five_prime_utr", order_by='start'):
                            print(UTR5,file=fout)
                        for UTR3 in db.children(isoform, featuretype="three_prime_utr",order_by='start'):
                            print(UTR3,file=fout)


# run tsebra to select supported transcripts
rule run_tsebra:
    input:
        gff = "{genotype}/augustus.hints.all_combined.gff",
        hints = "{genotype}/hints.all_combined.gff",
    output:
        gff = "{genotype}/augustus.hints.all_combined.tsebra.gff",
    params:
        job_name = "tsebra",
        threads = 1,
        config = "/home/pgsb/thomas.lux/pananno/pananno.cfg",
        loge = "logs/{genotype}.augustus.tsebra.log.e",
        logo = "logs/{genotype}.augustus.tsbebra.log.o",
    threads: 1
    resources:
        mem_mb = 64000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 4320,
    message:
        "Running tsebra"
    log:
        "logs/{genotype}.augustus.tsebra.log",
    shell:
        "~/tools/TSEBRA/bin/tsebra.py "
        "-g {input.gff} "
        "-e {input.hints} "
        "-c {params.config} "
        "-o {output.gff} "
        

rule tsebra2gff3:
    input:
        gff = "{genotype}/augustus.hints.all_combined.gff",
    output:
        gff = "{genotype}/augustus.hints.all_combined.tsebra.gff3",
    params:
        job_name = "tsebra",
        threads = 1,
        loge = "logs/{genotype}.augustus.tsebra2gff3.log.e",
        logo = "logs/{genotype}.augustus.tsbebra2gff3.log.o",
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 4320,
    message:
        "Converting tsebra to gff3"
    log:
        "logs/{genotype}.augustus.tsebra2gff3.log",
    shell:
        "gffread {input.gff} "
        "-o {output.gff} "
        
