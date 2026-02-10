# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
# Version: master
# added helixer

import Bio.SeqIO
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import os,re, glob
from snakemake.utils import min_version
min_version("6.0")

BLASTFASTA = config['REFPROT']['uniref_plants_c50']
# BLASTFASTA = config['REFPROT']['uniprot_fabaceae']
# PROT = 'uniprot_fabaceae'
PROT = 'uniref_plants_c50'
print(BLASTFASTA,PROT)


RUN = 'run1'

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
        expand("{genotype}/evm.abinitio.supported.gff", genotype = config['GENOME']),
        # expand("{genotype}/evm.abinitio.tsebra.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.abinitio.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.abintio.helixer.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.miniprot_aln.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.stringtie_transcripts.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.abinitio_gene_predictions.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.weights.txt", genotype = config['GENOME']),
        expand("{genotype}/{genotype}."+RUN+".EVM.gff3", genotype = config['GENOME']),
        expand("{genotype}/{genotype}."+RUN+".EVM.no_ELM.gff3", genotype = config['GENOME']),

        expand("{genotype}/refine_prediction/{genotype}.mikado.tbl", genotype = config['GENOME']),
        expand("{genotype}/refine_prediction/{genotype}.mikado.config.yaml", genotype = config['GENOME']),
        expand("{genotype}/refine_prediction/mikado_prepared.gtf", genotype = config['GENOME']),
        expand("{genotype}/refine_prediction/mikado_prepared.fasta", genotype = config['GENOME']),
        expand("{genotype}/refine_prediction/mikado_transcripts.orfs.gff", genotype = config['GENOME']),
        expand("{genotype}/refine_prediction/blast_sensitive.mikado_transcripts.tsv.gz", genotype =  config['GENOME']),
        expand("{genotype}/refine_prediction/mikado.db", genotype =  config['GENOME']),
        expand("{genotype}/{genotype}.mikado_refined_prediction."+RUN+".monoloci.gff3",genotype =  config['GENOME']),
        expand("{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.gff3",genotype =  config['GENOME']),
        expand("{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.cds.fa",genotype =  config['GENOME']),
        expand("{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.aa.fa",genotype =  config['GENOME']),
# # # 
# 


rule convert_supported2EVM:
    input:
        gff = "{genotype}/augustus.hints.all_combined.supported.gff3",
    output:
        gff = "{genotype}/evm.abinitio.supported.gff",
    params:
        job_name = "converting",
        loge = "logs/{genotype}.convert_supported2EVM.log.e",
        logo = "logs/{genotype}.convert_supported2EVM.log.o",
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
        "Converting augustus supported to EVM"
    log:
        "logs/{genotype}.convert_supported2EVM.log"
    shell:
        "~/tools/EVidenceModeler-v2.1.0/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl "
        "{input.gff} "
        "| sed 's/Augustus/AUGSUPP/' "
        "> {output.gff}"

rule convert_TSEBRA2EVM:
    input:
        gff = "{genotype}/augustus.hints.all_combined.tsebra.gff3",
    output:
        gff = "{genotype}/evm.abinitio.tsebra.gff",
    params:
        job_name = "converting",
        loge = "logs/{genotype}.convert_tsebra2EVM.log.e",
        logo = "logs/{genotype}.convert_tsebra2EVM.log.o",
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
        "Converting augustus tsebra to EVM"
    log:
        "logs/{genotype}.convert_tsebra2EVM.log"
    shell:
        "~/tools/EVidenceModeler-v2.1.0/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl "
        "{input.gff} "
        "| sed 's/Augustus/TSEBRA/' "
        "> {output.gff}"



rule convert_augustus2EVM:
    input:
        gff = "{genotype}/augustus.hints.all_combined.gff3",
    output:
        gff = "{genotype}/evm.abinitio.gff",
    params:
        job_name = "converting",
        loge = "logs/{genotype}.convert_augustus2EVM.log.e",
        logo = "logs/{genotype}.convert_augustus2EVM.log.o",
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
        "Converting augustus to EVM"
    log:
        "logs/{genotype}.convert_augustus2EVM.log"
    shell:
        "~/tools/EVidenceModeler-v2.1.0/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl "
        "{input.gff} "
        "> {output.gff}"

rule convert_helixer2EVM:
    input:
        gff = "{genotype}/{genotype}.helixer.combined.gff3"
    output:
        gff = "{genotype}/evm.abintio.helixer.gff"
    params:
        job_name = "converting",
        loge = "logs/{genotype}.convert_helixerEVM.log.e",
        logo = "logs/{genotype}.convert_helixer2EVM.log.o",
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
        "Converting augustus to EVM"
    log:
        "logs/{genotype}.convert_helixer2EVM.log"
    shell:
        "~/tools/EVidenceModeler-v2.1.0/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl "
        "{input.gff} "
        "| sed 's/Augustus/HELIXER/g' "
        "> {output.gff}"


rule combine_augustus_mikado2EVM:
    input:
        gff1 = "{genotype}/evm.abinitio.gff",
        gff2 = "{genotype}/evm.abinitio.supported.gff",
        gff3 = "{genotype}/mikado_transcripts.loci.gff3",
        gff4 = "{genotype}/evm.abinitio.tsebra.gff",
        gff5 = "{genotype}/evm.abintio.helixer.gff",
    output:
        gff = "{genotype}/evm.abinitio_gene_predictions.gff",
    params:
        job_name = "converting",
        loge = "logs/{genotype}.combine_augustus_mikado2EVM.log.e",
        logo = "logs/{genotype}.combine_augustus_mikado2EVM.log.o",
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
        "Combining augustus to EVM"
    log:
        "logs/{genotype}.combine_augustus_mikado2EVM.log"
    shell:
        "cat "
        "{input.gff1} "
        "{input.gff2} "
        "{input.gff3} "
        "{input.gff4} "
        "{input.gff5} "
        "> {output.gff}"
# 
# protein
rule convert_miniport2EVM_ALN:
    input:
        gff = "{genotype}/{genotype}."+PROT+".miniprot.gff",
    output:
        gff = "{genotype}/evm.miniprot_aln.gff",
    params:
        job_name = "converting",
        loge = "logs/{genotype}.convert_miniprot2EVM.log.e",
        logo = "logs/{genotype}.convert_miniprot2EVM.log.o",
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
        "Converting miniprot to EVM"
    log:
        "logs/{genotype}.convert_miniprot2EVM.log"
    shell:
        "python "
        "~/tools/EVidenceModeler-v2.1.0/EvmUtils/misc/miniprot_GFF_2_EVM_alignment_GFF3.py "
        "{input.gff} "
        "> {output.gff} "
# 
# transcripts
rule convert_stringtie2EVM:
    input:
        gff = "{genotype}/stringtie.merged.junc_flt.gtf",
    output:
        gff = "{genotype}/evm.stringtie_transcripts.gff",
    params:
        job_name = "converting",
        evidence = "stringtie",
        loge = "logs/{genotype}.convert_transcripts2EVM.log.e",
        logo = "logs/{genotype}.convert_transcripts2EVM.log.o",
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
        "Converting transcripts to EVM"
    log:
        "logs/{genotype}.convert_transcripts2EVM.log"
    shell:
        "~/tools/EVidenceModeler-v2.1.0/EvmUtils/misc/align_GTF_to_align_GFF3.pl "
        "{input.gff} "
        "{params.evidence} "
        "> {output.gff} "

# 
rule write_weights:
    input:
        abinitio = "{genotype}/evm.abinitio_gene_predictions.gff",
        prot = "{genotype}/evm.miniprot_aln.gff",
        stringtie = "{genotype}/evm.stringtie_transcripts.gff",
    output:
        w = "{genotype}/evm.weights.txt",
    params:
        job_name = "writeWeights",
        augustus_weight = 2,
        augsupp_weight = 10,
        tsebra_weight = 5,
        helixer_weight = 10,
        prot_weight = 4,
        stringtie_weight = 8,
        other_weight = 10,
        loge = "logs/{genotype}.write_weights.log.e",
        logo = "logs/{genotype}.write_weights.log.o",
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
        "Writing weights file"
    log:
        "logs/{genotype}.write_weights.log"
    run:
        with open(output.w, "w") as fout:
            print("ABINITIO_PREDICTION\tAugustus\t"+str(params.augustus_weight),file = fout) # line for augustus
            print("ABINITIO_PREDICTION\tAUGSUPP\t"+str(params.augsupp_weight),file = fout) # line for augustus supported
            print("ABINITIO_PREDICTION\tTSEBRA\t"+str(params.tsebra_weight),file = fout) # line for augustus supported
            print("PROTEIN\tminiprot_protAln\t"+str(params.prot_weight),file = fout) # line for prots
            print("TRANSCRIPT\tstringtie\t"+str(params.stringtie_weight),file = fout) # line for stringtie
            print("OTHER_PREDICTION\tMikado_loci\t"+str(params.other_weight),file = fout) # line for mikado
            print("OTHER_PREDICTION\tMikado_loci\t"+str(params.other_weight),file = fout) # line for mikado
            print("OTHER_PREDICTION\tHELIXER\t"+str(params.other_weight),file = fout) # line for Helixer; as other prediction

#                 
#         
rule runEVM:
    input:
        gp = "{genotype}/evm.abinitio_gene_predictions.gff",
        prot = "{genotype}/evm.miniprot_aln.gff",
        stringtie = "{genotype}/evm.stringtie_transcripts.gff",
        w = "{genotype}/evm.weights.txt",
        repeats = lambda wildcards: config['EDTA'][wildcards.genotype],
        genome = "{genotype}/{genotype}.fa"
    output:
        gff = "{genotype}/{genotype}."+RUN+".EVM.gff3",
        prot = "{genotype}/{genotype}."+RUN+".EVM.pep",
    params:
        job_name = "wyoming",
        segmentSize = 900000,
        overlapSize = 50000,
        sample_id = "{genotype}."+RUN,
        genome = "{genotype}.fa",
        w = "evm.weights.txt",
        gp = "evm.abinitio_gene_predictions.gff",
        prot = "evm.miniprot_aln.gff",
        stringtie = "evm.stringtie_transcripts.gff",
        loge = "logs/{genotype}.evm.log.e",
        logo = "logs/{genotype}.evm.log.o",
    threads: 32
    resources:
        mem_mb = 256000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 32,
        threads = 32,
        time = 2880,
    message:
        "Running EVM2"
    log:
        "logs/{genotype}.evm.log"
    run:
        os.chdir(wildcards.genotype)
        print(os.getcwd())
        shell("~/tools/EVidenceModeler-v2.1.0/EVidenceModeler "
        "--repeats {input.repeats} "
        "--sample_id {params.sample_id} "
        "--genome {params.genome} "
        "--weights {params.w} "
        "--gene_predictions {params.gp} "
        "--protein_alignments {params.prot} "
        "--transcript_alignments {params.stringtie} "
        "--CPU {resources.threads} "
        "-S "
        # "--report_ELM "
        "--segmentSize {params.segmentSize} "
        "--overlapSize {params.overlapSize} ")
        os.chdir('../')

rule removeELM:
    input:
        evm = "{genotype}/{genotype}."+RUN+".EVM.gff3",
    output:
        evm = "{genotype}/{genotype}."+RUN+".EVM.no_ELM.gff3",
    params:
        job_name = "removeELM",
        loge = "logs/{genotype}.evm_removeELM.log.e",
        logo = "logs/{genotype}.evm_removeELM.log.o",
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
        "Remove ELM"
    log:
        "logs/{genotype}.evm_removeELM.log"
    shell:
        "grep -Pv \"\tEVM_elm\t\" {input.evm} > {output.evm} "
    




# refine
rule write_tbl:
    input:
        augsup = "{genotype}/augustus.hints.all_combined.supported.gff3",
        evm = "{genotype}/{genotype}."+RUN+".EVM.no_ELM.gff3",
        mik = "{genotype}/mikado_transcripts.loci.gff3",
        prot = "{genotype}/{genotype}.uniref_plants_c50.miniprot.gff",
        TSEBRA = "{genotype}/augustus.hints.all_combined.tsebra.gff3",
        helixer = "{genotype}/{genotype}.helixer.combined.gff3",
    output:
        tbl = "{genotype}/refine_prediction/{genotype}.mikado.tbl",
    params:
        job_name = "write_table",
        gtf = "{genotype}/stringtie.merged.gtf",
        logo = "logs/{genotype}.refine_prediction_mik.write_tbl.log.o",
        loge = "logs/{genotype}.refine_prediction_mik.write_tbl.log.e",
    threads: 1
    resources:
        mem_mb = 2000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 60        
    message:
        "writing input table off"
    log:
        "logs/{genotype}.refine_prediction_mik.write_tbl.log"
    run:
        with open(output.tbl, "w") as fout:
                # print(input.TSEBRA,"TSEBRA","True","8","True","True","False","False",sep='\t',file=fout)
                print(input.augsup,"augsupp","True","8","True","True","False","False",sep='\t',file=fout)
                print(input.evm,"evm","True","8","True","True","False","False",sep='\t',file=fout)
                print(input.mik,"mik","True","5","False","True","False","False",sep='\t',file=fout)
                print(input.prot,"prot","True","5","False","True","False","False",sep='\t',file=fout)
                print(input.helixer,"helixer","True","8","True","True","False","False",sep='\t',file=fout)


rule configure:
    input:
        lst = "{genotype}/refine_prediction/{genotype}.mikado.tbl",
        genome = "{genotype}/{genotype}.fa",
        junc = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        yaml = "{genotype}/refine_prediction/{genotype}.mikado.config.yaml"
    params:
        job_name = "configure",
        mode = "permissive",
        score = "plant.yaml",
        bt = BLASTFASTA,
        loge = "logs/{genotype}.refine_prediction_mik.config.log.e",
        logo = "logs/{genotype}.refine_prediction_mik.config.log.o",
        outdir = "{genotype}/refine_prediction",
        threads = 1
    threads: 1
    resources:
        mem_mb = 2000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 60        
    message:
        "Configuring mikado "
    log:
        "logs/{genotype}.refine_prediction_mik.config.log"
    shell:
        "mikado "
        "configure "
        "--list {input.lst} "
        "--reference {input.genome} "
        "--mode {params.mode} "
        "--scoring {params.score} "
        "--copy-scoring {params.score} "
        "-bt {params.bt} "
        "--junctions {input.junc} "
        "-od {params.outdir} "
        "{output.yaml}"



rule prepare:
    input:
        yaml = "{genotype}/refine_prediction/{genotype}.mikado.config.yaml",
    output:
        gtf = "{genotype}/refine_prediction/mikado_prepared.gtf",
        fasta = "{genotype}/refine_prediction/mikado_prepared.fasta",
#         log = "{genotype}/prepare.log"
    params:
        job_name = "prepare",
        loge = "logs/mikado.refine_prediction_mik.prepare.log.e",
        logo = "logs/mikado.refine_prediction_mik.prepare.log.o",
        threads = 8
    threads: 8
    resources:
        mem_mb = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 8,
        threads = 8,
        time = 480        
    message:
        "Preparing mikado "
    log:
        "logs/{genotype}.mikado.refine_prediction_mik.prepare.log"
    shell:
        "mikado "
        "prepare "
        "-p {resources.threads} "
        "--out {output.gtf} "
        "--out_fasta {output.fasta} "
        "--json-conf {input.yaml}"

rule prodigal:
    input:
        fasta = "{genotype}/refine_prediction/mikado_prepared.fasta",
    output:
        orfs = "{genotype}/refine_prediction/mikado_transcripts.orfs.gff",
    params:
        job_name = "prodigal",
        threads = 1,
        logo = "logs/{genotype}.refine_prediction.prodigal.log.o",
        loge = "logs/{genotype}.refine_prediction.prodigal.log.e",
    threads: 1
    resources:
        mem_mb = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480        
    message:
        "identifing ORFs"
    log:
        "logs/{genotype}.refine_prediction.prodigal.log"
    shell:
        "prodigal "
        "-i {input.fasta} "
        "-g 1 "
        "-o {output.orfs} "
        "-f gff "


rule diamond:
    input:
        fasta = "{genotype}/refine_prediction/mikado_prepared.fasta"
    output:
        blx = "{genotype}/refine_prediction/blast_sensitive.mikado_transcripts.tsv.gz"
    params:
        job_name = "blofelding",
        DB = BLASTFASTA,
        threads = 16,
        logo = "logs/{genotype}.refine_prediction.blofelding.log.o",
        loge = "logs/{genotype}.refine_prediction.blofelding.log.e",
    threads: 16
    resources:
        mem_mb = 64000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 16,
        threads = 16,
        time = 480        
    message:
        "blofelding"
    log:
        "logs/{genotype}.refine_prediction.blofelding.log"
    shell:
        "diamond "
        "blastx "
        "--threads {resources.threads} "
        "--query {input.fasta} "
        "--outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore ppos btop "
        "--max-target-seqs 10 "
        "--matrix blosum62 "
        "--evalue 1.0e-03 "
        "--db {params.DB}.dmnd "
        "--salltitles "
        "--sensitive "
        "--compress 1 "
        "--out {output.blx} "


rule serialise:
    input:
         blx = "{genotype}/refine_prediction/blast_sensitive.mikado_transcripts.tsv.gz",
         orfs = "{genotype}/refine_prediction/mikado_transcripts.orfs.gff",
         yaml = "{genotype}/refine_prediction/{genotype}.mikado.config.yaml",
         fasta = "{genotype}/refine_prediction/mikado_prepared.fasta",
         gtf = "{genotype}/refine_prediction/mikado_prepared.gtf",
         junc = "{genotype}/portcullis/portcullis.flt.pass.junctions.bed",
    output:
        db = "{genotype}/refine_prediction/mikado.db",
    params:
        job_name = "serialise",
        loge = "logs/mikado.refine_prediction_mik.serialise.log.e",
        logo = "logs/mikado.refine_prediction_mik.serialise.log.o",
        threads = 4,
        blastdb = BLASTFASTA,
    threads: 4
    resources:
        mem_mb = 64000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
        time = 480        
    message:
        "mikado serialise"
    log:
        "logs/{genotype}.mikado.refine_prediction_mik.serialise.log"
    shell:
        "mikado "
        "serialise "
        "-p {params.threads} "
        " --json-conf {input.yaml} "
        "--tsv {input.blx} "
        "--orfs {input.orfs} "
        "--transcripts {input.fasta} "
        "--blast_targets {params.blastdb} "
        "--junctions {input.junc} "
        "{wildcards.genotype}/transcripts/mikado.db "

rule pick:
    input:
         yaml = "{genotype}/refine_prediction/{genotype}.mikado.config.yaml",
         db = "{genotype}/refine_prediction/mikado.db",
    output:
        loci = "{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.gff3",
        mono = "{genotype}/{genotype}.mikado_refined_prediction."+RUN+".monoloci.gff3",
    params:
        job_name = "picking",
        loge = "logs/mikado.refine_prediction_mik.pick.log.e",
        logo = "logs/mikado.refine_prediction_mik.pick.log.o",
        threads = 4,
        mono = "{genotype}.mikado_refined_prediction."+RUN+".monoloci.gff3",
        loci = "{genotype}.mikado_refined_prediction."+RUN+".loci.gff3",
        outdir = "{genotype}",
    threads: 4
    resources:
        mem_mb = 16000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 4,
        threads = 4,
        time = 480        
    message:
        "mikado picking "
    log:
        "logs/{genotype}.mikado.refined_prediction_mik.pick.log"
    shell:
        "mikado "
        "pick "
        "-p {params.threads} "
        " --json-conf {input.yaml} "
        "-db {input.db} "
        "--monoloci-out {params.mono} "
        "--loci-out {params.loci} "
        "-od {params.outdir} "
        

rule write_cds:
    input:
         loci = "{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.gff3",
         genome = "{genotype}/{genotype}.fa",
    output:
        cds = "{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.cds.fa",
    params:
        job_name = "write_cds",
        loge = "logs/mikado.refined_prediction_mik.write_cds.log.e",
        logo = "logs/mikado.refined_prediction_mik.write_cds.log.o",
        threads = 1,
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480        
    message:
        "writing cds "
    log:
        "logs/{genotype}.mikado.refined_prediction_mik.write_cds.log"
    shell:
        "gffread "
        "-g {input.genome} "
        "{input.loci} "
        "-x {output.cds} "


rule write_proteins:
    input:
        cds = "{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.cds.fa",
    output:
        prot = "{genotype}/{genotype}.mikado_refined_prediction."+RUN+".loci.aa.fa",
    params:
        job_name = "write_cds",
        loge = "logs/mikado.refined_prediction_mik.write_prot.log.e",
        logo = "logs/mikado.refined_prediction_mik.write_prot.log.o",
        threads = 1,
    threads: 1
    resources:
        mem_mb = 8000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1,
        time = 480        
    message:
        "writing protein"
    log:
        "logs/{genotype}.mikado.refined_prediction_mik.write_aa.log"
    run:
        with open(output.prot, "w") as outfile:
            for record in SeqIO.parse(input.cds, "fasta"):
                if len(str(record.seq)) % 3 == 0:
                    tmprecord = SeqRecord(record.seq.translate(), id=record.id, description="")
                    SeqIO.write(tmprecord, outfile, "fasta")




