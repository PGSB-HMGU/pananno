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
        expand("{genotype}/evm.abinitio.supported.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.abinitio.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.uniref_plants_c50.miniprot_aln.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.stringtie_transcripts.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.abinitio_gene_predictions.gff", genotype = config['GENOME']),
        expand("{genotype}/evm.weights.txt", genotype = config['GENOME']),
        expand("{genotype}/{genotype}.run1.EVM.gff3", genotype = config['GENOME']),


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
        MB = 4000,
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
        MB = 4000,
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

rule combine_augustus_mikado2EVM:
    input:
        gff1 = "{genotype}/evm.abinitio.gff",
        gff2 = "{genotype}/evm.abinitio.supported.gff",
        gff3 = "{genotype}/mikado_transcripts.loci.gff3"
    output:
        gff = "{genotype}/evm.abinitio_gene_predictions.gff",
    params:
        job_name = "converting",
        loge = "logs/{genotype}.combine_augustus_mikado2EVM.log.e",
        logo = "logs/{genotype}.combine_augustus_mikado2EVM.log.o",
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
        "Combining augustus to EVM"
    log:
        "logs/{genotype}.combine_augustus_mikado2EVM.log"
    shell:
        "cat "
        "{input.gff1} "
        "{input.gff2} "
        "{input.gff3} "
        "> {output.gff}"
# 
# protein
rule convert_miniport2EVM_ALN:
    input:
        gff = "{genotype}/{genotype}.uniref_plants_c50.miniprot.gff",
    output:
        gff = "{genotype}/evm.uniref_plants_c50.miniprot_aln.gff",
    params:
        job_name = "converting",
        loge = "logs/{genotype}.convert_miniprot2EVM.log.e",
        logo = "logs/{genotype}.convert_miniprot2EVM.log.o",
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
        MB = 4000,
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
        prot = "{genotype}/evm.uniref_plants_c50.miniprot_aln.gff",
        stringtie = "{genotype}/evm.stringtie_transcripts.gff",
    output:
        w = "{genotype}/evm.weights.txt",
    params:
        job_name = "writeWeights",
        augustus_weight = 1,
        augsupp_weight = 10,
        prot_weight = 4,
        stringtie_weight = 4,
        other_weight = 10,
        loge = "logs/{genotype}.write_weights.log.e",
        logo = "logs/{genotype}.write_weights.log.o",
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
        "Writing weights file"
    log:
        "logs/{genotype}.write_weights.log"
    run:
        with open(output.w, "w") as fout:
            print("ABINITIO_PREDICTION\tAugustus\t"+str(params.augustus_weight),file = fout) # line for augustus
            print("ABINITIO_PREDICTION\tAUGSUPP\t"+str(params.augsupp_weight),file = fout) # line for augustus supported
            print("PROTEIN\tminiprot_protAln\t"+str(params.prot_weight),file = fout) # line for prots
            print("TRANSCRIPT\tstringtie\t"+str(params.stringtie_weight),file = fout) # line for stringtie
            print("OTHER_PREDICTION\tMikado_loci\t"+str(params.other_weight),file = fout) # line for mikado
#                 
#         
rule runEVM:
    input:
        gp = "{genotype}/evm.abinitio_gene_predictions.gff",
        prot = "{genotype}/evm.uniref_plants_c50.miniprot_aln.gff",
        stringtie = "{genotype}/evm.stringtie_transcripts.gff",
        w = "{genotype}/evm.weights.txt",
        repeats = lambda wildcards: config['EDTA'][wildcards.genotype],
        genome = "{genotype}/{genotype}.fa"
    output:
        gff = "{genotype}/{genotype}.run1.EVM.gff3",
    params:
        job_name = "wyoming",
        segmentSize = 900000,
        overlapSize = 50000,
        sample_id = "{genotype}.run1",
        genome = "{genotype}.fa",
        w = "evm.weights.txt",
        gp = "evm.abinitio_gene_predictions.gff",
        prot = "evm.uniref_plants_c50.miniprot_aln.gff",
        stringtie = "evm.stringtie_transcripts.gff",
        loge = "logs/{genotype}.evm.log.e",
        logo = "logs/{genotype}.evm.log.o",
    threads: 32
    resources:
        MB = 256000,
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
        "--report_ELM "
        "--segmentSize {params.segmentSize} "
        "--overlapSize {params.overlapSize} ")
        os.chdir('../')
