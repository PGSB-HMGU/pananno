# submit to cluster: --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 16 --max-jobs-per-second 10 --max-status-checks-per-second 10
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
        expand("{genome}/STAR_idx/{ext}", genome = GENOME, ext = ['chrName.txt','chrLength.txt','chrStart.txt','chrNameLength.txt','genomeParameters.txt','Genome','SA','SAindex']),


#decompress
rule decompres:
    input:
        fasta = lambda wildcards: GENOME[wildcards.genome],
    output:
        fasta = "{genome}/{genome}.fa",
    params:
        job_name = "decompressing",
        logo = WRK_DIR + "/decmpressing.log.o",
        loge = WRK_DIR + "/decompressing.log.e",
    threads: 1
    resources:
        MB = 4000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1
    message:
        "split"
    log:
        "{genome}.decompress.log"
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
#         limitGenomeGenerateRAM = '488148149330',
        limitGenomeGenerateRAM = '8000000000',
        threads = 1,
        job_name = "STAR_idx",
        logo = WRK_DIR + "/buildingSTARidx.log.o",
        loge = WRK_DIR + "/buildingSTARidx.log.e",
    threads: 1
    resources:
        MB = 256000,
        nodes = 1,
        Q = "pgsb",
        XTRA = "",
        load = 1,
        threads = 1
    message:
        "Building STAR index"
    run:
        shell("STAR --runThreadN {params.threads} "
        " --runMode genomeGenerate "
        "--outTmpDir {params.tmpdir} "
        "--genomeFastaFiles {input.fasta} "
        "--genomeDir {params.idx_dir} "
        "--genomeChrBinNbits {params.genomeChrBinNbits} "
        "--genomeSAindexNbases {params.genomeSAindexNbases} "
        "--limitGenomeGenerateRAM {params.limitGenomeGenerateRAM} ")


# # 
# # 
# #split 2 chr and scafs
# rule split2chr_scaffs:
#     input:
#         fasta = "{genome}/{genome}.fa",
#     output:
#         pseudochrs = "{genome}/{genome}.ps.fa",
#         scafs = "{genome}/{genome}.scaffolds.fa",
#     params:
#         job_name = "splitting",
#         logo = WRK_DIR + "/splitting.log.o",
#         loge = WRK_DIR + "/splitting.log.e",
#     threads: 1
#     resources:
#         MB = 4000,
#         nodes = 1,
#         Q = "pgsb",
#         XTRA = "",
#         load = 1,
#         threads = 1
#     message:
#         "split"
#     log:
#         "{genome}.split.log"
#     run:
#         seq = SeqIO.to_dict(SeqIO.parse(input.fasta, "fasta"))
#         with open(output.pseudochrs,"w") as fout:
#             for s in seq:
#                 if "chr" in seq[s].id:
#                     SeqIO.write(seq[s],fout,'fasta')
#         with open(output.scafs,"w") as fout:
#             for s in seq:
#                 if "chr" not in seq[s].id:
#                     SeqIO.write(seq[s],fout,'fasta')


# 
# #create  yaml file
# rule write_yaml:
#     input:
#         pseudochrs = "{genome}/{genome}.ps.fa",
#         scafs = "{genome}/{genome}.scaffolds.fa",
#     params:
#         species = "oat",
#         pseudochrs = "{genome}.ps.fa",
#         scafs = "{genome}.scaffolds.fa",
#         job_name = "write_config",
#         loge = WRK_DIR + "/write_config.log.e",
#         logo = WRK_DIR + "/write_config.log.o",
#     output:
#         yaml = "{genome}/{genome}.config.yaml",
#     resources:
#         MB = 4000,
#         nodes = 1,
#         Q = "pgsb",
#         XTRA = "",
#         load = 1,
#         threads = 1
#     message:
#         "writing config"
#     log:
#         "{genome}.config.log"
#     run:
#         with open(output.yaml,"w") as fout:
#             print("# config for {0}".format(wildcards.genome), file = fout)
#             print("species: {0}".format(params.species), file = fout)
#             print("accession: {0}".format(wildcards.genome), file = fout)
#             print("genome: {0}".format(params.pseudochrs), file = fout)
#             print("scaffolds: {0}".format(params.scafs), file = fout)
#             print("refprot: /nfs/pgsb/commons/databases/plant.annot/Evidences/refproteins4triticeae_Mar2017_filtered.fasta", file = fout)
#             print("isoseq:", file = fout)
#             print("rnaseq:", file = fout)

# 
# # combine genome + scaffolds
# rule combine_genome_scafs:
#     input:
#         pseudochrs = "{genome}/{genome}.ps.fa",
#         scafs = "{genome}/{genome}.scaffolds.fa",
#     output:
#         combined_fasta = "{genome}/{genome}.combined.fa"
#     params:
#         job_name = "combining",
#         logo = WRK_DIR + "/combine.log.o",
#         loge = WRK_DIR + "/combine.log.e",
#     threads: 1
#     resources:
#         MB = 4000,
#         nodes = 1,
#         Q = "pgsb",
#         XTRA = "",
#         load = 1,
#         threads = 1
#     log:
#         "{genome}.fasta_combine.log"
#     message:
#         "Combining genome + scaffolds"
#     shell:
#         "cat {input.pseudochrs} "
#         "{input.scafs} "
#         "|  sed 's/[[:blank:]].*//' "
#         "> {output.combined_fasta} "
# 
# 
# 
# # build STAR index
# rule STAR_idx:
#     input:
#         fasta =  "{genome}/{genome}.combined.fa"
#     output:
#         # idx = directory(STAR_DIR)
#         idx = multiext("{genome}/STAR_idx/", 'chrName.txt','chrLength.txt','chrStart.txt','chrNameLength.txt','genomeParameters.txt','Genome','SA','SAindex')
#     params:
#         idx_dir = "{genome}/STAR_idx/",
#         tmpdir = "{genome}/STAR_tmp/",
#         genomeChrBinNbits = '18',
#         genomeSAindexNbases = '14',
#         limitGenomeGenerateRAM = '488148149330',
#         threads = 1,
#         job_name = "STAR_idx",
#         logo = WRK_DIR + "/buildingSTARidx.log.o",
#         loge = WRK_DIR + "/buildingSTARidx.log.e",
#     threads: 1
#     resources:
#         MB = 256000,
#         nodes = 1,
#         Q = "pgsb",
#         XTRA = "",
#         load = 1,
#         threads = 1
#     message:
#         "Building STAR index"
#     run:
#         shell("STAR --runThreadN {params.threads} "
#         " --runMode genomeGenerate "
#         "--outTmpDir {params.tmpdir} "
#         "--genomeFastaFiles {input.fasta} "
#         "--genomeDir {params.idx_dir} "
#         "--genomeChrBinNbits {params.genomeChrBinNbits} "
#         "--genomeSAindexNbases {params.genomeSAindexNbases} "
#         "--limitGenomeGenerateRAM {params.limitGenomeGenerateRAM} ")
