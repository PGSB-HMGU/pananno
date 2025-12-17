#submit to cluter: --reason -p --cluster "sbatch -p cpu_p -N {resources.nodes} --cpus-per-task {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} --time {resources.time} --qos cpu_normal {resources.XTRA}" --jobs 100 --resources load=100 --restart-times 1 --latency-wait 120 --max-jobs-per-second 7 --max-status-checks-per-second 7 --cluster-cancel scancel
from Bio import SeqIO
import os,re,sys,glob,csv
from itertools import chain, islice
from snakemake.utils import min_version
min_version("6.0")


module makeProject:
    snakefile:
        # here, it is also possible to provide a plain raw URL like "https://github.com/snakemake-workflows/dna-seq-gatk-variant-calling/raw/v2.0.1/workflow/Snakefile"
        # "workflow/rules/make_project2.smk"
        "/home/pgsb/thomas.lux/workbench/pananno/workflow/rules/make_project2.smk"
    config: config

module EDTA:
    snakefile:
        "workflow/rules/EDTA.smk"
    config: config

module helixer:
    snakefile:
        "workflow/rules/helixer.smk"
    config: config

# module rnaseq:
#     snakefile:
#         "workflow/rules/rnaseq.smk"
#     config: config
# #     prefix: "rnaseq"

# module miniprot:
#     snakefile:
#         "workflow/rules/miniprot.smk"
#     config: config
# #     prefix: "miniprot"

# module minimap2:
#     snakefile:
#         "workflow/rules/minimap2.smk"
#     config: config
    
# module transcripts:
#     snakefile:
#         "workflow/rules/transcripts.smk"
#     config: config    

# module hints:
#     snakefile:
#         "workflow/rules/hints.smk"
#     config: config

# module abinitio:
#     snakefile:
#         "workflow/rules/abinitio.smk"
#     config: config

# module combine_predictions:
#     snakefile:
#         "workflow/rules/combine_predictions.smk"
#     config: config


use rule * from makeProject as makeProject_*
use rule * from EDTA as EDTA_*
use rule * from helixer as helixer_*
# use rule * from rnaseq as rnaseq_*
# use rule * from miniprot as miniprot_*
# use rule * from minimap2 as minimap2_*
# use rule * from transcripts as transcripts_*
# use rule * from hints as hints_*
# use rule * from abinitio as abinitio_*
# use rule * from combine_predictions as combine_predictions_*


rule all:
    input:
        rules.makeProject_all.input,
        # rules.EDTA_all.input,
        rules.helixer_all.input,
        # rules.rnaseq_all.input,
        # rules.transcripts_all.input,
        # rules.minimap2_all.input,
        # rules.miniprot_all.input,
        # rules.hints_all.input,
        # rules.abinitio_all.input,
        # rules.combine_predictions_all.input,
    default_target: True
