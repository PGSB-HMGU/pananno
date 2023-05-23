#submit to cluter: snakemake -s /home/ibis/thomas.lux/workbench/plantanno/plantanno_v9.snakefile --reason --cluster "sbatch -p {resources.Q} -N {resources.nodes} -n {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.MB} {resources.XTRA}" --jobs 100 --resources load=100 --restart-times 1 --latency-wait 120 --max-jobs-per-second 7 --max-status-checks-per-second 7
from Bio import SeqIO
import os,re,sys,glob,csv
from itertools import chain, islice
from snakemake.utils import min_version
min_version("6.0")


module makeProject:
    snakefile:
        # here, it is also possible to provide a plain raw URL like "https://github.com/snakemake-workflows/dna-seq-gatk-variant-calling/raw/v2.0.1/workflow/Snakefile"
        "workflow/rules/make_project.smk"
    config: config

use rule * from makeProject as makeProject_*




rule all:
    input:
        rules.makeProject_all.input,