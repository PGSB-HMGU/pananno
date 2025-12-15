# mamba install bioconda::snakemake-executor-plugin-cluster-generic
# submit to cluter: --executor cluster-generic --cluster-generic-submit-cmd "sbatch -p cpu_p -N 1 -n 1 --cpus-per-task {threads} -J {params.job_name} -e {params.loge} -o {params.logo} --mem {resources.mem_mb} {resources.XTRA}" --jobs 10 --resources load=100 --restart-times 1 --latency-wait 120 --local-cores 2 --max-jobs-per-second 7 --max-status-checks-per-second 7 -p --keep-going 

from Bio import SeqIO
import os,re,glob
# workflow



def getAssemblies():
    file_list = []
    for g in config['GENOME'].keys():
        files = glob.glob(g+'/genome_chunks/*.fa')
        # print(files)
        for f in files:
            name = os.path.basename(f)
            # print(name)
            file_list.append(name)
    # print(file_list)
    return file_list

rule all:
    input:
        expand("{genome}/EDTA/{chrs}.mod.EDTA.TEanno.gff3", genome = config['GENOME'], chrs = getAssemblies())
        

rule EDTA:
    input:
        # tbl = "{genome}/EDTA/IDs.csv",
        # genome = "{genome}/genome_chunks/{chrs}",
        # genome = getAssemblies
        lengths = "{genome}/{genome}.lengths",
        # getAssemblies()

    output:
        gff3 = "{genome}/EDTA/{chrs}.mod.EDTA.TEanno.gff3"
    params:
        job_name = "EDTA",
        loge = "logs/{genome}.EDTA.log.e",
        logo = "logs/{genome}.EDTA.log.o",
        threads = 16,
    threads: 16
    resources:
        mem_mb = 32000,
        threads = 16,
        slurm_partition=config['CLUSTER']['slurm_partition'],
        qos=config['CLUSTER']['qos_reservation'],
        slurm_extra=config['CLUSTER']['reservation']
    conda:
        "EDTA"
    log: 
        logs = "logs/{genome}.{chrs}.EDTA.log",
    message:
        "Running EDTA"
    shell:
        "EDTA.pl --threads {resources.threads} --anno 1 --overwrite 1 --genome ../../{input.genome} --force 1 "
        # r"""
        #     (
        #         set -uo pipefail

        #         cd makeProject/{wildcards.genome}/EDTA || exit 1

        #         # Run EDTA and capture exit code manually
        #         EDTA.pl \
        #             --threads {resources.threads} \
        #             --anno 1 \
        #             --overwrite 1 \
        #             --genome ../../{input.genome} \
        #             > {log} 2>&1
        #         status=$?

        #         cd ../..

        #         if [ $status -ne 0 ]; then
        #             echo "[ERROR] EDTA failed for {wildcards.genome} at $(date)" >> {log}
        #             # Create empty output so workflow can continue
        #             touch {output}
        #         fi
        #     ) || (
        #         # Outer fail-safe: if *anything* went wrong, make sure output exists and exit 0
        #         echo "[FATAL] Outer failure for {wildcards.genome} at $(date)" >> {log}
        #         touch {output}
        #     )

        #     # Always exit success so Snakemake considers rule completed
        #     exit 0
        #     """