#############
### Setup ###
#############
"""
Steps:
Create and activate base environment (env.yml)
Update config.yaml
Run `snakemake --cores 64 --use-conda`
"""

# TODO: Reference sequences in the spkgs should be named like standard SingleM's,
# '<marker>~<genome>‡<gene>' (as 'singlem supplement' writes them), so that the
# genome a sequence came from is delimited by the '‡' and can be recovered
# reliably by genome_key_from_read_name in singlem/metapackage_read_name_store.py.
# Lyrebird metapackages instead name them '<marker>~<genome ID>', which is only
# matched to weebill genomes by a final fallback that takes everything after the
# '~'. Naming with the '‡' has not yet been implemented here, so croak rather than
# build another metapackage in the old format.
raise Exception(
    "3_build_mpkg.smk should name reference sequences '<marker>~<genome>‡<gene>' like standard "
    "SingleM, but this has not yet been implemented. See the note at the top of 3_build_mpkg.smk.")

import pandas as pd
import os
# import shutil

output_dir = config["output_dir"]
if not os.path.exists(output_dir):
    os.mkdir(output_dir)
logs_dir = output_dir + "/logs"
if not os.path.exists(logs_dir):
    os.mkdir(logs_dir)
scripts_dir = output_dir + "/qsub_scripts"
if not os.path.exists(scripts_dir):
    os.mkdir(scripts_dir)
hmms_and_names = pd.read_csv(output_dir + "/hmms_and_names_roundrobin.tsv", sep="\t").set_index("gene", drop=False)

localrules: all, lyrebird_transcripts

rule all:
    input:
        output_dir + "/metapackage.done"

##############################
# Final metapackage creation #
##############################
rule chainsaw:
    input:
        spkg = output_dir + "/regenerate/{spkg}.spkg",
    output:
        directory(output_dir + "/chainsaw/{spkg}.spkg"),
    log:
        log = output_dir + "/logs/chainsaw/{spkg}.log"
    resources:
        mem_mb = 4 * 1024,
        runtime = 8 * 60
    conda:
        "envs/singlem.yml"
    shell:
        "singlem chainsaw --input-singlem-package {input.spkg} --output-singlem-package {output} 2> {log}"

rule create_draft_metapackage:
    input:
        packages = expand(output_dir + "/chainsaw/{spkg}.spkg", spkg=hmms_and_names.index),
    output:
        metapackage = directory(output_dir + "/draft_" + config["output_metapackage"]),
        done = output_dir + "/draft_metapackage.done"
    threads: 1
    log:
        logs_dir + "/draft_metapackage.log"
    resources:
        mem_mb = 32 * 1024,
        runtime = 24 * 2 * 60
    conda:
        "singlem"
    # The prefilter is run without --target-indexed (so no seed index is built
    # with --makeidx-sensitivity-params): against this small prefilter DB that
    # made the prefilter ~4x slower, and dropping it changed the profile less
    # than run-to-run noise.
    shell:
        "singlem metapackage "
        "--singlem-packages {input.packages} "
        "--no-nucleotide-sdb "
        "--no-taxon-genome-lengths "
        "--diamond-prefilter-performance-parameters '--block-size 0.5 -c1 --sensitive' "
        "--metapackage {output.metapackage} "
        "--threads {threads} "
        "&> {log}; "
        "touch {output.done}"

rule Lyrebird_transcripts:
    """
    Run lyrebird on transcript sequences to generate a 
    sequence database for nucleotide-level taxonomy assignment.
    """
    input:
        transcript_fastas = config["viral_genome_fna_reps"],
        metapackage = output_dir + "/draft_metapackage.smpkg",
        done = output_dir + "/draft_metapackage.done"
    output:
        dir = temp(directory(output_dir + "/transcripts")),
        script_dir = temp(directory(scripts_dir + "/lyrebird_transcripts")),
        touch = output_dir + "/transcripts.done"
    params:
        logs = logs_dir + "/transcripts",
    threads: 64
    conda:
        "envs/singlem.yml"
    log:
        logs = logs_dir + "/lyrebird_transcripts.log",
    script:
        "scripts/lyrebird_transcripts.py"

rule assign_taxonomy:
    input:
        touch = output_dir + "/transcripts.done",
        metapackage = output_dir + "/draft_metapackage.smpkg",
    output:
        output_dir + "/assign_taxonomy/transcripts.otu_table.tsv"
    params:
        input_dir = output_dir + "/transcripts",
        viral_taxonomy = config["viral_tax"],
    conda:
        "envs/singlem.yml"
    log:
        logs = logs_dir + "/assign_taxonomy.log"
    resources:
        mem_mb = 8 * 1024,
        runtime = 8 * 60
    script:
        "scripts/assign_viral_taxonomy.py"

rule make_sdb:
    input:
        output_dir + "/assign_taxonomy/transcripts.otu_table.tsv"
    output:
        directory(output_dir + "/taxonomy/transcripts.sdb")
    threads: 1
    log:
        logs_dir + "/taxonomy/makedb.log"
    conda:
        "envs/singlem.yml"
    resources:
        mem_mb = 8 * 1024,
        runtime = 1 * 60
    shell:
        "singlem makedb "
        "--otu-table {input} "
        "--db {output} "
        "--threads {threads} "
        "&> {log}"

rule create_Lyrebird_metapackage:
    input:
        packages = expand(output_dir + "/chainsaw/{spkg}.spkg", spkg=hmms_and_names.index),
        sdb = output_dir + "/taxonomy/transcripts.sdb",
        # Built by weebill_db.smk
        weebill_db = output_dir + "/weebill/" + config.get("weebill_db_name", "lyrebird_viral") + ".syl2db",
    output:
        metapackage = directory(output_dir + "/metapackage/" + config["output_metapackage"]),
        done = output_dir + "/metapackage.done"
    params:
        weebill_c = config.get("weebill_c", 100),
    log:
        logs_dir + "/metapackage.log"
    threads: 1
    resources:
        mem_mb = 32 * 1024,
        runtime = 24 * 2 * 60
    conda:
        "singlem"
    # The prefilter is run without --target-indexed (so no seed index is built
    # with --makeidx-sensitivity-params): against this small prefilter DB that
    # made the prefilter ~4x slower, and dropping it changed the profile less
    # than run-to-run noise.
    shell:
        "singlem metapackage "
        "--singlem-packages {input.packages} "
        "--nucleotide-sdb {input.sdb} "
        "--no-taxon-genome-lengths "
        "--diamond-prefilter-performance-parameters '--block-size 0.5 -c1 --sensitive' "
        "--calculate-average-num-genes-per-species "
        "--weebill-db {input.weebill_db} "
        "--weebill-c {params.weebill_c} "
        "--metapackage {output.metapackage} "
        "--threads {threads} "
        "&> {log}; "
        "touch {output.done}"