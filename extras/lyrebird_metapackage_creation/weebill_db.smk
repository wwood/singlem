"""
Build a weebill two-stage database (.syl2db) of the Lyrebird viral genome
representatives, for k-mer based phage profiling alongside a Lyrebird metapackage
(e.g. 'lyrebird condense --weebill-profile ...').

Run from this directory with:

    pixi run snakemake --snakefile weebill_db.smk --configfile config_0.4.0.yaml --cores 8

Config keys:
    weebill_genomes:  directory of viral genome fasta files, one genome per file.
                      Genome file basenames (minus extension) should be the genome
                      IDs used in viral_tax, since that is how weebill's genomes are
                      mapped back to taxonomy.
    weebill_c:        subsampling rate -c (default 100). It is baked into the
                      database, and reads must be sketched at the same -c. 100
                      matches the SingleM metapackages' bundled databases, so one
                      read sketch serves both.
    weebill_db_name:  basename of the output database (default lyrebird_viral).
    output_dir:       as for the other pipelines.

Optionally, to bundle the database into a copy of an existing (v6+) Lyrebird
metapackage, making it v7 with a DuckDB read name store, without rebuilding it (3_build_mpkg.smk instead bundles it
when building from scratch):
    weebill_input_metapackage:   the metapackage (or its .zb directory) to copy.
    weebill_output_metapackage:  where to write the copy.
"""

output_dir = config["output_dir"]
logs_dir = output_dir + "/logs"
benchmark_dir = output_dir + "/benchmarks"
weebill_dir = output_dir + "/weebill"

weebill_c = config.get("weebill_c", 100)
weebill_db_name = config.get("weebill_db_name", "lyrebird_viral")
weebill_genome_extensions = config.get("weebill_genome_extensions", ["*.fna.gz", "*.fa.gz", "*.fasta.gz", "*.fna", "*.fa", "*.fasta"])

localrules: all, weebill_genome_list

weebill_syl2db = weebill_dir + "/" + weebill_db_name + ".syl2db"

rule all:
    input:
        weebill_syl2db,
        [config["weebill_output_metapackage"]] if "weebill_output_metapackage" in config else [],

rule weebill_genome_list:
    input:
        dir = config["weebill_genomes"],
    output:
        genome_list = weebill_dir + "/genome_list.txt",
    params:
        find_args = " -o ".join("-name '{}'".format(e) for e in weebill_genome_extensions),
    log:
        logs_dir + "/weebill/genome_list.log"
    shell:
        "(find -L {input.dir} -maxdepth 1 \\( {params.find_args} \\) | sort > {output.genome_list} && "
        "test -s {output.genome_list} && "
        "echo \"$(wc -l < {output.genome_list}) genomes\") &> {log}"

rule weebill_sketch_genomes:
    input:
        genome_list = weebill_dir + "/genome_list.txt",
    output:
        syldb = weebill_dir + "/" + weebill_db_name + ".syldb",
    params:
        out_name = weebill_dir + "/" + weebill_db_name,
        c = weebill_c,
    threads: 8
    resources:
        mem_mb = 16 * 1024,
        runtime = 12 * 60,
    benchmark:
        benchmark_dir + "/weebill_sketch_genomes.benchmark"
    log:
        logs_dir + "/weebill/sketch_genomes.log"
    shell:
        "weebill sketch --gl {input.genome_list} -c {params.c} -t {threads} -o {params.out_name} &> {log}"

rule weebill_db_convert:
    input:
        syldb = weebill_dir + "/" + weebill_db_name + ".syldb",
    output:
        syl2db = weebill_dir + "/" + weebill_db_name + ".syl2db",
    params:
        out_name = weebill_dir + "/" + weebill_db_name,
    threads: 8
    resources:
        mem_mb = 16 * 1024,
        runtime = 12 * 60,
    benchmark:
        benchmark_dir + "/weebill_db_convert.benchmark"
    log:
        logs_dir + "/weebill/db_convert.log"
    shell:
        "weebill db-convert {input.syldb} -t {threads} -o {params.out_name} &> {log}"

rule bundle_weebill_db:
    input:
        metapackage = config.get("weebill_input_metapackage", []),
        syl2db = weebill_syl2db,
    output:
        metapackage = directory(config.get("weebill_output_metapackage", "unused")),
    params:
        c = weebill_c,
        # The SingleM repository, whose pixi environment and code convert the read
        # name store, since this pipeline's environment has no singlem.
        repo = workflow.basedir + "/../..",
    resources:
        mem_mb = 8 * 1024,
        runtime = 2 * 60,
    benchmark:
        benchmark_dir + "/bundle_weebill_db.benchmark"
    log:
        logs_dir + "/weebill/bundle_weebill_db.log"
    shell:
        # v7 metapackages built from scratch have a DuckDB read name store with a
        # genome_taxonomy table, so convert the copied v6 SQLite store to match,
        # then remove it, since CONTENTS.json no longer points to it.
        "(python {workflow.basedir}/scripts/bundle_weebill_db.py --input-metapackage {input.metapackage} "
        "--weebill-db {input.syl2db} --weebill-c {params.c} --output-metapackage {output.metapackage} && "
        "pixi run --manifest-path {params.repo}/pixi.toml python {params.repo}/extras/add_genome_taxonomy_table.py "
        "--metapackage {output.metapackage} && "
        "grep -q '\"sqlite_db_path_key\": \"read_taxonomies.duckdb\"' {output.metapackage}/CONTENTS.json && "
        "rm -f {output.metapackage}/read_taxonomies.sqlite3) &> {log}"
