Update config.yaml and other relevant files, then run each pipeline as follows:
```
snakemake --snakefile <pipeline> --cores 64 --use-conda --configfile config.yaml
```
In short, run in this order: 
1. 1_initial_filtering.smk
2. 2_concatenate_and_build.smk
3. weebill_db.smk (builds the weebill two-stage database of the viral genome reps, which 3_build_mpkg.smk bundles)
4. 3_build_mpkg.smk

To generate viral proteins and transcripts, run prodigal-gv on all viral genome representatives.

The viral taxonomy file is generated as a tab-separated genome ID to taxonomy list:
```
{Genome ID} d__{domain};p__{phylum};c__{class};o__{order};f__{family};g__{genus};s__{species}
```

To generate the gtdb_proviruses file, run genomad end-to-end on all GTDB genome representatives, and concatenate the resulting {genome}virus_summary.tsv file. This is required for masking proviral regions and viral contamination for off-target sequences. 

Off-target protein sequences and taxonomy were sourced from GTDB r214.

To bundle the weebill database into an existing (v6+) metapackage instead of rebuilding it, set `weebill_input_metapackage` and `weebill_output_metapackage` in the config and run `pixi run snakemake --snakefile weebill_db.smk --configfile config.yaml --cores 8`. Genome file names (minus extension) must be the genome IDs in the metapackage's read names (`<marker>~<genome ID>`), since that is how `lyrebird pipe` maps weebill's genomes to taxonomy.
