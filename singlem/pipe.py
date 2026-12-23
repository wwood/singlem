import logging
import os.path
import shutil
import extern
import itertools
import tempfile
import json
import re
import csv
import subprocess
import time
import sys
from tqdm import tqdm
from concurrent.futures import ThreadPoolExecutor, as_completed
from .metapackage import Metapackage
from .utils import OrfMUtils, finish_processes, terminate_processes, prepare_zstd_fifos, prepare_chunking_fifos, add_chunking_pipe, wrap_chunked_extraction_command
from .otu_table import OtuTable
from .known_otu_table import KnownOtuTable
from .sequence_classes import SeqReader
from .graftm_result import GraftMResult
from .placement_parser import PlacementParser
from .taxonomy_bihash import TaxonomyBihash
from .diamond_spkg_searcher import DiamondSpkgSearcher
from .pipe_sequence_extractor import PipeSequenceExtractor
from .kingfisher_sra import KingfisherSra
from .archive_otu_table import ArchiveOtuTable
from .taxonomy import *
from .otu_table_collection import StreamingOtuTableCollection, OtuTableCollection
from .genome_fasta_mux import GenomeFastaMux
from .frameshift_repair import resolve_ambiguous_windows, apply_variants, DEFAULT_MAX_FRAMESHIFT_REPAIR_DIVERGENCE

from graftm.sequence_extractor import SequenceExtractor
from graftm.greengenes_taxonomy import GreenGenesTaxonomy
from graftm.sequence_search_results import HMMSearchResult, SequenceSearchResult


DEFAULT_THREADS = 1

class SearchPipe:
    DEFAULT_MIN_ORF_LENGTH = 72
    DEFAULT_GENOME_MIN_ORF_LENGTH = 300
    DEFAULT_TRANSLATION_TABLE = 4
    DEFAULT_FILTER_MINIMUM_PROTEIN = 24
    DEFAULT_FILTER_MINIMUM_NUCLEOTIDE = 72
    DEFAULT_PREFILTER_PERFORMANCE_PARAMETERS = "--block-size 0.5 --target-indexed -c1"
    DEFAULT_DIAMOND_ASSIGN_TAXONOMY_PERFORMANCE_PARAMETERS = "--block-size 0.5 --target-indexed -c1"
    # Appended to the taxonomy assignment performance parameters taken from the
    # metapackage (or the default above), but not to those supplied by the
    # user. A small block size rescues DIAMOND issue #1008
    # (https://github.com/bbuchfink/diamond/issues/1008). Existing metapackages
    # (S5.4, GlobDB r232, lyrebird) embed --block-size 0.5, so this must come
    # after them, as diamond uses the last value given. The prefilter keeps
    # --block-size 0.5: it runs multi-threaded, where merging larger blocks
    # is faster.
    DIAMOND_ASSIGN_TAXONOMY_BLOCK_SIZE_PARAMETERS = "-b 0.02"
    DEFAULT_ASSIGNMENT_THREADS = 1
    DEFAULT_TAXONOMY_ASSIGNMENT_METHOD = SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD
    DEFAULT_HMMSEARCH_EVALUE = 1e-5
    DEFAULT_MAX_SPECIES_DIVERGENCE = 2
    # Mean length (bp) above which reads given as plain forward (unpaired) input
    # are considered long reads, and so are searched with DIAMOND's frameshift
    # mode.
    LONG_READ_LENGTH_THRESHOLD = 500
    # Whether DIAMOND is run in frameshift mode (--frameshift), as is needed for
    # long reads from error-prone technologies but slows down short read
    # processing. The prefilter and the taxonomy assignment must agree on this,
    # otherwise some reads that pass the prefilter are assigned no taxonomy.
    _frameshift = False

    def run(self, **kwargs):
        output_otu_table = kwargs.pop('otu_table', None)
        archive_otu_table = kwargs.pop('archive_otu_table', None)
        output_taxonomic_profile = kwargs.pop('output_taxonomic_profile', None)
        output_taxonomic_profile_krona = kwargs.pop('output_taxonomic_profile_krona', None)
        viral_profile_output = kwargs.pop('viral_profile_output', False)
        exclude_off_target_hits = kwargs.pop('exclude_off_target_hits', False)
        output_extras = kwargs.pop('output_extras', False)
        min_taxon_coverage = kwargs.pop('min_taxon_coverage', None)
        no_weebill = kwargs.pop('no_weebill', False)
        output_weebill_sketch = kwargs.pop('output_weebill_sketch', None)

        # The original read inputs, captured before run_to_otu_table consumes them,
        # so weebill can sketch them if the metapackage bundles a weebill database.
        weebill_forward_reads = kwargs.get('sequences')
        weebill_reverse_reads = kwargs.get('reverse_read_files')
        weebill_unsupported_input = kwargs.get('genomes') or kwargs.get('input_sra_files')
        weebill_threads = kwargs.get('threads')

        outputting_taxonomic_profile = output_taxonomic_profile or output_taxonomic_profile_krona
        if outputting_taxonomic_profile:
            original_tmpdir = tempfile.gettempdir()
        if outputting_taxonomic_profile and 'metapackage_path' not in kwargs:
            raise Exception("Must specify a metapackage to output a taxonomic profile")

        metapackage = self._parse_packages_or_metapackage(**kwargs)
        kwargs['metapackage_object'] = metapackage

        if outputting_taxonomic_profile and metapackage.version < 3:
            raise Exception("Taxonomic profile output is only available for metapackages version 3 or higher")
        
        if viral_profile_output and outputting_taxonomic_profile and metapackage.version < 6:
            raise Exception("Viral profile output is only available for metapackages version 6 or higher")

        weebill_available = not no_weebill
        if outputting_taxonomic_profile and weebill_available and len(metapackage.weebill_databases()) == 0:
            if viral_profile_output:
                # Lyrebird metapackages predating v7 bundle no weebill database, and
                # the marker-only viral profile is still a valid one.
                logging.warning("The metapackage does not bundle a weebill database, so known phage cannot be "
                    "profiled by k-mers and the taxonomic profile comes from the marker genes alone. Use a "
                    "metapackage that bundles a weebill database, or pass --no-weebill to silence this warning.")
            else:
                raise Exception("The metapackage does not bundle a weebill database, so a joint SingleM + weebill "
                    "taxonomic profile cannot be produced. Pass --no-weebill to profile from the markers alone, or "
                    "use a metapackage that bundles a weebill database.")
        weebill_available = weebill_available and len(metapackage.weebill_databases()) > 0
        running_weebill = outputting_taxonomic_profile and weebill_available
        # --output-weebill-sketch is honoured even when no taxonomic profile is
        # requested, since its purpose is letting a later 'renew
        # --input-weebill-sketch' produce one without needing the raw reads again.
        sketching_weebill = output_weebill_sketch is not None and weebill_available and not running_weebill
        if (running_weebill or sketching_weebill) and weebill_forward_reads and not weebill_unsupported_input:
            # weebill would profile the whole of the reads rather than just the
            # chunk the markers were searched in.
            if kwargs.get('read_chunk_number') is not None:
                raise Exception("weebill cannot currently be run on a single chunk of reads, so "
                    "--read-chunk-number is incompatible with a weebill profile or sketch. Pass --no-weebill "
                    "to profile from the markers alone.")
            # Check weebill is installed before the marker search rather than after
            # it, which is an hour or more of work to throw away.
            if shutil.which('weebill') is None:
                raise Exception("The metapackage bundles a weebill database, but the weebill binary was not "
                    "found on the PATH. Install it, or pass --no-weebill to profile from the markers alone.")

        otu_table_object = self.run_to_otu_table(**kwargs)

        if otu_table_object is not None:
            self.write_otu_tables(
                otu_table_object,
                output_otu_table,
                archive_otu_table,
                output_extras,
                metapackage,
                exclude_off_target_hits)

            if outputting_taxonomic_profile:
                tempfile.tempdir = original_tmpdir
                from .condense import Condenser, DEFAULT_JOINT_CONDENSE_ARGUMENTS, DEFAULT_VIRAL_WEEBILL_CONDENSE_ARGUMENTS
                from .weebill import WeebillProfiler
                otu_table_collection = StreamingOtuTableCollection()
                otu_table_collection.add_archive_otu_table_object(otu_table_object)

                with tempfile.TemporaryDirectory(prefix='singlem-weebill') as weebill_working_directory:
                    weebill_profile = None
                    use_joint = False
                    # If the metapackage bundles a weebill database, profile the reads
                    # with it and integrate that into the taxonomic profile.
                    if running_weebill:
                        if not weebill_forward_reads or weebill_unsupported_input:
                            logging.warning("Metapackage bundles a weebill database, but weebill integration "
                                "is currently only supported for read inputs; skipping it.")
                        else:
                            weebill_profile = os.path.join(weebill_working_directory, 'weebill_annotated.tsv')
                            WeebillProfiler().run_from_reads(
                                weebill_forward_reads, weebill_reverse_reads, metapackage, weebill_threads,
                                weebill_profile, weebill_working_directory, sketch_output=output_weebill_sketch)
                            use_joint = True

                    if not use_joint:
                        weebill_condense_arguments = {}
                    elif viral_profile_output:
                        weebill_condense_arguments = DEFAULT_VIRAL_WEEBILL_CONDENSE_ARGUMENTS
                    else:
                        weebill_condense_arguments = DEFAULT_JOINT_CONDENSE_ARGUMENTS

                    Condenser().condense(
                        input_streaming_otu_table = otu_table_collection,
                        output_otu_table = output_taxonomic_profile,
                        krona = output_taxonomic_profile_krona,
                        metapackage = metapackage,
                        min_taxon_coverage = min_taxon_coverage,
                        viral_mode = viral_profile_output,
                        weebill_profile = weebill_profile,
                        **weebill_condense_arguments
                    )
            elif sketching_weebill:
                from .weebill import WeebillProfiler
                if not weebill_forward_reads or weebill_unsupported_input:
                    logging.warning("--output-weebill-sketch was given, but weebill integration is currently "
                        "only supported for read inputs; skipping it.")
                else:
                    with tempfile.TemporaryDirectory(prefix='singlem-weebill') as weebill_working_directory:
                        WeebillProfiler().run_from_reads(
                            weebill_forward_reads, weebill_reverse_reads, metapackage, weebill_threads,
                            os.path.join(weebill_working_directory, 'weebill_annotated.tsv'),
                            weebill_working_directory, sketch_output=output_weebill_sketch)




    def _parse_packages_or_metapackage(self, **kwargs):
        metapackage_path = kwargs.pop('metapackage_path', None)
        singlem_package_paths = kwargs.pop('singlem_packages', None)
        parse_lyrebird_metapackage = kwargs.pop('parse_lyrebird_metapackage', False)

        if metapackage_path and singlem_package_paths and singlem_package_paths != []:
            raise Exception("Cannot specify both a metapackage and singlem_packages")
        elif metapackage_path:
            return Metapackage.acquire(metapackage_path)
        elif not singlem_package_paths or singlem_package_paths == []:
            if parse_lyrebird_metapackage:
                return Metapackage.acquire_lyrebird()
            # Return the default set
            return Metapackage.acquire_default()
        else:
            return Metapackage(singlem_package_paths)

    def write_otu_tables(self,
            otu_table_object,
            output_otu_table,
            archive_otu_table,
            output_extras,
            metapackage,
            exclude_off_target_hits):
        otu_table_object.fields = ArchiveOtuTable.FIELDS
        if output_otu_table:
            from .summariser import Summariser
            with open(output_otu_table, 'w') as f:
                if exclude_off_target_hits:
                    collection = OtuTableCollection()
                    collection.add_otu_table_object(otu_table_object)
                    collection2 = OtuTableCollection()
                    collection2.add_otu_table_object(collection.exclude_off_target_hits(metapackage.singlem_packages))
                    to_print = collection2
                else:
                    to_print = OtuTableCollection()
                    to_print.add_otu_table_object(otu_table_object)
                Summariser.write_otu_table(table_collection=to_print,
                                           output_table_io=f,
                                           output_extras=output_extras)
        if archive_otu_table:
            with open(archive_otu_table, 'w') as f:
                otu_table_object.archive(metapackage).write_to(f)


    def run_to_otu_table(self, **kwargs):
        '''Run the pipe'''
        forward_read_files = kwargs.pop('sequences', [])
        reverse_read_files = kwargs.pop('reverse_read_files', None)
        input_sra_files = kwargs.pop('input_sra_files',None)
        read_chunk_size = kwargs.pop('read_chunk_size', None)
        read_chunk_number = kwargs.pop('read_chunk_number', None)
        genome_fasta_files = kwargs.pop('genomes', None)
        sleep_after_mkfifo = kwargs.pop('sleep_after_mkfifo', None)
        num_threads = kwargs.pop('threads')
        known_otu_tables = kwargs.pop('known_otu_tables', None)
        singlem_assignment_method = kwargs.pop('assignment_method', SearchPipe.DEFAULT_TAXONOMY_ASSIGNMENT_METHOD)
        assignment_threads = kwargs.pop('assignment_threads', DEFAULT_THREADS)
        output_jplace = kwargs.pop('output_jplace', None)
        evalue = kwargs.pop('evalue', SearchPipe.DEFAULT_HMMSEARCH_EVALUE)
        min_orf_length = kwargs.pop('min_orf_length', SearchPipe.DEFAULT_MIN_ORF_LENGTH)
        restrict_read_length = kwargs.pop('restrict_read_length', None)
        translation_table = kwargs.pop('translation_table', SearchPipe.DEFAULT_TRANSLATION_TABLE)
        filter_minimum_protein = kwargs.pop('filter_minimum_protein', SearchPipe.DEFAULT_FILTER_MINIMUM_PROTEIN)
        filter_minimum_nucleotide = kwargs.pop('filter_minimum_nucleotide', SearchPipe.DEFAULT_FILTER_MINIMUM_NUCLEOTIDE)
        include_inserts = kwargs.pop('include_inserts', False)
        # Metapackage object is used by preference
        metapackage_object = kwargs.pop('metapackage_object', None)
        singlem_package_paths = kwargs.pop('singlem_packages', None)
        metapackage_path = kwargs.pop('metapackage_path', None)
        parse_lyrebird_metapackage = kwargs.pop('parse_lyrebird_metapackage', False)
        assign_taxonomy = kwargs.pop('assign_taxonomy', True)
        known_sequence_taxonomy = kwargs.pop('known_sequence_taxonomy', None)
        diamond_prefilter = kwargs.pop('diamond_prefilter', None)
        diamond_prefilter_performance_parameters = kwargs.pop('diamond_prefilter_performance_parameters', SearchPipe.DEFAULT_PREFILTER_PERFORMANCE_PARAMETERS)
        diamond_package_assignment = kwargs.pop('diamond_package_assignment', True)
        diamond_prefilter_db = kwargs.pop('diamond_prefilter_db', None)
        diamond_taxonomy_assignment_performance_parameters = kwargs.pop('diamond_taxonomy_assignment_performance_parameters', None)
        assignment_singlem_db = kwargs.pop('assignment_singlem_db', None)
        max_species_divergence = kwargs.pop('max_species_divergence', SearchPipe.DEFAULT_MAX_SPECIES_DIVERGENCE)
        context_window = kwargs.pop('context_window', None)
        long_reads = kwargs.pop('long_reads', False)
        repair_frameshifts = kwargs.pop('repair_frameshifts', True)
        max_frameshift_repair_divergence = kwargs.pop(
            'max_frameshift_repair_divergence', DEFAULT_MAX_FRAMESHIFT_REPAIR_DIVERGENCE)

        working_directory = kwargs.pop('working_directory', None)
        working_directory_dev_shm = kwargs.pop('working_directory_dev_shm', None)
        force = kwargs.pop('force', False)
        if len(kwargs) > 0:
            raise Exception("Unexpected arguments detected: %s" % kwargs)

        self._num_threads = num_threads
        self._evalue = evalue
        self._min_orf_length = min_orf_length
        self._restrict_read_length = restrict_read_length
        self._translation_table = translation_table
        self._filter_minimum_protein = filter_minimum_protein
        self._filter_minimum_nucleotide = filter_minimum_nucleotide
        self._max_species_divergence = max_species_divergence
        self._context_window = context_window
        # Genomes are run in frameshift mode too, as they always have been.
        self._frameshift = bool(long_reads or genome_fasta_files)
        if not self._frameshift:
            # The frameshifts repaired are those DIAMOND reports in frameshift
            # mode, so without it there is nothing to repair.
            repair_frameshifts = False
        logging.info("Running DIAMOND in {} mode".format(
            "frameshift (long read)" if self._frameshift else "standard (short read)"))

        if metapackage_object:
            hmms = metapackage_object
            if assignment_singlem_db is None:
                assignment_singlem_db = metapackage_object.nucleotide_sdb_path()
        else:
            raise Exception("This bit needs fixing")
            # hmms = self._parse_packages_or_metapackage(singlem_package_paths, metapackage_path)
        if diamond_prefilter_db:
            hmms.set_prefilter_db_path(diamond_prefilter_db)

        if genome_fasta_files and forward_read_files:
            raise Exception("Cannot process reads and genomes in the same run")

        analysing_pairs = reverse_read_files is not None
        if analysing_pairs:
            if len(forward_read_files) != len(reverse_read_files):
                raise Exception("When analysing paired input data, the number of forward read files must be the same as the number of reverse read files")
            for pkg in hmms:
                if not pkg.is_protein_package():
                    raise Exception(
                        "Paired read inputs can only be used with protein SingleM packages, but support may be added in the future.")

        if diamond_prefilter and (known_otu_tables or known_sequence_taxonomy):
            raise Exception("DIAMOND prefilter is currently incompatible with known OTUs and taxonomy")

        if logging.getLevelName(logging.getLogger().level) == 'DEBUG':
            self._graftm_verbosity = '5'
        else:
            self._graftm_verbosity = '2'

        if not assign_taxonomy:
            singlem_assignment_method = NO_ASSIGNMENT_METHOD

        using_temporary_working_directory = working_directory is None
        if using_temporary_working_directory:
            if working_directory_dev_shm is True:
                shared_mem_directory = '/dev/shm'
                if os.path.exists(shared_mem_directory):
                    logging.debug("Using shared memory as a base directory")
                    tmp = tempfile.TemporaryDirectory(dir=shared_mem_directory, prefix='singlem-pipe.')
                    tempfiles_path = os.path.join(tmp.name, 'tempfiles')
                    os.mkdir(tempfiles_path)
                    os.environ['TEMP'] = tempfiles_path
                else:
                    logging.debug("Shared memory directory not detected, using default temporary directory instead")
                    tmp = tempfile.TemporaryDirectory()
                working_directory = tmp.name
            else:
                logging.debug("Using conventional temporary directory as working directory")
                original_temporary_working_directory = tempfile.gettempdir()
                logging.debug("Original temporary directory is %s" % original_temporary_working_directory)
                tmp = tempfile.TemporaryDirectory()
                tempfiles_path = os.path.join(tmp.name, 'tempfiles')
                os.mkdir(tempfiles_path)
                os.environ['TEMP'] = tempfiles_path
                logging.debug("Temporary directory is now %s" % tmp.name)
                working_directory = tmp.name
        else:
            working_directory = working_directory
            if os.path.exists(working_directory):
                if force:
                    logging.info("Overwriting directory %s" % working_directory)
                    shutil.rmtree(working_directory)
                    os.mkdir(working_directory)
                else:
                    raise Exception("Working directory '%s' already exists, not continuing" % working_directory)
            else:
                os.mkdir(working_directory)
        logging.debug("Using working directory %s" % working_directory)
        self._working_directory = working_directory
        extracted_reads = None
        # Set a tempfile directory in the working directory so that temporary
        # files can be generated (with delete=False), and then immediately
        # closed so that the file exists but the stream is not open, to avoid
        # the "Too many open files" error.
        tempfile_directory = os.path.join(self._working_directory, 'tmp')
        os.mkdir(tempfile_directory)
        tempfile.tempdir = tempfile_directory

        #### Preprocess genomes into transcripts to speed the rest of the pipeline
        if genome_fasta_files:
            logging.info("Calling rough transcriptome of {} genome FASTA files".format(len(genome_fasta_files)))
            genome_fasta_mux = GenomeFastaMux(genome_fasta_files)  # to deal with mux and demux of sequence names

            # Create a single tempfile with ORFs from all genomes, and then
            # demultiplex later, because this saves a bunch of syscalls.
            #
            # Make a tempfile with delete=False because it is in a tmpdir already, and useful for debug to keep around with --working-directory
            transcripts_path = tempfile.NamedTemporaryFile(prefix='singlem-genome-orfs', suffix='.fasta', delete=False)
            transcripts_path.close()
            for fasta in genome_fasta_files:
                extern.run("orfm -c {} -m {} -t >(sed 's/>/>{}|/' >>{}) {} >/dev/null".format(
                    self._translation_table,
                    self._min_orf_length,
                    genome_fasta_mux.fasta_to_prefix(fasta),
                    transcripts_path.name,
                    fasta))
            forward_read_files = [transcripts_path.name]

        zstd_processes = []
        # Decompress gzip input outside DIAMOND, which is much faster than letting
        # DIAMOND do it. Not when chunking, which decompresses itself, nor
        # without the prefilter, since then the input may be read more than once.
        decompress_gzip = diamond_prefilter and read_chunk_size is None and \
            all(p.is_protein_package() for p in hmms)
        forward_read_files, procs = prepare_zstd_fifos(
            forward_read_files, tempfile_directory, sleep_after_mkfifo, decompress_gzip=decompress_gzip)
        zstd_processes.extend(procs)
        if len(zstd_processes) > 0 and not diamond_prefilter:
            raise Exception("Zstandard compressed input files can only be used with DIAMOND prefiltering at present")
        if reverse_read_files:
            reverse_read_files, procs = prepare_zstd_fifos(
                reverse_read_files, tempfile_directory, sleep_after_mkfifo, decompress_gzip=decompress_gzip)
            zstd_processes.extend(procs)

        # Add chunking if required
        chunking_processes = []
        if read_chunk_size is not None and read_chunk_number is not None:
            forward_read_files, procs = prepare_chunking_fifos(
                forward_read_files, tempfile_directory,
                read_chunk_size, read_chunk_number, sleep_after_mkfifo)
            chunking_processes.extend(procs)
            if reverse_read_files:
                reverse_read_files, procs = prepare_chunking_fifos(
                    reverse_read_files, tempfile_directory,
                    read_chunk_size, read_chunk_number, sleep_after_mkfifo)
                chunking_processes.extend(procs)
        if len(chunking_processes) > 0 and not diamond_prefilter:
            raise Exception("Chunked input files can only be used with DIAMOND prefiltering at present")

        def return_cleanly():
            if using_temporary_working_directory and not working_directory_dev_shm:
                # Directly setting tempdir in this way is not recommended, but
                # unclear how else to set it globally because the result is
                # cached.
                tempfile.tempdir = original_temporary_working_directory
                logging.debug("tempdir reset to %s" % tempfile.gettempdir())
            logging.info("Finished")

        try:
            #### Search
            self._singlem_package_database = hmms
            if input_sra_files is not None:
                if read_chunk_size is not None and read_chunk_number is not None:
                    logging.info("Using as input %i reads (chunk %i) from an SRA file %s" % (
                        read_chunk_size, read_chunk_number, input_sra_files[0]))
                else:
                    logging.info("Using as input %i different .SRA format sequence files e.g. %s" % (
                        len(input_sra_files), input_sra_files[0]))
            elif analysing_pairs:
                logging.info("Using as input %i different pairs of sequence files e.g. %s & %s" % (
                    len(forward_read_files), forward_read_files[0], reverse_read_files[0]))
            elif genome_fasta_files:
                logging.info("Using as input %i different genomes e.g. %s" % (
                    len(genome_fasta_files), genome_fasta_files[0]))
            else:
                logging.info("Using as input %i different sequence files e.g. %s" % (
                    len(forward_read_files), forward_read_files[0]))
    
            if not all([p.is_protein_package() for p in hmms]):
                logging.debug("Not using diamond prefilter as there is a nucleotide spkg. Using pplacer assignment method.")
                diamond_prefilter = False
                singlem_assignment_method = PPLACER_ASSIGNMENT_METHOD
            if not diamond_prefilter:
                diamond_package_assignment = False

            #### Extract diamond_prefilter_performance_parameters from metapackage (v5 metapackages only)
            if diamond_prefilter:
                # Set the min ORF length in DIAMOND, as this saves CPU time and
                # means absence doesn't crash hmmsearch later.
                if diamond_prefilter_performance_parameters == None:
                    diamond_prefilter_performance_parameters = metapackage_object.diamond_prefilter_performance_parameters()
                    if diamond_prefilter_performance_parameters == None:
                        diamond_prefilter_performance_parameters = SearchPipe.DEFAULT_PREFILTER_PERFORMANCE_PARAMETERS
                diamond_prefilter_performance_parameters = "%s --min-orf %i" % (
                    diamond_prefilter_performance_parameters, int(min_orf_length / 3))
    
                diamond_prefilter_performance_parameters += " --query-gencode %i" % (
                    self._translation_table)
    
                if input_sra_files:
                    # Create a named pipe which is called the same as the .sra file
                    # minus the .sra bit. Then call kingfisher --stdout --unsorted
                    # in the background to dump it towards that named pipe. Then run
                    # the DIAMOND prefilter with that named pipe as input.
                    forward_read_files = []
                    sra_extraction_commands = []
                    sra_extraction_processes = []
                    sra_extraction_logfiles = []
                    for sra in input_sra_files:
                        new_name = os.path.join(
                            tempfile_directory,
                            os.path.basename(sra))
                        logging.debug("Creating FIFO at {}".format(new_name))
                        os.mkfifo(new_name)
                        if sleep_after_mkfifo:
                            # On kubernetes this seems to be required, at least in some circumstances
                            logging.debug("Sleeping for {} seconds after mkfifo".format(sleep_after_mkfifo))
                            time.sleep(sleep_after_mkfifo)
                        forward_read_files.append(new_name)
    
                        cmd0 = "kingfisher extract --sra {} --stdout -f fasta --unsorted ".format(sra)
                        if read_chunk_size is not None and read_chunk_number is not None:
                            cmd = wrap_chunked_extraction_command(
                                cmd0, add_chunking_pipe(read_chunk_size, read_chunk_number), new_name)
                        else:
                            cmd = cmd0 + " >{}".format(new_name)
                        logging.debug("Running kingfisher extraction command: {}".format(cmd))
                        sra_extraction_commands.append(cmd)
    
                        logfile = tempfile.NamedTemporaryFile(
                            mode='w', prefix='kingfisher_', suffix='.log',
                            dir=tempfile_directory, delete=False)
                        sra_extraction_logfiles.append(logfile)
                        sra_extraction_process = subprocess.Popen(
                            ['bash','-c',cmd],
                            stdout=None,
                            stderr=logfile,
                            universal_newlines=True)
                        sra_extraction_processes.append(sra_extraction_process)

                def finish_sra_extraction_processes(sra_extraction_processes, sra_extraction_commands, sra_extraction_logfiles, raise_on_error=True):
                    # When chunking, the kingfisher extraction command is wrapped
                    # by wrap_chunked_extraction_command(), so a deliberate early
                    # stop reports exit 0 and only genuine failures are non-zero.
                    # raise_on_error is set False when reaping these processes
                    # while already handling an earlier (e.g. DIAMOND) failure, so
                    # the original error is not masked.
                    for p, cmd, logfile in zip(sra_extraction_processes, sra_extraction_commands, sra_extraction_logfiles):
                        p.wait()
                        logfile.close()
                        if p.returncode != 0:
                            with open(logfile.name, 'r') as f:
                                log_contents = f.read()
                            msg = "Command %s returned non-zero exit status %i.\n"\
                                "Log file contents:\n%s" % (
                                    cmd, p.returncode, log_contents)
                            if raise_on_error:
                                raise Exception(msg)
                            else:
                                logging.warning("Ignoring SRA extraction process error while handling an earlier failure: %s" % msg)
                        else:
                            logging.debug("Command %s finished successfully" % cmd)

                diamond_version = extern.run("diamond --version").strip()
                logging.info("DIAMOND version: %s", diamond_version)
                logging.info("Filtering sequence files through DIAMOND blastx")
                try:
                    (diamond_forward_search_results, diamond_reverse_search_results) = DiamondSpkgSearcher(
                        self._num_threads, self._working_directory).run_diamond(
                        hmms, forward_read_files, reverse_read_files, diamond_prefilter_performance_parameters,
                        hmms.prefilter_db_path(), min_orf_length, context_window, repair_frameshifts,
                        frameshift=self._frameshift)
                except extern.ExternCalledProcessError as e:
                    logging.error("Process (DIAMOND?) failed")
                    if input_sra_files:
                        finish_sra_extraction_processes(
                            sra_extraction_processes, sra_extraction_commands, sra_extraction_logfiles,
                            raise_on_error=False)
                    raise e

                if input_sra_files:
                    finish_sra_extraction_processes(sra_extraction_processes, sra_extraction_commands, sra_extraction_logfiles)

                found_a_hit = False
                if any([len(r.best_hits)>0 for r in diamond_forward_search_results]):
                    found_a_hit = True
                forward_read_files = list([r.query_sequences_file for r in diamond_forward_search_results])
                if analysing_pairs:
                    reverse_read_files = list([r.query_sequences_file for r in diamond_reverse_search_results])
                    if any([len(r.best_hits)>0 for r in diamond_reverse_search_results]):
                        found_a_hit = True
                logging.info("Finished DIAMOND prefilter phase")
                if not found_a_hit:
                    logging.info("No reads identified in any samples, stopping")
                    return_cleanly()
                    return OtuTable()
    
                if input_sra_files and not diamond_package_assignment:
                    raise Exception("DIAMOND prefiltering of SRA input is currently only compatible with DIAMOND package assignment")
    
            ### Extract reads that have already known taxonomy
            if known_otu_tables:
                logging.info("Parsing known taxonomy OTU tables")
                known_taxes = KnownOtuTable()
                known_taxes.parse_otu_tables(known_otu_tables)
                logging.debug("Read in %i sequences with known taxonomy" % len(known_taxes))
            else:
                known_taxes = []
    
            #### Extract relevant reads for each pkg
            if diamond_package_assignment:
                logging.info("Assigning sequences to SingleM packages with DIAMOND ..")
                extracted_reads = PipeSequenceExtractor().extract_relevant_reads_from_diamond_prefilter(
                    self._num_threads, hmms,
                    diamond_forward_search_results, diamond_reverse_search_results,
                    analysing_pairs, include_inserts, min_orf_length,
                    translation_table, self._evalue)
                # Extract paths to the full qseqs
                if input_sra_files:
                    # The full query sequences file from SRA inputs contains
                    # forward and reverse reads together, so we split them
                    analysing_pairs, extracted_reads, diamond_forward_qseqs, diamond_reverse_qseqs = \
                        KingfisherSra().split_sra_reads(extracted_reads, diamond_forward_search_results, tempfile_directory)
                else:
                    diamond_forward_qseqs = {r.sample_name(): r.full_query_sequences_file for r in diamond_forward_search_results}
                    if analysing_pairs:
                        diamond_reverse_qseqs = {r.sample_name(): r.full_query_sequences_file for r in diamond_reverse_search_results}
                # Delete the diamond search results to save memory
                del diamond_forward_search_results
                del diamond_reverse_search_results
                if extracted_reads.empty():
                    logging.info("No reads found")
                    return_cleanly()
                    return OtuTable()

    
            else:
                logging.info("Assigning sequences to SingleM packages with HMMSEARCH ..")
                extracted_reads = self._find_and_extract_reads_by_hmmsearch(
                    hmms, forward_read_files, reverse_read_files,
                    known_taxes, known_otu_tables, include_inserts)
                if extracted_reads is None:
                    return_cleanly()
                    return OtuTable()
    
    
            
            for readset in extracted_reads:
                if analysing_pairs:
                    self._remove_single_sequence_duplicates(readset[0])
                    self._remove_single_sequence_duplicates(readset[1])
                else:
                    self._remove_single_sequence_duplicates(readset)

            #### Remove duplications which happen when OrfM hits the same sequence more than once.
            if genome_fasta_files:
                logging.info("Removing duplicate sequences from rough transcriptome ..")
                for readset in extracted_reads:
                    readset.remove_duplicate_sequences()

            #### Resolve windows whose frameshift repair left an ambiguous base.
            # Repairing a deletion restores the reading frame but not the identity
            # of the deleted base, so the window has an 'N' in it. Fill that in
            # from the most abundant near-identical window of the same marker,
            # which is the same organism seen in reads without an indel there.
            # Done per package (pooled across samples) so that low-coverage
            # samples can still draw on a donor.
            if repair_frameshifts and read_chunk_number is not None:
                # Which window a read ends up with would otherwise depend on what
                # else is in the chunk, since the base is taken from the most
                # abundant near-identical window, and chunks could then no longer
                # be combined into the result the whole dataset would have given.
                # The archive OTU table records which reads have such a base, so
                # summarise can resolve them once the chunks are combined.
                logging.info(
                    "Not resolving ambiguous bases in frameshift-repaired windows, since "
                    "this is one chunk of a larger dataset; resolve them once the chunks "
                    "are combined, with singlem summarise --resolve-ambiguous-windows")
            elif repair_frameshifts:
                logging.info("Resolving ambiguous bases in frameshift-repaired windows ..")
                num_resolved = 0
                for _, readsets in extracted_reads.each_package_wise():
                    window_sequences = []
                    for readset in readsets:
                        if analysing_pairs:
                            window_sequences.extend(readset[0].unknown_sequences)
                            window_sequences.extend(readset[1].unknown_sequences)
                        else:
                            window_sequences.extend(readset.unknown_sequences)
                    num_resolved += resolve_ambiguous_windows(
                        window_sequences,
                        max_divergence=max_frameshift_repair_divergence,
                        only_repair_inserted=True)
                logging.info(
                    "Resolved the ambiguous base(s) of {} window sequence(s)".format(
                        num_resolved))

            #### Extract diamond_taxonomy_assignment_performance_parameters from metapackage (v5 metapackages only)
            if diamond_taxonomy_assignment_performance_parameters == None:
                diamond_taxonomy_assignment_performance_parameters = SearchPipe.taxonomy_assignment_performance_parameters_from_metapackage(
                    metapackage_object)
            
            #### Taxonomic assignment onwards - the rest of the pipeline is shared with singlem renew
            otu_table_object = self.assign_taxonomy_and_process(
                extracted_reads=extracted_reads,
                analysing_pairs=analysing_pairs,
                assign_taxonomy=assign_taxonomy,
                singlem_assignment_method=singlem_assignment_method,
                threads=assignment_threads,
                diamond_taxonomy_assignment_performance_parameters=diamond_taxonomy_assignment_performance_parameters,
                known_sequence_taxonomy=known_sequence_taxonomy,
                known_taxes=known_taxes,
                output_jplace=output_jplace,
                assignment_singlem_db=assignment_singlem_db,
                diamond_forward_qseqs = diamond_forward_qseqs if diamond_prefilter else None,
                diamond_reverse_qseqs = diamond_reverse_qseqs if (diamond_prefilter and analysing_pairs) else None,
            )
    
            if genome_fasta_files:
                otu_table_object = genome_fasta_mux.demux_otu_table(otu_table_object)
            return_cleanly()
            return otu_table_object

        except BaseException:
            # Otherwise finish_processes() below can wait forever on streaming
            # processes blocked writing to FIFOs that will now never be read.
            terminate_processes(zstd_processes, "decompression")
            terminate_processes(chunking_processes, "chunking")
            raise
        finally:
            finish_processes(zstd_processes, "decompression")
            finish_processes(chunking_processes, "chunking")

    def assign_taxonomy_and_process(self, **kwargs):
        extracted_reads = kwargs.pop('extracted_reads')
        analysing_pairs = kwargs.pop('analysing_pairs')
        assign_taxonomy = kwargs.pop('assign_taxonomy')
        singlem_assignment_method = kwargs.pop('singlem_assignment_method')
        threads = kwargs.pop('threads')
        diamond_taxonomy_assignment_performance_parameters = kwargs.pop('diamond_taxonomy_assignment_performance_parameters')
        known_sequence_taxonomy = kwargs.pop('known_sequence_taxonomy')
        known_taxes = kwargs.pop('known_taxes')
        output_jplace = kwargs.pop('output_jplace')
        assignment_singlem_db = kwargs.pop('assignment_singlem_db')
        diamond_forward_qseqs = kwargs.pop('diamond_forward_qseqs')
        diamond_reverse_qseqs = kwargs.pop('diamond_reverse_qseqs')

        if len(kwargs) > 0:
            raise Exception("Unexpected arguments detected: %s" % kwargs)

        if assign_taxonomy:
            logging.info("Running taxonomic assignment ..")
            assignment_result = self._assign_taxonomy(
                extracted_reads, singlem_assignment_method, threads,
                diamond_taxonomy_assignment_performance_parameters,
                assignment_singlem_db)


        if known_sequence_taxonomy:
            logging.debug("Parsing sequence-wise taxonomy..")
            tax1 = GreenGenesTaxonomy.read(open(known_sequence_taxonomy)).taxonomy
            known_sequence_tax = {}
            for seq_id, tax in tax1.items():
                known_sequence_tax[seq_id] = '; '.join(tax)
            logging.info("Read in %i taxonomies from the GreenGenes format taxonomy file" % len(known_sequence_tax))

        #### Process taxonomically assigned reads
        otu_table_object = OtuTable()
        package_to_taxonomy_bihash = {}

        # Read each sample's full query sequences once here, rather than once
        # for each package's readset, since that is O(packages x hits).
        if diamond_forward_qseqs:
            (diamond_forward_qseqs, diamond_reverse_qseqs) = self._read_full_query_sequences(
                extracted_reads, analysing_pairs, diamond_forward_qseqs, diamond_reverse_qseqs)

        for readset in extracted_reads:
            self._process_taxonomically_assigned_reads(
                # inputs
                readset,
                analysing_pairs,
                known_taxes,
                known_sequence_taxonomy,
                assign_taxonomy,
                singlem_assignment_method,
                assignment_result if assign_taxonomy else None,
                output_jplace,
                known_sequence_tax if known_sequence_taxonomy else None,
                diamond_forward_qseqs,
                diamond_reverse_qseqs,
                # outputs
                otu_table_object,
                package_to_taxonomy_bihash,
                )

        return otu_table_object

    @staticmethod
    def _read_full_query_sequences(extracted_reads, analysing_pairs, forward_qseq_paths, reverse_qseq_paths):
        '''Read the full query sequences of each sample from the prefilter's
        output, keeping only those of reads that ended up in a window.

        Returns (forward, reverse) where each is a dict of sample name to dict
        of read name to sequence, and reverse is None unless analysing pairs.'''
        def names_needed(readsets):
            needed = {}
            for readset in readsets:
                names = needed.setdefault(readset.sample_name, set())
                for s in readset.unknown_sequences:
                    names.add(s.name.split('••')[0])
            return needed

        def read(paths, needed):
            sequences = {}
            for (sample_name, path) in paths.items():
                wanted = needed.get(sample_name, set())
                seqs = {}
                if len(wanted) > 0:
                    with open(path) as f:
                        for (name, seq, _) in SeqReader().readfq(f):
                            if name in wanted:
                                seqs[name] = seq
                sequences[sample_name] = seqs
            return sequences

        if analysing_pairs:
            forward = read(forward_qseq_paths, names_needed(r[0] for r in extracted_reads))
            reverse = read(reverse_qseq_paths, names_needed(r[1] for r in extracted_reads))
            return (forward, reverse)
        else:
            return (read(forward_qseq_paths, names_needed(extracted_reads)), None)

    def _find_and_extract_reads_by_hmmsearch(self,
        hmms, forward_read_files, reverse_read_files,
        known_taxes, known_otu_tables, include_inserts):

        search_result = self._search(hmms, forward_read_files, reverse_read_files)
        sample_names = search_result.samples_with_hits()
        if len(sample_names) == 0:
            logging.info("No reads identified in any samples, stopping")
            return None
        logging.debug("Recovered %i samples with at least one hit e.g. '%s'"
                    % (len(sample_names), sample_names[0]))

        #### Search for each package separately
        separate_search_result = self._separate_searches(search_result)

        ### Extract other reads which do not have known taxonomy
        extracted_reads = PipeSequenceExtractor().extract_relevant_reads_from_separate_search_result(
            self._singlem_package_database, self._num_threads,
            separate_search_result, include_inserts, known_taxes)
        logging.info("Finished extracting aligned sequences")

        return extracted_reads


    @staticmethod
    def taxonomy_assignment_performance_parameters_from_metapackage(metapackage_object):
        '''Return the DIAMOND taxonomy assignment performance parameters to
        use when the user has not specified them: those of the metapackage
        (v5 metapackages only) or else the default, followed by
        DIAMOND_ASSIGN_TAXONOMY_BLOCK_SIZE_PARAMETERS, which rescues DIAMOND
        #1008.'''
        params = metapackage_object.diamond_taxonomy_assignment_performance_parameters()
        if params == None:
            params = SearchPipe.DEFAULT_DIAMOND_ASSIGN_TAXONOMY_PERFORMANCE_PARAMETERS
        # Appended after the metapackage's parameters since diamond uses the
        # last --block-size given, and those embed --block-size 0.5.
        return "%s %s" % (params, SearchPipe.DIAMOND_ASSIGN_TAXONOMY_BLOCK_SIZE_PARAMETERS)

    def _process_taxonomically_assigned_reads(
            self,
            # inputs
            maybe_paired_readset,
            analysing_pairs,
            known_taxes,
            known_sequence_taxonomy,
            assign_taxonomy,
            singlem_assignment_method,
            assignment_result,
            output_jplace,
            known_sequence_tax,
            diamond_forward_qseqs,
            diamond_reverse_qseqs,
            # outputs
            otu_table_object,
            package_to_taxonomy_bihash):

        # To deal with paired reads, process each. Then exclude second reads
        # from pairs where both match.
        if analysing_pairs:
            readset_example = maybe_paired_readset[0]
        else:
            readset_example = maybe_paired_readset
        sample_name = readset_example.sample_name
        singlem_package = readset_example.singlem_package



        def add_info(infos, otu_table_object, known_tax):
            for info in infos:
                # correcting the read~gene format (introduced for long read compatibility)
                # before printing otu table
                names = [name.split('••')[0] for name in info.names]

                (names, unaligned_sequences, aligned_lengths, unaligned_sequence_variants) = \
                    self._read_columns_sorted_by_name(
                        names,
                        info.unaligned_sequences,
                        info.aligned_lengths,
                        info.unaligned_sequence_variants)

                to_print = [
                    singlem_package.graftm_package_basename(),
                    sample_name,
                    info.seq,
                    info.count,
                    info.coverage,
                    info.taxonomy,
                    names,
                    aligned_lengths,
                    known_tax,
                    unaligned_sequences,
                    info.equal_best_taxonomies,
                    info.taxonomy_assignment_method,
                    # None rather than a list of Nones when no read was
                    # repaired, so the column collapses to a single constant in
                    # the archive (see ArchiveOtuTable).
                    unaligned_sequence_variants
                    if any(v is not None for v in unaligned_sequence_variants) else None]
                otu_table_object.data.append(to_print)

        def extract_placement_parser(
                sample_name, singlem_package, tmpbase, taxonomy_bihash):
            base_dir = assignment_result._base_dir(
                sample_name, singlem_package, tmpbase)
            jplace_file = os.path.join(base_dir, "placements.jplace")
            logging.debug("Attempting to read jplace output from {}".format(
                jplace_file))
            placement_threshold = 0.5
            if os.path.exists(jplace_file):
                with open(jplace_file) as f:
                    jplace_json = json.loads(f.read())
                if analysing_pairs:
                    placement_parser = PlacementParser(
                        jplace_json, taxonomy_bihash, placement_threshold)
                else:
                    placement_parser = PlacementParser(
                        jplace_json, taxonomy_bihash, placement_threshold)
            else:
                # Sometimes alignments are filtered out.
                placement_parser = None
            return placement_parser

        def process_readset(
            readset,
            analysing_pairs,
            diamond_forward_qseqs,
            diamond_reverse_qseqs):

            known_infos = self._seqs_to_counts_and_taxonomy(
                readset.known_sequences if not analysing_pairs else itertools.chain(
                    readset[0].known_sequences, readset[1].known_sequences),
                NO_ASSIGNMENT_METHOD,
                known_taxes,
                known_sequence_taxonomy,
                None,
                None,
                None)
            add_info(known_infos, otu_table_object, True)

            if not analysing_pairs and len(readset.unknown_sequences) == 0:
                return []
            elif analysing_pairs and \
                 len(readset[0].unknown_sequences) == 0 and \
                 len(readset[1].unknown_sequences) == 0:
                return []
            else: # if any sequences were aligned (not just already known)
                # None when there was no DIAMOND prefilter. Otherwise the dict
                # can be empty, e.g. when only reverse reads hit, and the
                # reverse reads still need restoring.
                if diamond_forward_qseqs is not None:
                    # Up to now each read's unaligned_sequence has been just the
                    # part of it that hit in the prefilter. The archive OTU table
                    # records the whole read (or with a context window, the region
                    # around the hit), with its frameshifts repaired. This is the
                    # last point at which it is known which reads are forward and
                    # which reverse.
                    #
                    # The names here are e.g.
                    # 'HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482••2524614704',
                    # whereas the full sequences are named without the ••marker.
                    forward_full_qseqs = diamond_forward_qseqs[sample_name]
                    if analysing_pairs:
                        reverse_full_qseqs = diamond_reverse_qseqs[sample_name]
                        sides = [(readset[0], forward_full_qseqs), (readset[1], reverse_full_qseqs)]
                    else:
                        sides = [(readset, forward_full_qseqs)]
                    for (side_readset, full_qseqs) in sides:
                        for s in side_readset.unknown_sequences:
                            original = full_qseqs[s.name.split('••')[0]]
                            if s.unaligned_sequence_variants is None:
                                s.unaligned_sequence = original
                            else:
                                s.unaligned_sequence = apply_variants(original, s.unaligned_sequence_variants)
                            # Coverage is calculated from the length of the read as
                            # sequenced, not as repaired. With a context window the
                            # recorded read is only part of it, and the length
                            # already set is that of the whole read.
                            if not self._context_window:
                                s.full_nucleotide_sequence_length = len(original)

                if analysing_pairs:
                    aligned_seqs = list(itertools.chain(
                        readset[0].unknown_sequences, readset[0].known_sequences,
                        readset[1].unknown_sequences, readset[1].known_sequences))
                else:
                    aligned_seqs = list(itertools.chain(
                        readset.unknown_sequences, readset.known_sequences))

                if assign_taxonomy:
                    if singlem_assignment_method in (
                        DIAMOND_EXAMPLE_BEST_HIT_ASSIGNMENT_METHOD,
                        DIAMOND_ASSIGNMENT_METHOD,
                        SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD,):
                        best_hit_hash = assignment_result.get_best_hits(singlem_package, sample_name)
                        taxonomies = {}
                        equal_best_hit_hash = assignment_result.get_equal_best_hits(singlem_package, sample_name)
                        equal_best_taxonomies = {}
                        if analysing_pairs:
                            for (name, best_hits) in best_hit_hash[1].items():
                                taxonomies[name] = best_hits
                            for (name, best_hits) in best_hit_hash[0].items():
                                # Overwrite reverse hit with the forward hit
                                taxonomies[name] = best_hits
                            for (name, equal_best_hits) in equal_best_hit_hash[1].items():
                                equal_best_taxonomies[name] = equal_best_hits
                            for (name, equal_best_hits) in equal_best_hit_hash[0].items():
                                # Overwrite reverse hit with the forward hit
                                equal_best_taxonomies[name] = equal_best_hits
                        else:
                            for (name, best_hits) in best_hit_hash.items():
                                taxonomies[name] = best_hits
                            for (name, equal_best_hits) in equal_best_hit_hash.items():
                                equal_best_taxonomies[name] = equal_best_hits

                        if singlem_assignment_method in (
                            DIAMOND_EXAMPLE_BEST_HIT_ASSIGNMENT_METHOD,
                            DIAMOND_ASSIGNMENT_METHOD):
                            assignment_methods = SingleAnswerAssignmentMethodStore(singlem_assignment_method)
                        else:
                            assignment_methods = assignment_result.get_taxonomy_assignment_methods(singlem_package, sample_name)

                    elif singlem_assignment_method == PPLACER_ASSIGNMENT_METHOD:
                        assignment_methods = SingleAnswerAssignmentMethodStore(singlem_assignment_method)
                        bihash_key = singlem_package.base_directory()
                        if bihash_key in package_to_taxonomy_bihash:
                            taxonomy_bihash = package_to_taxonomy_bihash[bihash_key]
                        else:
                            taxtastic_taxonomy = singlem_package.graftm_package().taxtastic_taxonomy_path()
                            logging.debug("Reading taxtastic taxonomy from %s" % taxtastic_taxonomy)
                            with open(taxtastic_taxonomy) as f:
                                taxonomy_bihash = TaxonomyBihash.parse_taxtastic_taxonomy(f)
                            package_to_taxonomy_bihash[bihash_key] = taxonomy_bihash

                        if analysing_pairs:
                            placement_parser1 = extract_placement_parser(
                                sample_name, singlem_package, readset[0].tmpfile_basename,
                                taxonomy_bihash)
                            placement_parser2 = extract_placement_parser(
                                sample_name, singlem_package, readset[1].tmpfile_basename,
                                taxonomy_bihash)
                            if placement_parser1 is None:
                                placement_parser = placement_parser2
                            else:
                                if placement_parser2 is not None:
                                    placement_parser1.merge(placement_parser2)
                                placement_parser = placement_parser1
                        else:
                            placement_parser = extract_placement_parser(
                                sample_name, singlem_package, readset.tmpfile_basename,
                                taxonomy_bihash)
                        taxonomies = {}
                    elif singlem_assignment_method == NO_ASSIGNMENT_METHOD:
                        assignment_methods = SingleAnswerAssignmentMethodStore(singlem_assignment_method)
                        taxonomies = {}
                    else:
                        raise Exception("Programming error")

                else: # Taxonomy has not been assigned.
                    assignment_methods = SingleAnswerAssignmentMethodStore(NO_ASSIGNMENT_METHOD)
                    if known_sequence_taxonomy:
                        taxonomies = known_sequence_tax
                    else:
                        taxonomies = {}
                new_infos = list(self._seqs_to_counts_and_taxonomy(
                    aligned_seqs, singlem_assignment_method,
                    known_sequence_tax if known_sequence_taxonomy else {},
                    taxonomies,
                    equal_best_taxonomies if singlem_assignment_method in (
                        DIAMOND_ASSIGNMENT_METHOD,
                        SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD) else None,
                    placement_parser if singlem_assignment_method == PPLACER_ASSIGNMENT_METHOD else None,
                    assignment_methods,
                ))

                if output_jplace:
                    if analysing_pairs:
                        raise Exception("output_jplace is not currently implemented with paired read input")
                    else:
                        base_dir = assignment_result._base_dir(
                            sample_name, singlem_package, readset.tmpfile_basename)
                        input_jplace_file = os.path.join(base_dir, "placements.jplace")
                        output_jplace_file = "%s_%s_%s.jplace" % (
                            output_jplace, sample_name, singlem_package.graftm_package_basename())
                        logging.info("Writing jplace file '%s'" % output_jplace_file)
                        logging.debug("Converting jplace file %s to singlem jplace file %s" % (
                            input_jplace_file, output_jplace_file))
                        with open(output_jplace_file, 'w') as output_jplace_io:
                            with open(input_jplace_file) as input_jplace_io:
                                self._write_jplace_from_infos(
                                    input_jplace_io, new_infos, output_jplace_io)

                return new_infos

        if analysing_pairs:
            self._remove_reverse_reads_detected_in_forward(maybe_paired_readset)

        new_infos = process_readset(
            maybe_paired_readset,
            analysing_pairs,
            diamond_forward_qseqs,
            diamond_reverse_qseqs)

        add_info(new_infos, otu_table_object, not assign_taxonomy)

    def lca_taxonomy(self, tax_hash, hits):
        lca = []
        hit_taxonomies = list([tax_hash[h] for h in hits])
        for (i, taxon) in enumerate(hit_taxonomies[0]):
            if all([len(h) > i and h[i]==taxon for h in hit_taxonomies]):
                lca.append(taxon)
            else:
                break
        if lca == []:
            return 'Root'
        else:
            return 'Root; '+';'.join(lca)

    def _seqs_to_counts_and_taxonomy(self, sequences,
                                     assignment_method,
                                     otu_sequence_assigned_taxonomies,
                                     per_read_taxonomies,
                                     per_read_equal_best_taxonomies,
                                     placement_parser,
                                     taxonomy_assignment_methods):
        '''Given an array of UnalignedAlignedNucleotideSequence objects, and taxonomic
        assignment-related results, yield over 'Info' objects that contain e.g.
        the counts of the aggregated sequences and corresponding median
        taxonomies.

        Parameters
        ----------
        sequences: iterable of UnalignedAlignedNucleotideSequence
        assignment_method: str
            e.g. DIAMOND_EXAMPLE_BEST_HIT_ASSIGNMENT_METHOD
        otu_sequence_assigned_taxonomies: dict of str to str
            assignments known based on the OTU sequence alone
        per_read_taxonomies: dict-like of read name to taxonomy
        per_read_equal_best_taxonomies: dict-like of read name to list of taxonomies that are equal top hits.
        placement_parser: PlacementParser
            Used only if assignment_method is PPLACER_ASSIGNMENT_METHOD.
        taxonomy_assignment_methods: SingleAnswerAssignmentMethodStore or MultiAnswerAssignmentMethodStore
            What method(s) were used to assign taxonomy to individual OTUs.
        '''
        class CollectedInfo:
            def __init__(self):
                self.count = 0
                self.taxonomies = []
                self.equal_best_taxonomies = []
                self.names = []
                self.unaligned_sequences = []
                self.coverage = 0.0
                self.aligned_lengths = []
                self.orf_names = []
                self.known_sequence_taxonomies = []
                self.unaligned_sequence_variants = []

        seq_to_collected_info = {}
        for s in sequences:
            if s.aligned_sequence in otu_sequence_assigned_taxonomies or \
                per_read_taxonomies is None:
                tax = None
                equal_best_tax = None
            else:
                try:
                    tax = per_read_taxonomies[s.name]
                except KeyError:
                    tax = ''
                    if per_read_equal_best_taxonomies is not None:
                        equal_best_tax = ''
                    if assignment_method != NO_ASSIGNMENT_METHOD and \
                       assignment_method != PPLACER_ASSIGNMENT_METHOD:
                        # happens sometimes when HMMER picks up something where
                        # diamond does not, or when the prefilter hit qualifies
                        # but the hit to the gene-specific dmnd does not.
                        logging.warning("Did not find any taxonomy information for %s" % s.name)
                        tax = 'Root'
                try:
                    if per_read_equal_best_taxonomies is not None:
                        equal_best_tax = per_read_equal_best_taxonomies[s.name]
                except KeyError:
                    if per_read_equal_best_taxonomies is not None:
                        equal_best_tax = None

            try:
                collected_info = seq_to_collected_info[s.aligned_sequence]
            except KeyError:
                collected_info = CollectedInfo()
                seq_to_collected_info[s.aligned_sequence] = collected_info

            collected_info.count += 1
            if per_read_taxonomies is not None:
                collected_info.taxonomies.append(tax)
            if per_read_equal_best_taxonomies is not None and equal_best_tax is not None:
                collected_info.equal_best_taxonomies.append(equal_best_tax)
            collected_info.names.append(s.name)
            collected_info.unaligned_sequences.append(s.unaligned_sequence)
            collected_info.coverage += s.coverage_increment()
            collected_info.aligned_lengths.append(s.aligned_length)
            collected_info.orf_names.append(s.orf_name)
            collected_info.unaligned_sequence_variants.append(s.unaligned_sequence_variants)

        class Info:
            def __init__(self, seq, count, taxonomy, equal_best_taxonomies, names, unaligned_sequences, coverage, aligned_lengths, taxonomy_assignment_method, unaligned_sequence_variants):
                self.seq = seq
                self.count = count
                self.taxonomy = taxonomy
                self.equal_best_taxonomies = equal_best_taxonomies
                self.names = names
                self.unaligned_sequences = unaligned_sequences
                self.coverage = coverage
                self.aligned_lengths = aligned_lengths
                self.taxonomy_assignment_method = taxonomy_assignment_method
                self.unaligned_sequence_variants = unaligned_sequence_variants

        for seq, collected_info in seq_to_collected_info.items():
            # All seqs in OTU have the same assignment method, except in rare
            # cases such as when a sequence passes the prefilter but then has no
            # diamond hits to an individual gene
            otu_taxonomy_assignment_method = None
            for name in collected_info.names:
                # Sometimes an OTU will have have some reads with an assignment,
                # and some with none. Take the first non-None value, as the all
                # non-None values should be the same.
                otu_taxonomy_assignment_method = taxonomy_assignment_methods.get_assignment_method(name)
                if otu_taxonomy_assignment_method is not None:
                    break

            if s.aligned_sequence in otu_sequence_assigned_taxonomies:
                tax = otu_sequence_assigned_taxonomies[s.aligned_sequence].taxonomy
            elif assignment_method == DIAMOND_EXAMPLE_BEST_HIT_ASSIGNMENT_METHOD:
                tax = collected_info.taxonomies[0]
                if tax is None: tax = ''
            elif assignment_method == PPLACER_ASSIGNMENT_METHOD and placement_parser is not None:
                placed_tax = placement_parser.otu_placement(
                    collected_info.orf_names)
                if placed_tax is None:
                    tax = ''
                else:
                    tax = '; '.join(placed_tax)
            elif per_read_taxonomies is None:
                tax = ''
            else:
                tax = self._median_taxonomy(collected_info.taxonomies)
                if per_read_equal_best_taxonomies is not None:
                    if otu_taxonomy_assignment_method == DIAMOND_ASSIGNMENT_METHOD:
                        equal_best_tax = collected_info.equal_best_taxonomies
                    else:
                        # For query assigned taxonomies this is right
                        if collected_info.equal_best_taxonomies != []:
                            equal_best_tax = collected_info.equal_best_taxonomies[0]
                        else:
                            equal_best_tax = None

            yield Info(seq,
                       collected_info.count,
                       tax,
                       equal_best_tax if per_read_equal_best_taxonomies is not None else None,
                       collected_info.names,
                       collected_info.unaligned_sequences,
                       collected_info.coverage,
                       collected_info.aligned_lengths,
                       otu_taxonomy_assignment_method,
                       collected_info.unaligned_sequence_variants)

    def _median_taxonomy(self, taxonomies):
        levels_to_counts = []
        for tax_string in taxonomies:
            for i, tax in enumerate(tax_string.split(';')):
                tax = tax.strip()
                if i >= len(levels_to_counts):
                    levels_to_counts.append({})
                try:
                    levels_to_counts[i][tax] += 1
                except KeyError:
                    levels_to_counts[i][tax] = 1

        median_tax = []
        for level_counts in levels_to_counts:
            max_count = 0
            max_tax = None
            for tax, count in level_counts.items():
                if count > max_count:
                    max_count = count
                    max_tax = tax
            if float(max_count) / len(taxonomies) > 0.5:
                median_tax.append(max_tax)
            else:
                break
        return '; '.join(median_tax)

    def _write_jplace_from_infos(self, input_jplace_io, infos, output_jplace_io):

        jplace = json.load(input_jplace_io)
        if jplace['version'] != 3:
            raise Exception("SingleM currently only works with jplace version 3 files, sorry")

        name_to_info = {}
        for info in infos:
            for name in info.names:
                name_to_info[name] = info

        # rewrite placements to be OTU-wise instead of sequence-wise
        orfm_utils = OrfMUtils()
        another_regex = re.compile(r'_\d+$')
        sequence_to_count = {}
        sequence_to_example_p = {}

        for placement in jplace['placements']:
            if 'nm' not in placement:
                raise Exception("Unexpected jplace format detected in placement %s" % placement)
            for name_and_count in placement['nm']:
                if len(name_and_count) != 2:
                    raise Exception("Unexpected jplace format detected in nm %s" % name_and_count)
                name, count = name_and_count
                real_name = another_regex.sub('', orfm_utils.un_orfm_name(name))
                info = name_to_info[real_name]
                sequence = info.seq

                try:
                    sequence_to_count[sequence] += count
                except KeyError:
                    sequence_to_count[sequence] = count

                if real_name == info.names[0] and \
                   sequence not in sequence_to_example_p: # For determinism:
                    sequence_to_example_p[sequence] = placement['p']

        new_placements = {}
        for sequence, example_p in sequence_to_example_p.items():
            new_placements[sequence] = {}
            new_placements[sequence]['nm'] = [[sequence, sequence_to_count[sequence]]]
            new_placements[sequence]['p'] = example_p

        jplace['placements'] = list(new_placements.values())
        json.dump(jplace, output_jplace_io)

    def _graftm_command_prefix(self, is_protein):
        # --min_orf_length is unused for nucleotide HMMs but does no harm.
        cmd = "graftM graft "\
              "--verbosity %s "\
              "--input_sequence_type nucleotide " % self._graftm_verbosity
        if self._evalue: cmd += ' --evalue %s' % self._evalue
        if self._restrict_read_length: cmd += ' --restrict_read_length %i' % self._restrict_read_length

        if is_protein:
            cmd += " --min_orf_length %s " % self._min_orf_length
            if self._filter_minimum_protein:
                cmd += "  --filter_minimum %i" % self._filter_minimum_protein
        elif self._filter_minimum_nucleotide:
            cmd += "  --filter_minimum %i" % self._filter_minimum_nucleotide

        return cmd+' '

    def _search(self, singlem_package_database, forward_read_files, reverse_read_files):
        '''Find all reads that match one or more of the search HMMs in the
        singlem_package_database.
        Parameters
        ----------
        singlem_package_database: Metapackage
            packages to search the reads for
        forward_read_files: list of str
            paths to the sequences to be searched
        reverse_read_files: list of str or None
            paths to the reverse sequences to be searched, or None to run in
            unpaired mode. Must be the same length as forward_read_files unless
            None.
        Returns
        -------
        SingleMPipeSearchResult
        '''
        graftm_protein_search_directory = os.path.join(
            self._working_directory, 'graftm_protein_search')
        graftm_nucleotide_search_directory = os.path.join(
            self._working_directory, 'graftm_nucleotide_search')

        def run(hmm_paths, output_directory, is_protein):
            cmd = self._graftm_command_prefix(is_protein) + \
                  "--threads %i "\
                  "--forward %s "\
                  "--search_only "\
                  "--translation_table %i "\
                  "--search_hmm_files %s "\
                  "--output_directory %s "\
                  "--aln_hmm_file %s " % (
                      self._num_threads,
                      ' '.join(forward_read_files),
                      self._translation_table,
                      ' '.join(hmm_paths),
                      output_directory,
                      hmm_paths[0])
            if reverse_read_files is not None:
                cmd += "--reverse {} ".format(
                    ' '.join(reverse_read_files))
            extern.run(cmd)

        num_singlem_packages = len(singlem_package_database.protein_packages())+\
                               len(singlem_package_database.nucleotide_packages())
        logging.info("Searching with %i SingleM package(s)" % num_singlem_packages)

        # Run searches for proteins
        hmms = singlem_package_database.protein_search_hmm_paths()
        doing_proteins = False
        if len(hmms) > 0:
            doing_proteins = True
            logging.info("Searching for reads matching %i different protein HMM(s)" % len(hmms))
            run(hmms, graftm_protein_search_directory, True)

        # Run searches for nucleotides
        hmms = singlem_package_database.nucleotide_search_hmm_paths()
        doing_nucs = False
        if len(hmms) > 0:
            doing_nucs = True
            logging.info("Searching for reads matching %i different nucleotide HMM(s)" % len(hmms))
            run(hmms, graftm_nucleotide_search_directory, False)

        logging.info("Finished search phase")
        analysing_pairs = reverse_read_files is not None
        protein_graftm = GraftMResult(graftm_protein_search_directory, analysing_pairs, search_hmm_files=hmms) if \
                         doing_proteins else None
        nuc_graftm = GraftMResult(graftm_nucleotide_search_directory, analysing_pairs, search_hmm_files=hmms) if \
                     doing_nucs else None
        return SingleMPipeSearchResult(
            protein_graftm, nuc_graftm, analysing_pairs)

    def _separate_searches(self, search_result):
        graftm_separate_directory_base = os.path.join(self._working_directory, 'graftm_separates')
        os.mkdir(graftm_separate_directory_base)
        logging.info("Running separate alignments in GraftM..")
        commands = []

        def command(singlem_package, hit_files, is_protein, analysing_pairs):
            cmd = self._graftm_command_prefix(is_protein) + \
                "--threads %i "\
                "--translation_table %i "\
                "--graftm_package %s --output_directory %s/%s "\
                "--search_only" % (
                    1, #use 1 thread since most likely better to parallelise processes with extern
                    self._translation_table,
                    singlem_package.graftm_package_path(),
                    graftm_separate_directory_base,
                    os.path.basename(singlem_package.graftm_package_path()))
            if analysing_pairs:
                cmd += ' --forward {} --reverse {}'.format(
                    ' '.join([h[0] for h in hit_files]),
                    ' '.join([h[1] for h in hit_files]))
            else:
                cmd += ' --forward {}'.format(
                    ' '.join(hit_files))
            return cmd

        # Gather commands for aligning protein packages
        analysing_pairs = search_result.analysing_pairs
        for singlem_package in self._singlem_package_database.protein_packages():
            commands.append(command(
                singlem_package,
                list(search_result.protein_hit_paths().values()),
                True,
                analysing_pairs))
        # Gather commands for aligning nucleotide packages.
        for singlem_package in self._singlem_package_database.nucleotide_packages():
            temporary_hit_files = [tf for _, tf in \
                search_result.direction_corrected_nucleotide_read_files()]
            commands.append(command(
                singlem_package,
                temporary_hit_files,
                False,
                analysing_pairs))

        extern.run_many(commands, num_threads=self._num_threads)
        return SingleMPipeSeparateSearchResult(
            graftm_separate_directory_base,
            search_result.samples_with_hits(),
            analysing_pairs)

    def _create_chunks_from_sample_file(self, sample_file_path):
        """Create chunk files from a sample file, returning (list of chunk file paths, total sequence count)."""
        chunk_files = []
        total_seq_count = 0
        with open(sample_file_path) as query_in:
            current_chunk_count = 0
            current_chunk_sequences_fh = None
            for (name, seq, _) in SeqReader().readfq(query_in):
                if current_chunk_count == 0:
                    current_chunk_sequences_fh = tempfile.NamedTemporaryFile(prefix='singlem-diamond-chunk', delete=False)
                current_chunk_count += 1
                total_seq_count += 1
                current_chunk_sequences_fh.write(">{}\n{}\n".format(name, seq).encode())
                if current_chunk_count == 1000:
                    current_chunk_sequences_fh.close()
                    chunk_files.append(current_chunk_sequences_fh.name)
                    current_chunk_count = 0
                    current_chunk_sequences_fh = None
            if current_chunk_count > 0:
                current_chunk_sequences_fh.close()
                chunk_files.append(current_chunk_sequences_fh.name)
        return chunk_files, total_seq_count

    def _assign_taxonomy(self, extracted_reads, assignment_method, assignment_threads,
        diamond_taxonomy_assignment_performance_parameters, assignment_singlem_db):

        graftm_align_directory_base = os.path.join(self._working_directory, 'graftm_aligns')
        os.mkdir(graftm_align_directory_base)
        commands = []

        def generate_tempfile_for_readset(readset):
            tmp = tempfile.NamedTemporaryFile(
                mode='w',
                prefix='singlem-readset.%s' % readset.sample_name, suffix=".fasta",
                delete=False)
            # Record basename (remove .fasta) so that the graftm output
            # file is recorded for later on in pipe.
            tmpbase = os.path.basename(tmp.name[:-6])
            readset.tmpfile_basename = tmpbase
            return tmp

        def write_unaligned_fasta(unknown_sequences, io):
            for s in unknown_sequences:
                io.write(">")
                io.write(s.name)
                io.write("\n")
                io.write(s.unaligned_sequence)
                io.write("\n")

        def deduplicate_sequences_to_most_common(sequences):
            from collections import defaultdict
            seq_groups = defaultdict(list)
            for s in sequences:
                seq_groups[s.unaligned_sequence].append(s)
            representatives = []
            rep_to_originals = {}
            for window_seq, group in seq_groups.items():
                rep = group[0]
                representatives.append(rep)
                rep_to_originals[rep.name] = [s.name for s in group]
            return representatives, rep_to_originals

        num_seqs_before_query = None
        if assignment_method == SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD:

            logging.info("Assigning taxonomy by singlem query ..")
            from .pipe_taxonomy_assigner_by_query import PipeTaxonomyAssignerByQuery
            from .sequence_database import SMAFA_NAIVE_INDEX_FORMAT
            method = SMAFA_NAIVE_INDEX_FORMAT
            
            # Count number of unknown sequences entering the query step (before
            # any are assigned). Used below to report the fraction that fall
            # through to diamond blastx as a fallback.
            num_seqs_before_query = 0
            for _, readsets in extracted_reads.each_package_wise():
                for readset in readsets:
                    if extracted_reads.analysing_pairs:
                        num_seqs_before_query += len(readset[0].unknown_sequences) + len(readset[1].unknown_sequences)
                    else:
                        num_seqs_before_query += len(readset.unknown_sequences)

            query_based_assignment_result = PipeTaxonomyAssignerByQuery().assign_taxonomy(
                extracted_reads, assignment_singlem_db, method, self._max_species_divergence)
            logging.info("Finished running singlem query-based taxonomic assignment, now running diamond using {} thread(s) ..".format(self._num_threads))

        # Run each one at a time serially so that the number of threads is
        # respected, to save RAM as one DB needs to be loaded at once, and so
        # fewer open files are needed, so that the open file count limit is
        # eased.
        diamond_results = []
        all_tmp_files = []
        # Collect all package data for batch processing
        package_data = []  # List of (singlem_package, tmp_files)
        all_rep_to_originals = {}
        for singlem_package, readsets in extracted_reads.each_package_wise():
            tmp_files = []
            for readset in readsets:
                if extracted_reads.analysing_pairs:
                    if assignment_method == SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD:

                        # Only assign taxonomy to the sequences that are still
                        # "unknown" after the query. If modifying the below
                        # code, watch for situations where the forward and
                        # reverse read have the same name, which causes
                        # downstream problems.
                        still_unknown_sequences = [\
                            [u for u in readset[0].unknown_sequences if not \
                                query_based_assignment_result.is_assigned_taxonomy(singlem_package, readset[0].sample_name, u.name, 0)],
                            [u for u in readset[1].unknown_sequences if not \
                                query_based_assignment_result.is_assigned_taxonomy(singlem_package, readset[0].sample_name, u.name, 1)]]

                        if len(still_unknown_sequences[0] + still_unknown_sequences[1]) > 0:
                            logging.debug("Assigning taxonomy with DIAMOND for {} and {} out of {} and {} sequences ({}% and {}%) for sample {}, package {}".format(
                                len(still_unknown_sequences[0]), len(still_unknown_sequences[1]),
                                len(readset[0].unknown_sequences), len(readset[1].unknown_sequences),
                                "{:.1f}".format(100.0*len(still_unknown_sequences[0])/len(readset[0].unknown_sequences)) if len(readset[0].unknown_sequences) > 0 else 'n/a',
                                "{:.1f}".format(100.0*len(still_unknown_sequences[1])/len(readset[1].unknown_sequences)) if len(readset[1].unknown_sequences) > 0 else 'n/a',
                                readset[0].sample_name,
                                os.path.basename(singlem_package.base_directory())))
                    else:
                        still_unknown_sequences = (readset[0].unknown_sequences, readset[1].unknown_sequences)

                    if len(still_unknown_sequences[0] + still_unknown_sequences[1]) > 0:
                        logging.debug("Creating temp readset files.")
                        forward_tmp = generate_tempfile_for_readset(readset[0])
                        reverse_tmp = generate_tempfile_for_readset(readset[1])

                        # Some pairs will only have one side of the pair
                        # aligned, some pairs both. Fill in the forward and
                        # reverse files with dummy data as necessary
                        #
                        # The dummy sequence must have an ORF with
                        # >min_orf_length bases because otherwise if there are
                        # no sequences, hmmsearch inside graftm croaks.
                        dummy_sequence = 'ATG'+''.join(['A']*self._min_orf_length)
                        reverse_tmp.write(">dummy\n{}\n".format(dummy_sequence))
                        forward_tmp.write(">dummy\n{}\n".format(dummy_sequence))

                        fwd_reps, fwd_rep_to_originals = deduplicate_sequences_to_most_common(still_unknown_sequences[0])
                        rev_reps, rev_rep_to_originals = deduplicate_sequences_to_most_common(still_unknown_sequences[1])
                        all_rep_to_originals[(singlem_package, readset[0].sample_name, 0)] = fwd_rep_to_originals
                        all_rep_to_originals[(singlem_package, readset[0].sample_name, 1)] = rev_rep_to_originals
                        logging.debug("Deduplicated {}/{} fwd/rev sequences to {}/{} representatives for DIAMOND".format(
                            len(still_unknown_sequences[0]), len(still_unknown_sequences[1]),
                            len(fwd_reps), len(rev_reps)))
                        forward_seq_names = {}
                        for (i, s) in enumerate(fwd_reps):
                            forward_seq_names[s.name] = i
                            write_unaligned_fasta([s], forward_tmp)
                        reverse_name_to_seq = {}
                        for s in rev_reps:
                            reverse_name_to_seq[s.name] = s
                        for name in forward_seq_names.keys():
                            if name in reverse_name_to_seq:
                                write_unaligned_fasta(
                                    [reverse_name_to_seq.pop(name)], reverse_tmp)
                        for name, seq in reverse_name_to_seq.items():
                            write_unaligned_fasta([seq], reverse_tmp)

                        # Close immediately to avoid the "too many open files" error.
                        forward_tmp.close()
                        reverse_tmp.close()
                        tmp_files.append([readset[0].sample_name, forward_tmp, reverse_tmp])
                else:
                    if len(readset.unknown_sequences) > 0:
                        logging.debug("Creating temp readset file.")
                        tmp = generate_tempfile_for_readset(readset)
                        if assignment_method == SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD:

                            # Only assign taxonomy to the sequences that are
                            # still "unknown" after the query.
                            still_unknown_sequences = \
                                [u for u in readset.unknown_sequences if not \
                                    query_based_assignment_result.is_assigned_taxonomy(singlem_package, readset.sample_name, u.name, None)]

                            logging.debug("Assigning taxonomy with DIAMOND for {} out of {} sequences ({:.1f}%) for sample {}, package {}".format(
                                len(still_unknown_sequences),
                                len(readset.unknown_sequences),
                                100.0*len(still_unknown_sequences)/len(readset.unknown_sequences),
                                readset.sample_name,
                                os.path.basename(singlem_package.base_directory())))
                        else:
                            still_unknown_sequences = readset.unknown_sequences
                        if assignment_method == SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD:
                            reps, rep_to_originals = deduplicate_sequences_to_most_common(still_unknown_sequences)
                            all_rep_to_originals[(singlem_package, readset.sample_name, None)] = rep_to_originals
                            logging.debug("Deduplicated {} sequences to {} representatives for DIAMOND".format(
                                len(still_unknown_sequences), len(reps)))
                            write_unaligned_fasta(reps, tmp)
                        else:
                            write_unaligned_fasta(still_unknown_sequences, tmp)
                        tmp_files.append([readset.sample_name, tmp])
                        # Close immediately to avoid the "too many open files" error.
                        tmp.close()

            if len(tmp_files) > 0:
                all_tmp_files.extend(tmp_files)
                package_data.append((singlem_package, tmp_files))

        # Now process all packages together with a single progress bar
        if len(package_data) > 0 and assignment_method in (
            DIAMOND_ASSIGNMENT_METHOD,
            DIAMOND_EXAMPLE_BEST_HIT_ASSIGNMENT_METHOD,
            SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD):

            # Note that these parameters should sync well with those
            # querying the prefilter, otherwise there ends up being
            # reads that are assigned no taxonomy.
            cmd_stub = "diamond blastx " \
                "--outfmt 6 qseqid sseqid bitscore " \
                "--top 1 " \
                "--evalue 0.01 " \
                "--threads 1 " \
                "--query-gencode %i " \
                "--masking 0 " \
                "%s" \
                "%s " % (
                    self._translation_table,
                    "--frameshift 15 " if self._frameshift else "",
                    diamond_taxonomy_assignment_performance_parameters)

            # Phase 1: Create ALL chunk files for ALL samples in ALL packages
            all_sample_chunks = {}  # {(singlem_package, sample_name, direction): [chunk_files]}
            total_sequences = 0
            for singlem_package, tmp_files in package_data:
                sample_chunks = {}  # {(singlem_package, sample_name, direction): [chunk_files]}
                if extracted_reads.analysing_pairs:
                    for (sample_name, t0, t1) in tmp_files:
                        logging.debug("Creating chunks for forward reads file {} ..".format(t0.name))
                        forward_chunks, forward_count = self._create_chunks_from_sample_file(t0.name)
                        sample_chunks[(singlem_package, sample_name, 0)] = forward_chunks
                        total_sequences += forward_count
                        
                        logging.debug("Creating chunks for reverse reads file {} ..".format(t1.name))
                        reverse_chunks, reverse_count = self._create_chunks_from_sample_file(t1.name)
                        sample_chunks[(singlem_package, sample_name, 1)] = reverse_chunks
                        total_sequences += reverse_count
                else:
                    for (sample_name, t) in tmp_files:
                        logging.debug("Creating chunks for single-ended reads file {} ..".format(t.name))
                        single_chunks, single_count = self._create_chunks_from_sample_file(t.name)
                        sample_chunks[(singlem_package, sample_name, None)] = single_chunks
                        total_sequences += single_count
                
                all_sample_chunks.update(sample_chunks)

            # Phase 2: Run diamond on ALL chunks in parallel across ALL samples and packages
            def run_diamond_chunk(chunk_file_path, pkg):
                with tempfile.NamedTemporaryFile(prefix='singlem_diamond_assignment_output') as diamond_out:
                    cmd2 = cmd_stub+"-q '%s' -d '%s' -o %s" % (
                        chunk_file_path, pkg.graftm_package().diamond_database_path(), diamond_out.name
                    )
                    # logging.debug("Running taxonomic assignment command: {}".format(cmd2))
                    extern.run(cmd2)

                    chunk_best_hits = {}
                    chunk_best_hit_bitscores = {}

                    with open(diamond_out.name) as d:
                        for row in csv.reader(d, delimiter='\t'):
                            if len(row) != 3:
                                raise Exception("Unexpected number of CSV row elements detected in line: {}".format(row))
                            query = row[0]
                            subject = row[1]
                            bitscore = float(row[2])
                            if query in chunk_best_hit_bitscores:
                                if bitscore > chunk_best_hit_bitscores[query]:
                                    raise Exception("Unexpected order of DIAMOND results during taxonomy assignment")
                                elif bitscore == chunk_best_hit_bitscores[query]:
                                    chunk_best_hits[query].append(subject)
                            else:
                                chunk_best_hits[query] = [subject]
                                chunk_best_hit_bitscores[query] = bitscore

                    return chunk_best_hits

            # Helper function to aggregate chunk results
            def aggregate_chunk_results(chunk_results, key, chunk_best_hits, assignment_method):
                """Aggregate chunk best hits into chunk_results dictionary."""
                # Initialize if needed
                if key not in chunk_results:
                    chunk_results[key] = {}
                
                # Aggregate results based on assignment method
                if assignment_method == DIAMOND_EXAMPLE_BEST_HIT_ASSIGNMENT_METHOD:
                    for (query, best_hit_ids) in chunk_best_hits.items():
                        chunk_results[key][query] = best_hit_ids[0]
                elif assignment_method in (
                    DIAMOND_ASSIGNMENT_METHOD,
                    SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD):
                    for (query, best_hit_ids) in chunk_best_hits.items():
                        chunk_results[key][query] = best_hit_ids
                else:
                    raise Exception("Programming error")

            chunk_results = {}  # {(pkg, sample, direction): {query: best_hits}}
            
            # Use serial processing for single thread to avoid ThreadPoolExecutor overhead
            total_chunks = sum(len(chunk_files) for chunk_files in all_sample_chunks.values())
            num_packages = len(package_data)
            if total_sequences == 0:
                logging.info("No OTUs to assign taxonomy to with DIAMOND blastx.")
            elif num_seqs_before_query is None:
                logging.info("Assigning taxonomy with DIAMOND blastx to {} OTUs ..".format(total_sequences))
            else:
                logging.info("Assigning taxonomy with DIAMOND blastx to {} OTUs (The {:.1f}% that were not assigned by smafa) ..".format(
                    total_sequences,
                    100 * total_sequences / num_seqs_before_query))

            do_logging = not sys.stderr.isatty() or total_sequences == 0 or logging.getLogger().level != logging.INFO
            logging_counter = 0
            if self._num_threads == 1:
                with tqdm(
                    total=total_chunks,
                    desc='DIAMOND taxonomy',
                    unit="chunk", 
                    disable=do_logging ) as pbar:

                    for (pkg, sample_name, direction), chunk_files in all_sample_chunks.items():
                        for chunk_file in chunk_files:
                            chunk_best_hits = run_diamond_chunk(chunk_file, pkg)
                            aggregate_chunk_results(chunk_results, (pkg, sample_name, direction), chunk_best_hits, assignment_method)

                            pbar.update(1)
                            if do_logging:
                                logging_counter += 1
                                logging.info("Finished DIAMOND blastx chunk {} of {}".format(logging_counter, total_chunks))
            else:
                # Parallel processing with ThreadPoolExecutor and tqdm
                # Flatten nested loops into a list of tasks
                chunk_tasks = []
                for (pkg, sample_name, direction), chunk_files in all_sample_chunks.items():
                    for chunk_file in chunk_files:
                        chunk_tasks.append((chunk_file, pkg, (pkg, sample_name, direction)))
                
                # Wrapper function that returns both result and key
                def run_diamond_chunk_with_key(task):
                    chunk_file, pkg, key = task
                    chunk_best_hits = run_diamond_chunk(chunk_file, pkg)
                    return (key, chunk_best_hits)
                
                # Execute with progress bar using as_completed for better exception handling
                with tqdm(
                    total=len(chunk_tasks),
                    desc='DIAMOND taxonomy',
                    unit="chunk", 
                    disable=do_logging) as pbar:

                    with ThreadPoolExecutor(max_workers=self._num_threads) as executor:
                        # Submit all tasks and create futures mapping
                        futures = {executor.submit(run_diamond_chunk_with_key, task): task for task in chunk_tasks}
                        
                        # Process results as they complete
                        for future in as_completed(futures):
                            task = futures[future]
                            try:
                                key, chunk_best_hits = future.result()
                                aggregate_chunk_results(chunk_results, key, chunk_best_hits, assignment_method)
                                if do_logging:
                                    logging_counter += 1
                                    logging.info("Finished DIAMOND blastx chunk {} of {}".format(logging_counter, total_chunks))
                                pbar.update(1)
                            except Exception as e:
                                logging.error("Failed to process chunk {}: {}".format(task, e))
                                raise

            # Phase 3: Cleanup chunk files and organize results by package
            for chunk_files in all_sample_chunks.values():
                for chunk_file in chunk_files:
                    os.remove(chunk_file)

            # Phase 3b: Expand representative results back to all original sequences
            for key, rep_map in all_rep_to_originals.items():
                if key in chunk_results:
                    expanded = {}
                    for rep_name, orig_names in rep_map.items():
                        if rep_name in chunk_results[key]:
                            result = chunk_results[key][rep_name]
                            for orig_name in orig_names:
                                expanded[orig_name] = result
                    chunk_results[key].update(expanded)

            # Reorganize results into the expected format per package
            for singlem_package, tmp_files in package_data:
                if extracted_reads.analysing_pairs:
                    forward_results = []
                    reverse_results = []
                    sample_names = []
                    for (sample_name, t0, t1) in tmp_files:
                        sample_names.append(sample_name)
                        forward_results.append(chunk_results.get((singlem_package, sample_name, 0), {}))
                        reverse_results.append(chunk_results.get((singlem_package, sample_name, 1), {}))
                    diamond_results.append([singlem_package, sample_names, [forward_results, reverse_results]])
                else:
                    single_results = []
                    sample_names = []
                    for (sample_name, t) in tmp_files:
                        sample_names.append(sample_name)
                        single_results.append(chunk_results.get((singlem_package, sample_name, None), {}))
                    diamond_results.append([singlem_package, sample_names, single_results])

        # Handle PPLACER assignment method separately (still per-package)
        if assignment_method == PPLACER_ASSIGNMENT_METHOD:
            for singlem_package, tmp_files in package_data:
                if len(tmp_files) > 0:
                    cmd = "%s "\
                        "--threads %i "\
                        "--graftm_package %s "\
                        "--max_samples_for_krona 0 "\
                        "--assignment_method %s " % (
                            self._graftm_command_prefix(singlem_package.is_protein_package()),
                            self._num_threads,
                            singlem_package.graftm_package_path(),
                            assignment_method)
                    if extracted_reads.analysing_pairs:
                        cmd += "--output_directory {}/{} ".format(
                            graftm_align_directory_base,
                            singlem_package.graftm_package_basename())
                        cmd += " --forward {} --reverse {}".format(
                            ' '.join(t0.name for (_, t0, t1) in tmp_files),
                            ' '.join(t1.name for (_, t0, t1) in tmp_files))
                        commands.append(cmd)
                    else:
                        cmd += "--output_directory {}/{} ".format(
                            graftm_align_directory_base,
                            singlem_package.graftm_package_basename())
                        tmpnames = list([tg.name for (_, tg) in tmp_files])
                        cmd += " --forward {} ".format(
                            ' '.join(tmpnames))
                        commands.append(cmd)

                else:
                    raise Exception("Programming error")

        extern.run_many(commands, num_threads=assignment_threads)
        logging.info("Finished running taxonomic assignment")

        # Remove tmpfiles
        for li in all_tmp_files:
            if len(li) == 2:
                # single-ended
                os.remove(li[1].name)
            elif len(li) == 3:
                # paired
                os.remove(li[1].name)
                os.remove(li[2].name)

        if assignment_method == DIAMOND_ASSIGNMENT_METHOD:
            return DiamondTaxonomicAssignmentResult(diamond_results, extracted_reads.analysing_pairs)
        elif assignment_method == DIAMOND_EXAMPLE_BEST_HIT_ASSIGNMENT_METHOD:
            return DiamondExampleTaxonomicAssignmentResult(diamond_results, extracted_reads.analysing_pairs)
        elif assignment_method == SMAFA_NAIVE_THEN_DIAMOND_ASSIGNMENT_METHOD:
            return QueryThenDiamondTaxonomicAssignmentResult(
                query_based_assignment_result,
                DiamondTaxonomicAssignmentResult(diamond_results, extracted_reads.analysing_pairs),
                extracted_reads.analysing_pairs)
        elif assignment_method == PPLACER_ASSIGNMENT_METHOD:
            return SingleMPipeTaxonomicAssignmentResult(graftm_align_directory_base)
        else:
            raise Exception("Programming error")

    def _diamond_assign_taxonomy_paired_output_directory(
            self, graftm_align_directory_base, singlem_package, is_forward):
        return "{}/{}_{}".format(
            graftm_align_directory_base,
            singlem_package.graftm_package_basename(),
            "read1" if is_forward else "read2")

    @staticmethod
    def _read_columns_sorted_by_name(names, unaligned_sequences, aligned_lengths, unaligned_sequence_variants):
        '''Put an OTU's per-read data in read name order.

        These lists are parallel - index i describes the same read in each - and
        they go into the OTU table that way, so they have to be reordered
        together. Sorting only some of them pairs a read with another read's
        aligned length, which is visible whenever the reads of one OTU do not all
        have the same one: an insert column inside the window's span counts
        towards nucleotides_aligned without appearing in the window itself, so two
        reads can share a window and still differ there.

        Returns the four lists in name order.
        '''
        reads = sorted(
            zip(names, unaligned_sequences, aligned_lengths, unaligned_sequence_variants),
            key=lambda read: read[0])
        return tuple([read[i] for read in reads] for i in range(4))

    @staticmethod
    def _remove_reverse_reads_detected_in_forward(maybe_paired_readset):
        '''Remove, in-place, reverse reads whose forward mate was also detected
        for this marker, so that each pair is counted once.

        Reads found by the DIAMOND prefilter are named
        '<read name>••<prefilter hit ID before any "~">'. When reference
        sequences are not named '<marker>~<id>', the two mates of a pair can
        carry different suffixes, so mates are matched on the read name before
        '••'.'''
        forward_names = set(
            u.name.split('••')[0] for u in maybe_paired_readset[0].unknown_sequences)
        kept = []
        for u in maybe_paired_readset[1].unknown_sequences:
            if u.name.split('••')[0] in forward_names:
                logging.debug("Removing sequence '{}' from the set of aligned reverse reads".format(
                    u.name))
            else:
                kept.append(u)
        num_removed = len(maybe_paired_readset[1].unknown_sequences) - len(kept)
        maybe_paired_readset[1].unknown_sequences = kept
        logging.debug(
            "Removed {} sequences from reverse read set as the forward read was also detected".format(
                num_removed))

    def _remove_single_sequence_duplicates(self, readset):
        '''In extremely rare circumstances, a single read can have >1 OTU
        sequence that aligns to the same marker gene. Remove these in-place,
        choosing as the right one the one that has the least gaps.'''

        names = [unknown_sequence.name for unknown_sequence in readset.unknown_sequences]
        
        if len(set(names)) < len(names):
            unknown_sequences_to_keep = {}
            for seq_obj in readset.unknown_sequences:
                name = seq_obj.name
  
                if name not in unknown_sequences_to_keep:
                    unknown_sequences_to_keep[name] = seq_obj
                elif unknown_sequences_to_keep[name].aligned_sequence.count('-') > seq_obj.aligned_sequence.count('-'):
                    unknown_sequences_to_keep[name] = seq_obj

            readset.unknown_sequences = list(unknown_sequences_to_keep.values())


class SingleMPipeSearchResult:
    def __init__(self, graftm_protein_result, graftm_nucleotide_result, analysing_pairs):
        self._protein_result = graftm_protein_result
        self._nucleotide_result = graftm_nucleotide_result
        self.analysing_pairs = analysing_pairs

    def protein_hit_paths(self):
        '''Return a dict of sample name to corresponding '_hits.fa' files generated in
        the search step. Do not return those samples where there were no hits.

        If analysing paired data, return an pair of paths (fwd, rev) as the
        values in the Dict.

        '''
        if self._protein_result is None:
            return {}
        else:
            return self._protein_result.unaligned_sequence_paths(require_hits=True)

    def direction_corrected_nucleotide_read_files(self):
        '''For nucleotide HMMs: Iterate over the sample names plus a fasta filename per
        sample, fasta files that are 'direction-corrected' i.e. contain
        sequences in the direction that they were aligned. These tempfiles must
        be closed by code using this function. Do not use this method for
        protein HMMs.

        '''
        if self._nucleotide_result is None:
            # No nucleotide singlem packages
            return
        for sample_name in self._nucleotide_result.sample_names(require_hits=True):
            forward_read_to_score = {}
            reverse_read_to_score = {}
            for hmmout in self._nucleotide_result.hmmout_paths_from_sample_name(sample_name):
                hmmout_result = HMMSearchResult.import_from_nhmmer_table(hmmout)
                for hit in hmmout_result.each(
                        [SequenceSearchResult.QUERY_ID_FIELD,
                         SequenceSearchResult.ALIGNMENT_DIRECTION,
                         SequenceSearchResult.ALIGNMENT_BIT_SCORE]):
                    name = hit[0]
                    score = float(hit[2])
                    is_poorer_score = False
                    if name in forward_read_to_score:
                        if score > forward_read_to_score[name]:
                            del forward_read_to_score[name]
                        else:
                            is_poorer_score = True
                    if name in reverse_read_to_score:
                        if score > reverse_read_to_score[name]:
                            del reverse_read_to_score[name]
                        else:
                            is_poorer_score = True
                    if not is_poorer_score:
                        if hit[1]:
                            forward_read_to_score[name] = score
                        else:
                            reverse_read_to_score[name] = score
            nucs = self._nucleotide_result.unaligned_sequences_path_from_sample_name(sample_name)

            yieldme = os.path.join(self._nucleotide_result.output_directory,
                                   "%s_hits.fa" % sample_name)
            SequenceExtractor().extract_forward_and_reverse_complement(
                forward_read_to_score.keys(), reverse_read_to_score.keys(), nucs, yieldme)
            if os.stat(yieldme).st_size > 0:
                yield sample_name, yieldme

    def samples_with_hits(self):
        '''Return a list of sample names that had at least one hit'''
        return list(set(itertools.chain(
            self.protein_hit_paths().keys(),
            self._nucleotide_result.sample_names(require_hits=True) if
                self._nucleotide_result else [])))

class SingleMPipeSeparateSearchResult:
    def __init__(
            self,
            graftm_separate_directory_base,
            sample_names,
            analysing_pairs):
        self._graftm_separate_directory_base = graftm_separate_directory_base
        self._sample_names = sample_names
        self.analysing_pairs = analysing_pairs

    def _base_dir(self, sample_name, singlem_package):
        if self.analysing_pairs:
            return [
                os.path.join(
                    self._graftm_separate_directory_base,
                    os.path.basename(singlem_package.graftm_package_path()),
                    '{}_forward_hits'.format(sample_name),
                    'forward'),
                os.path.join(
                    self._graftm_separate_directory_base,
                    os.path.basename(singlem_package.graftm_package_path()),
                    '{}_forward_hits'.format(sample_name),
                    'reverse')]
        else:
            return os.path.join(
                self._graftm_separate_directory_base,
                os.path.basename(singlem_package.graftm_package_path()),
                '%s_hits' % sample_name)

    def sequence_files_for_alignment(self, sample_name, singlem_package):
        '''Yield a path to the sequences that are aligned to the HMM.

        '''
        if singlem_package.is_protein_package():
            if self.analysing_pairs:
                base_dirs = self._base_dir(sample_name, singlem_package)
                yield [
                    os.path.join(
                        base_dirs[0],
                        "{}_forward_hits_forward_orf.fa".format(sample_name)),
                    os.path.join(
                        base_dirs[1],
                        "{}_forward_hits_reverse_orf.fa".format(sample_name)),
                ]
            else:
                yield os.path.join(
                    self._base_dir(sample_name, singlem_package),
                    "%s_hits_orf.fa" % sample_name)
        else:
            yield self.nucleotide_sequence_file(sample_name, singlem_package)

    def nucleotide_sequence_file(self, sample_name, singlem_package):
        if self.analysing_pairs:
            base_dirs = self._base_dir(sample_name, singlem_package)
            return [
                os.path.join(
                    base_dirs[0],
                    "{}_forward_hits_forward_hits.fa".format(sample_name)),
                os.path.join(
                    base_dirs[1],
                    "{}_forward_hits_reverse_hits.fa".format(sample_name)),
            ]
        else:
            return os.path.join(
                self._base_dir(sample_name, singlem_package),
                "%s_hits_hits.fa" % sample_name)

    def sample_names(self):
        return self._sample_names

class SingleMPipeTaxonomicAssignmentResult:
    def __init__(self, graftm_output_directory):
        self._graftm_output_directory = graftm_output_directory

    def _base_dir(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._graftm_output_directory,
                            '%s/%s' % (
                                singlem_package.graftm_package_basename(),
                                re.sub(r'\.fasta$','',tmpbase)))

    def _base_dir1(self, sample_name, singlem_package, tmpbase):
        return os.path.join(
            self._graftm_output_directory,
            "{}_read1".format(singlem_package.graftm_package_basename()),
            tmpbase)

    def _base_dir2(self, sample_name, singlem_package, tmpbase):
        return os.path.join(
            self._graftm_output_directory,
            "{}_read2".format(singlem_package.graftm_package_basename()),
            tmpbase)

    def protein_orf_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir(sample_name, singlem_package, tmpbase),
                            "%s_orf.fa" % tmpbase)

    def prealigned_sequence_file(self, sample_name, singlem_package, tmpbase):
        '''path to the sequences that were aligned (ORF for proteins, regular seqs for
        nucleotide).

        '''
        if singlem_package.is_protein_package():
            return self.protein_orf_file(sample_name, singlem_package, tmpbase)
        else:
            return self.nucleotide_hits_file(sample_name, singlem_package, tmpbase)

    def nucleotide_hits_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir(sample_name, singlem_package, tmpbase),
                            "%s_hits.fa" % tmpbase)

    def diamond_assignment_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir(sample_name, singlem_package, tmpbase),
                            '%s_diamond_assignment.daa' % tmpbase)

    def forward_diamond_assignment_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir1(sample_name, singlem_package, tmpbase),
                            '{}_diamond_assignment.daa'.format(tmpbase))

    def reverse_diamond_assignment_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir2(sample_name, singlem_package, tmpbase),
                            '{}_diamond_assignment.daa'.format(tmpbase))

    def read_tax_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir(sample_name, singlem_package, tmpbase),
                            '%s_read_tax.tsv' % tmpbase)

    def forward_read_tax_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir1(sample_name, singlem_package, tmpbase),
                            '{}_read_tax.tsv'.format(tmpbase))

    def reverse_read_tax_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir2(sample_name, singlem_package, tmpbase),
                            '{}_read_tax.tsv'.format(tmpbase))

    def jplace_file(self, sample_name, singlem_package, tmpbase):
        return os.path.join(self._base_dir(sample_name, singlem_package, tmpbase),
                            'placements.jplace')

class DiamondTaxonomicAssignmentResult:
    def __init__(self, best_hit_results, analysing_pairs):
        self._analysing_pairs = analysing_pairs
        self._singlem_package_taxonomy_hashes = {}
        self._package_to_sample_to_best_hits = {}
        for (singlem_package, sample_names, best_hits) in best_hit_results:
            pkg = singlem_package.base_directory()
            if pkg not in self._package_to_sample_to_best_hits:
                self._package_to_sample_to_best_hits[pkg] = {}
            if analysing_pairs:
                for (sample_name, bests0, bests1) in zip(sample_names, best_hits[0], best_hits[1]):
                    self._package_to_sample_to_best_hits[pkg][sample_name] = [bests0, bests1]
            else:
                for (sample_name, bests) in zip(sample_names, best_hits):
                    self._package_to_sample_to_best_hits[pkg][sample_name] = bests

    def get_best_hits(self, singlem_package, sample_name):
        '''Return the lca of the taxonomies of the equal best hits for each read
        in the sample/spkg.

        Read the taxhash for this singlem package to convert.

        From some old code: Convert best hit IDs to taxonomies. Previously this
        was cached, but it takes ~600MB of RAM for this hash across 83 packages,
        so for the sake of RAM saving we don't cache, and so each time a new
        sample is analysed it is read in again.
        '''
        logging.debug("Reading taxonomy hash for {}".format(singlem_package.base_directory()))
        tax_hash = singlem_package.taxonomy_hash()

        equal_best_hits = self.get_equal_best_hits(singlem_package, sample_name)
        if self._analysing_pairs:
            return [
                {k:self._lca_string([tax_hash[tax_id] for tax_id in v]) for k,v in equal_best_hits[0].items()},
                {k:self._lca_string([tax_hash[tax_id] for tax_id in v]) for k,v in equal_best_hits[1].items()}]
        else:
            return {k:self._lca_string([tax_hash[tax_id] for tax_id in v]) for k,v in equal_best_hits.items()}

    def _lca_string(self, taxon_list):
        taxon_list2 = TaxonomyUtils.lca_taxonomy_of_taxon_lists(taxon_list)
        if len(taxon_list2) == 0:
            return 'Root'
        else:
            return 'Root; '+taxon_list2

    def get_equal_best_hits(self, singlem_package, sample_name):
        '''Return each value as a DIAMOND ID.'''

        spkg_key = singlem_package.base_directory()
        if spkg_key in self._package_to_sample_to_best_hits and \
            sample_name in self._package_to_sample_to_best_hits[spkg_key]:

            return self._package_to_sample_to_best_hits[spkg_key][sample_name]
        else:
            # When no seqs are assigned taxonomy by diamond
            if self._analysing_pairs:
                return [{},{}]
            else:
                return {}

class DiamondExampleTaxonomicAssignmentResult:
    def __init__(self, best_hit_results, analysing_pairs):
        self._analysing_pairs = analysing_pairs
        self._singlem_package_taxonomy_hashes = {}
        self._package_to_sample_to_best_hits = {}
        for (singlem_package, sample_names, best_hits) in best_hit_results:
            pkg = singlem_package.base_directory()
            if pkg not in self._package_to_sample_to_best_hits:
                self._package_to_sample_to_best_hits[pkg] = {}
            if analysing_pairs:
                for (sample_name, bests0, bests1) in zip(sample_names, best_hits[0], best_hits[1]):
                    self._package_to_sample_to_best_hits[pkg][sample_name] = [bests0, bests1]
            else:
                for (sample_name, bests) in zip(sample_names, best_hits):
                    self._package_to_sample_to_best_hits[pkg][sample_name] = bests

    def get_best_hits(self, singlem_package, sample_name):
        spkg_key = singlem_package.base_directory()
        if spkg_key in self._package_to_sample_to_best_hits and \
            sample_name in self._package_to_sample_to_best_hits[spkg_key]:
            return self._package_to_sample_to_best_hits[spkg_key][sample_name]
        else:
            # When no seqs are assigned taxonomy by diamond
            if self._analysing_pairs:
                return [{},{}]
            else:
                return {}

    def get_equal_best_hits(self, singlem_package, sample_name):
        # equal best hits doesn't make sense when only 1 top hit is taken
        if self._analysing_pairs:
            return [{},{}]
        else:
            return {}

class QueryThenDiamondTaxonomicAssignmentResult:
    def __init__(self, query_assignment_result, diamond_assignment_result, analysing_pairs):
        self._query_assignment_result = query_assignment_result
        self._diamond_assignment_result = diamond_assignment_result
        self._analysing_pairs = analysing_pairs

    def get_best_hits(self, singlem_package, sample_name, truncate_diamond_hits_to_species_level=True):
        # Merge the dictionaries
        if self._analysing_pairs:
            query_best_hits = self._query_assignment_result.get_best_hits(singlem_package, sample_name)
            diamond_best_hits = self._diamond_assignment_result.get_best_hits(singlem_package, sample_name)
            if truncate_diamond_hits_to_species_level:
                diamond_best_hits = [
                    self._truncate_diamond_taxonomy(diamond_best_hits[0]),
                    self._truncate_diamond_taxonomy(diamond_best_hits[1])
                ]
            if query_best_hits == {}:
                return diamond_best_hits
            else:
                return [ {**query_best_hits[0], **diamond_best_hits[0]}, {**query_best_hits[1], **diamond_best_hits[1]} ]
        else:
            diamond_hash = self._diamond_assignment_result.get_best_hits(singlem_package, sample_name)
            if truncate_diamond_hits_to_species_level:
                diamond_hash = self._truncate_diamond_taxonomy(diamond_hash)
            return {**self._query_assignment_result.get_best_hits(singlem_package, sample_name),
                **diamond_hash}

    def _truncate_diamond_taxonomy(self, diamond_best_hits_input):
        diamond_best_hits = {}
        for (tax_id, taxonomy) in diamond_best_hits_input.items():
            levels = [s.strip() for s in taxonomy.split(';')]
            if len(levels) > 7:
                species = levels[7]
                if not species.startswith('s__'):
                    raise Exception("DIAMOND hit taxonomy's species level taxon does not start with 's__' as expected")
                new_taxonomy = ';'.join(levels[:7])
                logging.debug("Truncating diamond hit taxonomy {} to genus level: {}".format(taxonomy, new_taxonomy))
                diamond_best_hits[tax_id] = new_taxonomy
            else:
                diamond_best_hits[tax_id] = taxonomy
        return diamond_best_hits

    def get_equal_best_hits(self, singlem_package, sample_name):
        # Right now just return the query best hits
        query_equals = self._query_assignment_result.get_equal_best_hits(singlem_package, sample_name)
        diamond_equals = self._diamond_assignment_result.get_equal_best_hits(singlem_package, sample_name)

        if self._analysing_pairs:
            if query_equals == {}:
                query_equals = [{},{}]
            return [
                {**query_equals[0], **diamond_equals[0]},
                {**query_equals[1], **diamond_equals[1]}
            ]
        else:
            return {**query_equals, **diamond_equals}

    def get_taxonomy_assignment_methods(self, singlem_package, sample_name):
        query_best_hits = self._query_assignment_result.get_best_hits(singlem_package, sample_name)
        query_names = set()
        diamond_best_hits = self._diamond_assignment_result.get_best_hits(singlem_package, sample_name)
        diamond_names = set()

        if self._analysing_pairs:
            # In some situations the reverse read might be singlem_query while
            # the forward is diamond. It causes confusion because the same read
            # name has been assigned in 2 ways, which can cause issues
            # downstream (and it just wrong in the OTU table). So ensure that
            # each read name is only assigned once here. This must be kept
            # consistent with how assignments are processed elsewhere - i.e. if
            # both forward and reverse have a taxonomy assigned, then the
            # forward read's assignment is used.
            #
            # The issue can be tested by analysing the SRA read set SRR35421126
            # for instance. It when not fixed here, I think it will raise a
            # warning not an error
            seen_readnames = set()
            for name in query_best_hits[0]:
                seen_readnames.add(name)
                query_names.add(name)
            for name in diamond_best_hits[0]:
                seen_readnames.add(name)
                diamond_names.add(name)
            for name in query_best_hits[1]:
                if name not in seen_readnames:
                    query_names.add(name)
            for name in diamond_best_hits[1]:
                if name not in seen_readnames:
                    diamond_names.add(name)
        else:
            for name in query_best_hits:
                query_names.add(name)
            for name in diamond_best_hits:
                diamond_names.add(name)

        assignment_methods = MultiAnswerAssignmentMethodsStore()
        assignment_methods.add_assignment_method(DIAMOND_ASSIGNMENT_METHOD, diamond_names)
        assignment_methods.add_assignment_method(QUERY_BASED_ASSIGNMENT_METHOD, query_names)

        return assignment_methods

class MultiAnswerAssignmentMethodsStore:
    '''Store the assignment methods used to assign each read name'''
    def __init__(self):
        self._assignment_methods = []

    def add_assignment_method(self, method, read_names):
        self._assignment_methods.append((method, read_names))

    def get_assignment_method(self, read_name):
        founds = list([method for (method, read_names) in self._assignment_methods if read_name in read_names])
        if len(founds) != 1:
            # This happens occassionally when no taxonomy is assigned to a read
            # at all e.g. if pre-filter picks it up but the later single gene
            # DIAMOND doesn't.
            logging.warning("Unexpected lack (or >1 found) of assignment method for read name {}".format(read_name))
            return None
        return founds[0]

class SingleAnswerAssignmentMethodStore:
    def __init__(self, method):
        self._method = method

    def get_assignment_method(self, _read_name):
        return self._method
