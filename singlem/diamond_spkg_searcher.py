import os
import logging
import itertools
import sys
import threading
import time
import extern

from concurrent.futures import ThreadPoolExecutor
from subprocess import Popen, PIPE

from .utils import FastaNameToSampleName
from .frameshift_repair import walk_btop, repair_frameshifts as repair_frameshifts_in_sequence, \
    repair_frameshifts_with_variants

class DiamondSpkgSearcher:
    def __init__(self, num_threads, working_directory):
        self._num_threads = num_threads
        self._working_directory = working_directory

    def run_diamond(self, hmms, forward_read_files, reverse_read_files, performance_parameters, diamond_db, min_orf_length, context_window, repair_frameshifts):
        '''Run a single DIAMOND run for each of the forward_read_files against a 
        combined database of all sequences from the singlem package set given.

        diamond_db: None or str
            path to provide to DIAMOND for its DB (or None to create on the fly)

        Returns
        -------
        (fwds, revs) where fwds is a list of DiamondSearchResult objects, and revs is
        the same, or None if reverse read input is None
        '''
        for pkg in hmms:
            if not pkg.is_protein_package():
                raise Exception(
                    "DIAMOND prefilter cannot be used with nucleotide SingleM packages")
        
        if diamond_db is None:
            dmnd = hmms.get_dmnd()
        else:
            dmnd = diamond_db

        # Calculate sample names here so they can be used in the reverse read
        # processing too. If this does not happen, getting the full length
        # sequences is hard later on because the reverse read basename is not
        # necessarily the sample as the forward read one.
        sample_names = [
            FastaNameToSampleName.fasta_to_name(file) + '.fna'
            for file in forward_read_files
        ]

        if reverse_read_files is None or self._num_threads == 1:
            # With one thread, run the searches one after the other, so that
            # only one CPU is used.
            fwds = self._prefilter(dmnd, forward_read_files, False, performance_parameters, sample_names, min_orf_length, context_window, repair_frameshifts)
            revs = None
            if reverse_read_files is not None:
                revs = self._prefilter(dmnd, reverse_read_files, True, performance_parameters, sample_names, min_orf_length, context_window, repair_frameshifts)
            return (fwds, revs)

        # Search the forward and reverse reads at the same time. A single
        # DIAMOND blastx against the (small) prefilter database leaves many of
        # its threads idle much of the time, so running two at once finishes
        # sooner than running them one after the other.
        with ThreadPoolExecutor(max_workers=2) as executor:
            forward_future = executor.submit(
                self._prefilter, dmnd, forward_read_files, False, performance_parameters, sample_names,
                min_orf_length, context_window, repair_frameshifts)
            reverse_future = executor.submit(
                self._prefilter, dmnd, reverse_read_files, True, performance_parameters, sample_names,
                min_orf_length, context_window, repair_frameshifts, show_animation=False)
            fwds = forward_future.result()
            revs = reverse_future.result()

        return (fwds, revs)

    def _animation_thread(self, filename, stop_event):
        '''Thread that displays a spinner animation while DIAMOND is running'''
        # Don't attempt to display animation if not running in a terminal,
        # otherwise log files get filled with escape characters and it looks
        # bad.
        if not sys.stderr.isatty(): 
            return
        spinner = itertools.cycle(['|', '/', '-', '\\'])
        while not stop_event.is_set():
            sys.stderr.write(f"\rFiltering {filename} {next(spinner)}")
            sys.stderr.flush()
            time.sleep(0.1)

    def _prefilter(self, diamond_database, read_files, is_reverse_reads, performance_parameters, sample_names, min_orf_length, context_window, repair_frameshifts, show_animation=True):
        '''Find all reads that match the DIAMOND database in the
        singlem_package database.
        Parameters
        ----------
        diamond_database: dmnd
            DIAMOND database from the SingleM packages to search reads with
        read_files: list of str
            paths to the sequences to be searched
        reverse: boolean
            check if using reverse reads
        repair_frameshifts: boolean
            use the frameshifts DIAMOND reports in its BTOP string to restore the
            reading frame of each hit region (see frameshift_repair).
        Returns
        -------
        Array of DiamondSearchResult objects, one for each read file
        '''
        diamond_results = []

        if is_reverse_reads:
            prefilter_dir = os.path.join(self._working_directory, 'prefilter_reverse')
        else:
            prefilter_dir = os.path.join(self._working_directory, 'prefilter_forward')
        os.mkdir(prefilter_dir)

        for (file, sample_name) in zip(read_files, sample_names):
            fasta_path = os.path.join(prefilter_dir, sample_name)
            
            # TODO: Why is this w+ needed? I suppose it does no harm though so
            # leaving it for the moment.
            f = open(fasta_path, 'w+') # create tempfile in working directory
            f.close()
            previous_sample_name = os.path.basename(fasta_path)
            full_qseq_fasta_path = fasta_path + '.full_qseqs'
            full_qseq_f = open(full_qseq_fasta_path, 'w')
            full_qseq_f.close()

            # DIAMOND command now with range culling, etc
            #
            # Note these parameters should align with those used in the taxonomy
            # search step later on in pipe, otherwise some reads that pass the
            # prefilter will not be assigned any taxonomy.
            # BTOP is only requested when frameshift repair is on, since it makes
            # DIAMOND's output larger for no benefit otherwise.
            outfmt = ["6", "qseqid", "full_qseq", "sseqid", "qstart", "qend"]
            if repair_frameshifts:
                outfmt.append("btop")
            cmd = [
                "diamond", "blastx",
                "--outfmt", *outfmt,
                "--max-target-seqs", "1",
                "--evalue", "0.01",
                "--frameshift", "15",
                "--range-culling",
                "--range-cover", "1",
                "--threads", str(self._num_threads),
                "--query", file,
                "--db", diamond_database
            ]

            cmd.extend(performance_parameters.split())
            logging.debug(' '.join(cmd))

            logging.info(f"Filtering {os.path.basename(file)}")

            best_hits = {}
            query_sequence_lengths = {}
            num_frameshifts_repaired = 0
            num_reads_with_frameshifts = 0
            unaligned_sequence_variants = {}
            do_logging = not show_animation or not sys.stderr.isatty() or logging.getLogger().level != logging.INFO
            if not do_logging:
                # Start animation thread
                stop_animation = threading.Event()
                animation_thread = threading.Thread(
                    target=self._animation_thread,
                    args=(os.path.basename(file), stop_animation),
                    daemon=True
                )
                animation_thread.start()
            # using Popen to stream the output. stderr must NOT be a pipe.
            # DIAMOND logs its progress to stderr when results go to stdout;
            # proc.stderr is only drained after the stdout loop below, so once
            # the 64 KB pipe buffer fills DIAMOND blocks in write(), stops
            # emitting stdout, and the loop deadlocks forever. Bites every >=30
            # Gbp metagenome. 
            #
            # We can use fasta_path plus '.diamond_stderr' as a temporary file
            # to capture DIAMOND's stderr output, because it is already within a
            # tempdir.
            diamond_stderr_path = fasta_path + '.diamond_stderr'
            diamond_stderr_f = open(diamond_stderr_path, 'w+')
            with diamond_stderr_f, Popen(
                    cmd, stdout=PIPE, stderr=diamond_stderr_f, text=True) as proc:
                seen_full_qseqs = set()
                with open(fasta_path, 'a') as fasta_file, open(full_qseq_fasta_path, 'a') as full_qseq_f:
                    for line in proc.stdout:
                        try:
                            fields = line.strip().split('\t')
                            if repair_frameshifts:
                                qseqid, full_qseq, sseqid, qstart, qend, btop = fields
                            else:
                                qseqid, full_qseq, sseqid, qstart, qend = fields
                                btop = None
                        except ValueError:
                            raise Exception(
                                f"Unexpected line format for DIAMOND output line '{line.strip()}'. "
                                "DIAMOND can emit malformed rows when input read files are corrupted; "
                                "please validate the integrity and format of the input FASTQ/FASTA files."
                            )

                        # Find the frameshifts before qstart/qend are swapped and
                        # padded below, since walk_btop needs them as DIAMOND
                        # reported them (qstart > qend means the reverse strand).
                        if btop is None:
                            frameshifts = []
                        else:
                            frameshifts = walk_btop(int(qstart), int(qend), btop) or []

                        # qstart can be > qend if the sequences is reverse complemented.
                        qstart_int = int(qstart)
                        qend_int =  int(qend)
                        if qstart_int > qend_int:
                            qstart_int, qend_int = qend_int, qstart_int
                        
                        # To ensure that that the ORF finder later on finds something >=72bp, extend the range
                        # either side if possible (or use the specified context window).
                        if context_window is not None:
                            extra_bp = context_window
                        else:
                            extra_bp = min_orf_length
                        qstart_int = max(1, qstart_int - extra_bp)
                        qend_int = min(len(full_qseq), qend_int + extra_bp)
                        if context_window is not None:
                            # If we have a context window, we may have multiple hits
                            # per read (this is somewhat of a hack, to deal with the
                            # fact that we need to have the context start and stop
                            # embedded in the read name in order to retrieve it
                            # later).
                            qseqid = qseqid + ':' + str(qstart_int) + '-' + str(qend_int) + ','+ str(len(full_qseq))

                        logging.debug(f"DIAMOND hit: {qseqid} {sseqid} {qstart} {qend} => {qstart_int} {qend_int}")
                                                    
                        # creating new read index to account for multiple hits
                        # by concating the read_name with the marker_gene_name,
                        # we can ensure only 1 gene copy per read (except when
                        # context_window is used)
                        unique_qseqid = qseqid + '••' + sseqid.split('~')[0]

                        # extra check to make sure we're not overwriting a better hit
                        if unique_qseqid in best_hits:
                            continue

                        # store the best hit and sequence length for each query sequence to feed into the next steps
                        best_hits[unique_qseqid] = sseqid
                        query_sequence_lengths[unique_qseqid] = len(full_qseq)
                        
                        # Only write the part of the query sequence that aligned
                        # to the prefilter database to the fasta file.
                        truncated_qseq = full_qseq[int(qstart_int)-1:int(qend_int)]

                        # The read as it is to be recorded in the archive OTU
                        # table. With a context window that is only the region
                        # around the hit, and cutting it down to that is not
                        # recorded as a modification of the read.
                        if context_window is not None:
                            recorded_qseq = truncated_qseq
                        else:
                            recorded_qseq = full_qseq

                        # Restore the reading frame of the region that is about to
                        # be translated and aligned to the HMM. Only frameshifts
                        # inside the region matter, and they are re-based onto it.
                        if len(frameshifts) > 0:
                            region_start = int(qstart_int) - 1
                            region_end = int(qend_int)
                            frameshifts_here = [
                                (position - region_start, kind)
                                for (position, kind) in frameshifts
                                if region_start <= position < region_end]
                            if len(frameshifts_here) > 0:
                                truncated_qseq = repair_frameshifts_in_sequence(
                                    truncated_qseq, frameshifts_here)
                                num_frameshifts_repaired += len(frameshifts_here)
                                num_reads_with_frameshifts += 1
                                # The same repairs, but of the read as recorded,
                                # described so that the archive OTU table can
                                # hold the repaired read and still allow the
                                # original to be recreated. This also lets
                                # resolve_ambiguous_windows() tell an 'N' that
                                # repair inserted apart from one that was already
                                # in the raw read.
                                recorded_offset = region_start if context_window is not None else 0
                                (_, variants) = repair_frameshifts_with_variants(
                                    recorded_qseq,
                                    [(position - recorded_offset, kind)
                                     for (position, kind) in frameshifts
                                     if region_start <= position < region_end])
                                if len(variants) > 0:
                                    unaligned_sequence_variants[unique_qseqid] = variants

                        fasta_file.write(f'>{unique_qseqid}\n{truncated_qseq}\n')

                        # Write the full read sequence to the fasta file as well
                        # so it can be included in the archive OTU table later
                        # on. Write without the unique_qseqid modification, to save space.
                        # This is the read before repair, since a read with
                        # hits to several markers can be repaired differently
                        # for each; pipe applies each hit's repairs to it.
                        if qseqid not in seen_full_qseqs:
                            full_qseq_f.write(f'>{qseqid}\n{recorded_qseq}\n')
                            seen_full_qseqs.add(qseqid)

                # Stop animation and clear the line
                if not do_logging:
                    stop_animation.set()
                    animation_thread.join(timeout=1)
                    sys.stderr.write('\r' + ' ' * 80 + '\r')
                    sys.stderr.flush()
                
                # check for non-zero return code
                return_code = proc.wait()
                if return_code != 0:
                    diamond_stderr_f.flush()
                    diamond_stderr_f.seek(0)
                    stderr_output = diamond_stderr_f.read()
                    logging.error(f"DIAMOND stderr: {stderr_output}")
                    # We use extern ExternCalledProcessError here because it is what the rest of the code is designed to catch, but we have to construct it ourselves here because we're using Popen directly.
                    raise extern.ExternCalledProcessError(proc, cmd)

            if repair_frameshifts:
                logging.info(
                    f"Repaired {num_frameshifts_repaired} frameshift(s) in "
                    f"{num_reads_with_frameshifts} hit(s) for {os.path.basename(file)}")

            diamond_results.append(DiamondSearchResult(
                fasta_path, full_qseq_fasta_path, best_hits, query_sequence_lengths,
                unaligned_sequence_variants))
            logging.info(f"Found {len(best_hits)} hits for {os.path.basename(file)}")

        return diamond_results

class DiamondSearchResult:
    def __init__(self, query_sequence_file, full_query_sequences_file, best_hits, query_sequence_lengths,
                 unaligned_sequence_variants=None):
        self.query_sequences_file = query_sequence_file
        self.full_query_sequences_file = full_query_sequences_file
        self.best_hits = best_hits
        self.query_sequence_lengths = query_sequence_lengths
        # unique_qseqid (see _prefilter) of each hit whose frameshifts were
        # repaired, to the repairs as VCF-style variants (see
        # frameshift_repair.repair_frameshifts_with_variants) relative to the
        # read as written to full_query_sequences_file.
        self.unaligned_sequence_variants = unaligned_sequence_variants if unaligned_sequence_variants is not None else {}

    def sample_name(self):
        return FastaNameToSampleName().fasta_to_name(self.query_sequences_file)
