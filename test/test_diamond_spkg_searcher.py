#!/usr/bin/env python3

import os
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)), '..')] + sys.path

from singlem.diamond_spkg_searcher import DiamondSpkgSearcher


class FakeDiamondProcess:
    def __init__(self, stdout_lines):
        self.stdout = stdout_lines
        self.stderr = []

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        return False

    def wait(self):
        return 0


class DiamondSpkgSearcherTests(unittest.TestCase):
    def test_malformed_diamond_output_suggests_validating_input_reads(self):
        with tempfile.TemporaryDirectory() as tempdir:
            searcher = DiamondSpkgSearcher(num_threads=1, working_directory=tempdir)
            malformed_line = 'ERR15372545.59634363 CTGCCTCAAGCTGCTACGGCGTGCTCCGCGTCGGAACTTT\n'

            with patch(
                'singlem.diamond_spkg_searcher.Popen',
                return_value=FakeDiamondProcess([malformed_line]),
            ):
                with self.assertRaisesRegex(
                    Exception,
                    'Unexpected line format.*validate the integrity and format of the input FASTQ/FASTA files',
                ):
                    searcher._prefilter(
                        diamond_database='prefilter.dmnd',
                        read_files=['reads.fastq.gz'],
                        is_reverse_reads=False,
                        performance_parameters='',
                        sample_names=['sample.fna'],
                        min_orf_length=72,
                        context_window=None,
                        repair_frameshifts=False,
                    )

    def _prefilter_on_one_hit(self, tempdir, line, repair_frameshifts, context_window=None):
        searcher = DiamondSpkgSearcher(num_threads=1, working_directory=tempdir)
        with patch(
            'singlem.diamond_spkg_searcher.Popen',
            return_value=FakeDiamondProcess([line]),
        ):
            return searcher._prefilter(
                diamond_database='prefilter.dmnd',
                read_files=['reads.fastq.gz'],
                is_reverse_reads=False,
                performance_parameters='',
                sample_names=['sample.fna'],
                min_orf_length=0,
                context_window=context_window,
                repair_frameshifts=repair_frameshifts,
            )

    def _run_prefilter_on_one_hit(self, tempdir, line, repair_frameshifts):
        results = self._prefilter_on_one_hit(tempdir, line, repair_frameshifts)
        with open(results[0].query_sequences_file) as f:
            return f.read()

    def test_frameshift_repair_inserts_ambiguous_base_for_a_deletion(self):
        # 30 nt query, aligned over its whole length, with a '/' frameshift
        # meaning a base is missing from the read: 2 matches (6 nt) then the
        # frameshift, then 7 matches over the remaining 21 nt (1-5 + 6..26).
        sequence = 'ATGAAACCCGGGTTTAAACCCGGGTTTAAA'
        line = 'read1\t{}\tgene~ref1\t1\t26\t2/-7\n'.format(sequence)
        with tempfile.TemporaryDirectory() as tempdir:
            results = self._prefilter_on_one_hit(tempdir, line, True)
            with open(results[0].query_sequences_file) as f:
                output = f.read()
            with open(results[0].full_query_sequences_file) as f:
                full = f.read()
        # Only the aligned region (nt 1-26) is written, with an 'N' inserted at
        # the frameshift, so it is one base longer than the region.
        repaired = output.split('\n')[1]
        self.assertEqual('ATGAAANCCCGGGTTTAAACCCGGGTT', repaired)
        self.assertEqual(27, len(repaired))
        self.assertEqual(0, len(repaired) % 3)
        # The repair is recorded against the whole read, which is what goes
        # into the archive OTU table, and the read is written there unrepaired.
        self.assertEqual(
            {'read1••gene': [[6, 'AN', 'A']]}, results[0].unaligned_sequence_variants)
        self.assertEqual('>read1\n{}\n'.format(sequence), full)

    def test_frameshift_repair_removes_extra_base_for_an_insertion(self):
        sequence = 'ATGAAACCCGGGTTTAAACCCGGGTTTAAA'
        line = 'read1\t{}\tgene~ref1\t1\t28\t2\\-7\n'.format(sequence)
        with tempfile.TemporaryDirectory() as tempdir:
            results = self._prefilter_on_one_hit(tempdir, line, True)
            with open(results[0].query_sequences_file) as f:
                output = f.read()
        # The extra base at the frameshift is dropped from the aligned region
        # (nt 1-28), leaving a whole number of codons.
        repaired = output.split('\n')[1]
        self.assertNotIn('N', repaired)
        self.assertEqual('ATGAAACCGGGTTTAAACCCGGGTTTA', repaired)
        self.assertEqual(27, len(repaired))
        self.assertEqual(0, len(repaired) % 3)
        # The removed base is recorded so that the read can be recreated.
        self.assertEqual(
            {'read1••gene': [[6, 'A', 'AC']]}, results[0].unaligned_sequence_variants)

    def test_frameshift_repair_inserts_ambiguous_base_for_a_deletion_on_reverse_strand(self):
        # Same deletion as test_frameshift_repair_inserts_ambiguous_base_for_a_deletion,
        # but qstart > qend (a reverse-strand hit), which walk_btop walks downwards.
        # On this strand the missing base sits one nucleotide further along in
        # forward coordinates than on the forward strand.
        sequence = 'ATGAAACCCGGGTTTAAACCCGGGTTTAAA'
        line = 'read1\t{}\tgene~ref1\t26\t1\t2/-7\n'.format(sequence)
        with tempfile.TemporaryDirectory() as tempdir:
            output = self._run_prefilter_on_one_hit(tempdir, line, True)
        repaired = output.split('\n')[1]
        self.assertEqual('ATGAAACCCGGGTTTAAACCNCGGGTT', repaired)
        self.assertEqual(27, len(repaired))
        self.assertEqual(0, len(repaired) % 3)

    def test_frameshift_repair_with_context_window_is_relative_to_the_window(self):
        # With a context window only the region around the hit (here nt 4-30) is
        # recorded, and cutting the read down to it is not itself a variant.
        sequence = 'GGGATGAAACCCGGGTTTAAACCCGGGTTTAAA'
        line = 'read1\t{}\tgene~ref1\t7\t29\t2/-6\n'.format(sequence)
        with tempfile.TemporaryDirectory() as tempdir:
            results = self._prefilter_on_one_hit(tempdir, line, True, context_window=3)
            with open(results[0].full_query_sequences_file) as f:
                full = f.read()
        name = 'read1:4-32,33••gene'
        self.assertEqual('>read1:4-32,33\n{}\n'.format(sequence[3:32]), full)
        # The read is missing a base after nt 12, i.e. nt 9 of the region.
        self.assertEqual({name: [[9, 'CN', 'C']]}, results[0].unaligned_sequence_variants)

    def test_no_frameshift_repair_when_not_requested(self):
        # Without --repair-frameshifts, DIAMOND is not asked for BTOP and the
        # sequence is written through unchanged.
        sequence = 'ATGAAACCCGGGTTTAAACCCGGGTTTAAA'
        line = 'read1\t{}\tgene~ref1\t1\t30\n'.format(sequence)
        with tempfile.TemporaryDirectory() as tempdir:
            output = self._run_prefilter_on_one_hit(tempdir, line, False)
        self.assertEqual(sequence, output.split('\n')[1])

    def test_frameshift_repair_leaves_sequence_alone_when_btop_has_no_frameshift(self):
        sequence = 'ATGAAACCCGGGTTTAAACCCGGGTTTAAA'
        line = 'read1\t{}\tgene~ref1\t1\t30\t10\n'.format(sequence)
        with tempfile.TemporaryDirectory() as tempdir:
            output = self._run_prefilter_on_one_hit(tempdir, line, True)
        self.assertEqual(sequence, output.split('\n')[1])

    def test_inconsistent_btop_does_not_change_the_sequence(self):
        # If the BTOP walk does not land on qend then the semantics assumed by
        # walk_btop do not hold, and the read must be left alone rather than
        # edited at a guessed position.
        sequence = 'ATGAAACCCGGGTTTAAACCCGGGTTTAAA'
        line = 'read1\t{}\tgene~ref1\t1\t30\t2/-99\n'.format(sequence)
        with tempfile.TemporaryDirectory() as tempdir:
            output = self._run_prefilter_on_one_hit(tempdir, line, True)
        self.assertEqual(sequence, output.split('\n')[1])

    def _max_concurrent_prefilters(self, num_threads):
        import threading
        import time
        lock = threading.Lock()
        state = {'running': 0, 'max': 0}

        def fake_prefilter(*args, **kwargs):
            with lock:
                state['running'] += 1
                state['max'] = max(state['max'], state['running'])
            time.sleep(0.2)
            with lock:
                state['running'] -= 1
            return []

        with tempfile.TemporaryDirectory() as tempdir:
            searcher = DiamondSpkgSearcher(num_threads=num_threads, working_directory=tempdir)
            with patch.object(searcher, '_prefilter', side_effect=fake_prefilter):
                (fwds, revs) = searcher.run_diamond(
                    [], ['sample_1.fq'], ['sample_2.fq'], '', 'db.dmnd', 72, None, False)
        self.assertEqual([], fwds)
        self.assertEqual([], revs)
        return state['max']

    def test_paired_prefilters_run_one_at_a_time_with_one_thread(self):
        self.assertEqual(1, self._max_concurrent_prefilters(1))

    def test_paired_prefilters_run_concurrently_with_several_threads(self):
        self.assertEqual(2, self._max_concurrent_prefilters(2))


if __name__ == '__main__':
    unittest.main()
