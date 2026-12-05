#!/usr/bin/env python3

#=======================================================================
# Authors: Ben Woodcroft
#
# Unit tests.
#
# Copyright
#
# This is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.	See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License.
# If not, see <http://www.gnu.org/licenses/>.
#=======================================================================

import unittest
import subprocess
import os.path
import tempfile
import extern
import sys
import json
import re

path_to_script = 'singlem'
path_to_data = os.path.join(os.path.dirname(os.path.realpath(__file__)),'data')

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')]+sys.path
from singlem.pipe_sequence_extractor import _align_proteins_to_hmm, split_prefilter_result_by_package, ExtractedReads, ExtractedReadSet
from singlem.diamond_spkg_searcher import DiamondSearchResult
from singlem.sequence_classes import UnalignedAlignedNucleotideSequence
from singlem.pipe import SearchPipe
from singlem.sequence_classes import SeqReader

class Tests(unittest.TestCase):
    headers = str.split('gene sample sequence num_hits coverage taxonomy')
    headers_with_extras = headers + str.split('read_names nucleotides_aligned taxonomy_by_known?')
    maxDiff = None
    two_packages = '%s %s' % (
        os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
        os.path.join(path_to_data, '4.12.22seqs.spkg'))

    def assertEqualOtuTable(self, expected_array, observed_string):
        observed_array = list([line.split("\t") for line in observed_string.split("\n")])
        if expected_array[-1] != ['']:
            expected_array.append([''])

        # make sure headers are OK
        self.assertEqual(expected_array[0], observed_array[0])

        # sort the rest of the table and compare that
        self.assertEqual(sorted(expected_array[1:]), sorted(observed_array[1:]))

    def test__align_proteins_to_hmm(self):
        with open(path_to_data +
                  '/4.12.22seqs.spkg/4.12.22seqs/singlem_package_creatorq4droc.fasta') as f:
            proteins = list(SeqReader().readfq(f))
        hmm = path_to_data+'/4.12.22seqs.spkg/4.12.22seqs/graftmgyqgXl_search.hmm'

        alignment = _align_proteins_to_hmm(proteins, hmm)
        self.assertEqual(22, len(alignment))
        a = alignment[0]
        self.assertEqual('2512564006', a.name)
        self.assertEqual(
            '-------MAKKVAGTMKLQVAAGKANPSPPVGPALGQRGINIMEFCKAFNAKTaDLEP-----GAPCPTVITYYQDKSFSMEIKTPPASYFLKKAAKV-----K--------SGSKTPSRDTVG---------TVTTKQVREIAEAKMKDLNANDIEGAMKIILGSARSMGIEVK---------',
            a.seq)
        a2 = alignment[21]
        self.assertEqual('2519103189', a2.name)
        self.assertEqual(
            '-------VAKKVDSVVKLQIPAGKANPAPPVGPALGQAGINIMGFCKEFNAQT-QDQA-----GMIIPVEITVYEDRSFTFITKTPPAAVLLKKAAGI-----E--------TASGEPNRNKVA---------TLNRDKVKEIAELKMPDLNAADVEAAMRMVEGTARSMGIVIED--------',
            a2.seq)

    def test_split_prefilter_result_by_package(self):
        with tempfile.TemporaryDirectory() as d:
            fasta = os.path.join(d, 'sample.fna')
            with open(fasta, 'w') as f:
                f.write('>r1••p0\nAAAA\n>r2••p1\nCCCC\n>r3••p0\nGGGG\n>r4••px\nTTTT\n>r5••shared\nACGT\n')
            result = DiamondSearchResult(
                fasta, fasta + '.full_qseqs',
                {'r1••p0': 'a', 'r2••p1': 'b', 'r3••p0': 'c', 'r4••px': 'unknown', 'r5••shared': 'shared'},
                {'r1••p0': 10, 'r2••p1': 11, 'r3••p0': 12, 'r4••px': 13, 'r5••shared': 14},
                {'r3••p0': ['variant']})
            split = split_prefilter_result_by_package(
                result, {'a': [0], 'c': [0], 'b': [1], 'shared': [0, 2]}, 3)
            self.assertEqual(3, len(split))
            self.assertEqual([('r1••p0', 'AAAA'), ('r3••p0', 'GGGG'), ('r5••shared', 'ACGT')], split[0].sequences)
            self.assertEqual({'r1••p0': 10, 'r3••p0': 12, 'r5••shared': 14}, split[0].query_sequence_lengths)
            self.assertEqual({'r3••p0': ['variant']}, split[0].unaligned_sequence_variants)
            self.assertEqual([('r2••p1', 'CCCC')], split[1].sequences)
            self.assertEqual({}, split[1].unaligned_sequence_variants)
            self.assertEqual([('r5••shared', 'ACGT')], split[2].sequences)

    def test_split_prefilter_result_by_package_no_hits(self):
        result = DiamondSearchResult('/nonexistent.fna', '/nonexistent.fna.full_qseqs', {}, {})
        split = split_prefilter_result_by_package(result, {'a': [0]}, 2)
        self.assertEqual([[], []], [s.sequences for s in split])

    def test_read_full_query_sequences(self):
        def window(name):
            return UnalignedAlignedNucleotideSequence(name, name, 'AAA', 'AAA', 3)
        with tempfile.TemporaryDirectory() as d:
            fwd = os.path.join(d, 'fwd.full_qseqs')
            rev = os.path.join(d, 'rev.full_qseqs')
            with open(fwd, 'w') as f:
                f.write('>r1\nAAAAAA\n>r2\nCCCCCC\n>r3\nGGGGGG\n')
            with open(rev, 'w') as f:
                f.write('>r1\nTTTTTT\n>r4\nACACAC\n')
            reads = ExtractedReads(True)
            reads.add((
                ExtractedReadSet('s', 'pkg1', [], [], [window('r1••x'), window('r3••x')]),
                ExtractedReadSet('s', 'pkg1', [], [], [window('r4••x')])))
            reads.add((
                ExtractedReadSet('s', 'pkg2', [], [], [window('r3••y')]),
                ExtractedReadSet('s', 'pkg2', [], [], [])))
            (forward, reverse) = SearchPipe._read_full_query_sequences(
                reads, True, {'s': fwd}, {'s': rev})
            self.assertEqual({'s': {'r1': 'AAAAAA', 'r3': 'GGGGGG'}}, forward)
            self.assertEqual({'s': {'r4': 'ACACAC'}}, reverse)

if __name__ == "__main__":
    unittest.main()
