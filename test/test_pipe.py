#!/usr/bin/env python3

#=======================================================================
# Authors: Ben Woodcroft, Tim Lamberton.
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

import csv
import unittest
import os.path
import tempfile
import shutil
import gzip
import subprocess
import extern
import sys
import json
import re
from io import StringIO
from types import SimpleNamespace

path_to_script = 'singlem'
path_to_data = os.path.join(os.path.dirname(os.path.realpath(__file__)),'data')

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')]+sys.path
from singlem.pipe import SearchPipe
from singlem.sequence_classes import SeqReader
from singlem.archive_otu_table import ArchiveOtuTable

TEST_ANNOY = False

class Tests(unittest.TestCase):
    headers = str.split('gene sample sequence num_hits coverage taxonomy')
    headers_with_extras = headers + str.split('read_names nucleotides_aligned taxonomy_by_known? read_unaligned_sequences equal_best_hit_taxonomies taxonomy_assignment_method read_unaligned_sequence_variants')
    maxDiff = None
    two_packages = '%s %s' % (
        os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
        os.path.join(path_to_data, '4.12.22seqs.spkg'))

    @staticmethod
    def _compress_to_zstd(src_path, dst_path):
        subprocess.check_call(['zstd', '-q', '-f', src_path, '-o', dst_path])

    def assertEqualOtuTable(self, expected_array_or_string, observed_string, no_assign_taxonomy=False):
        observed_array = list([line.split("\t") for line in observed_string.split("\n")])

        r = re.compile(r'  +')
        if isinstance(expected_array_or_string, str):
            expected_array = list(expected_array_or_string.split("\n"))
            expected_array = [r.sub("\t", line) for line in expected_array]
            expected_array = [line.split("\t") for line in expected_array]
            if no_assign_taxonomy:
                expected_array2 = [expected_array[0]]
                for line in expected_array[1:]:
                    expected_array2.append(line+[''])
                expected_array = expected_array2
        else:
            expected_array = expected_array_or_string

        if expected_array[-1] != ['']:
            expected_array.append([''])

        # make sure headers are OK
        self.assertEqual(expected_array[0], observed_array[0])

        # sort the rest of the table and compare that
        self.assertEqual(sorted(expected_array[1:]), sorted(observed_array[1:]))
    
    def test_fast_protein_package(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --no-diamond-prefilter --no-repair-frameshifts --assignment-method diamond --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_fast_protein_package_prefilter(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --assignment-method diamond --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            result = subprocess.run(cmd, shell=True, check=True, text=True, capture_output=True)
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                result.stdout.replace(os.path.basename(n.name).replace('.fa',''),''))
            self.assertIn("DIAMOND version:", result.stderr)

    def test_zstd_forward_input(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.TemporaryDirectory() as td:
            plain = os.path.join(td, 'input.fasta')
            with open(plain, 'w') as f:
                f.write(inseqs)
            zstd_path = plain + '.zst'
            self._compress_to_zstd(plain, zstd_path)

            cmd = "timeout 20s %s pipe --sequences %s --assignment-method diamond --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, zstd_path, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace('input',''))


    def test_compressed_fastq_input_from_small_fasta(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs	small	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	2	4.88	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        with tempfile.TemporaryDirectory() as td:
            fastq_gz_path = os.path.join(td, 'small.fastq.gz')
            with open(os.path.join(path_to_data, '1_pipe/small.fa')) as fasta, \
                    gzip.open(fastq_gz_path, 'wt') as fastq:
                for name, seq, _ in SeqReader().readfq(fasta):
                    fastq.write("@{}\n{}\n+\n{}\n".format(name, seq, "I" * len(seq)))

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --assignment-method diamond --singlem-packages %s" % (
                path_to_script, fastq_gz_path, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd))


    def test_fast_protein_package_diamond_package_assignment(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --assignment-method diamond --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


    def test_fast_protein_package_diamond_package_assignment_multithreaded(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            # By specifying --threads 2 multiprocessing is used in package assignment, even if there is only 1 package
            cmd = "%s pipe --threads 2 --sequences %s --assignment-method diamond --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


    def test_fast_protein_package_diamond_package_assignment_paired_both_hit(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs)
                n2.flush()

                cmd = "%s pipe --forward %s --reverse %s --assignment-method diamond --otu-table /dev/stdout --singlem-packages %s" % (
                    path_to_script, n.name, n2.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_fast_protein_package_diamond_package_assignment_paired_one_hits(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write('''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA''')
                n2.flush()

                cmd = "%s pipe --assignment-method diamond --forward %s --reverse %s --otu-table /dev/stdout --singlem-packages %s" % (
                    path_to_script, n.name, n2.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))             

    def test_zstd_forward_reverse_input(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.TemporaryDirectory() as td:
            plain1 = os.path.join(td, 'sample1.fasta')
            plain2 = os.path.join(td, 'sample2.fasta')
            with open(plain1, 'w') as f:
                f.write(inseqs)
            with open(plain2, 'w') as f:
                f.write(inseqs)
            zstd1 = plain1 + '.zst'
            zstd2 = plain2 + '.zst'
            self._compress_to_zstd(plain1, zstd1)
            self._compress_to_zstd(plain2, zstd2)

            cmd = "timeout 20s %s pipe --assignment-method diamond --forward %s --reverse %s --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, zstd1, zstd2, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace('sample1','').replace('sample2',''))

    def test_fast_protein_package_prefilter(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --assignment-method diamond --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


    def test_fast_protein_package_prefilter_with_diamond_assignment(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s --assignment-method diamond" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_fast_protein_package_prefilter_with_diamond_assignment_metapackage(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --metapackage %s --assignment-method diamond" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg.smpkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


    def test_fast_protein_package_prefilter_with_diamond_assignment_metapackage_condensed_outputs(self):
        expected = \
            "sample\tcoverage\ttaxonomy\n" + \
            'SAMPLE_ID	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]\n'
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --metapackage %s --assignment-method diamond --taxonomic-profile /dev/stdout --taxonomic-profile-krona /tmp/blah.html --no-weebill" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg.smpkg'))
            self.assertEqual(
                expected, extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),'SAMPLE_ID'))

    def test_fast_protein_package_prefilter_with_diamond_assignment_2_samples(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='sample1.fa') as n:
            n.write(inseqs)
            n.flush()

            with tempfile.NamedTemporaryFile(mode='w',suffix='sample2.fa') as n2:
                n2.write(inseqs)
                n2.flush()

                cmd = "%s pipe --sequences %s %s --otu-table /dev/stdout --singlem-packages %s --assignment-method diamond" % (
                    path_to_script, n.name, n2.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),'').replace(os.path.basename(n2.name).replace('.fa',''),''))

    def test_fast_protein_package_prefilter_with_diamond_assignment_paired(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --forward %s --reverse %s --otu-table /dev/stdout --singlem-packages %s --assignment-method diamond" % (
                path_to_script, n.name, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


    def test_fast_protein_package_prefilter_with_diamond_example_assignment(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	2524614704',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --forward %s --reverse %s --otu-table /dev/stdout --singlem-packages %s --assignment-method diamond_example" % (
                path_to_script, n.name, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))
    
    def test_minimal(self):
        expected = [
            self.headers,
            ['S1.5.ribosomal_protein_L11_rplK','minimal','CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG','4','9.76','Root; d__Bacteria; p__Firmicutes']]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        cmd = "%s pipe --sequences %s/1_pipe/minimal.fa --assignment-method diamond --otu-table /dev/stdout --threads 4 --metapackage %s/S1.5.ribosomal_protein_L11_rplK.gpkg.spkg.smpkg" % (path_to_script, path_to_data, path_to_data)
        
        self.assertEqual(exp, sorted(extern.run(cmd).split("\n")))
        
    def test_minimal_no_prefilter(self):
        expected = [
            self.headers,
            ['S1.5.ribosomal_protein_L11_rplK','minimal','CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG','4','9.76','Root; d__Bacteria; p__Firmicutes']]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        cmd = "%s pipe --sequences %s/1_pipe/minimal.fa --assignment-method diamond --otu-table /dev/stdout --threads 4 --metapackage %s/S1.5.ribosomal_protein_L11_rplK.gpkg.spkg.smpkg --no-diamond-prefilter --no-repair-frameshifts" % (
            path_to_script,
            path_to_data,
            path_to_data)
        self.assertEqual(exp, sorted(extern.run(cmd).split("\n")))

    def test_insert(self):
        expected = [self.headers,['S1.5.ribosomal_protein_L11_rplK','insert','CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG','2','4.95','Root; d__Bacteria; p__Firmicutes']]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        cmd = "%s pipe --sequences %s/1_pipe/insert.fna --assignment-method diamond --no-diamond-prefilter --no-repair-frameshifts --otu-table /dev/stdout --threads 4 --metapackage %s/S1.5.ribosomal_protein_L11_rplK.gpkg.spkg.smpkg" % (
            path_to_script,
            path_to_data,
            path_to_data)
        self.assertEqual(exp, sorted(extern.run(cmd).split("\n")))
    
    def test_insert_prefilter(self):
        expected = [self.headers,['S1.5.ribosomal_protein_L11_rplK','insert','CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG','2','4.95','Root; d__Bacteria; p__Firmicutes']]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        cmd = "%s pipe --sequences %s/1_pipe/insert.fna --assignment-method diamond --otu-table /dev/stdout --threads 4 --metapackage %s/S1.5.ribosomal_protein_L11_rplK.gpkg.spkg.smpkg" % (
            path_to_script,
            path_to_data,
            path_to_data)
        self.assertEqual(exp, sorted(extern.run(cmd).split("\n")))

    def test_print_insert(self):
        expected = [self.headers,['S1.5.ribosomal_protein_L11_rplK','insert','CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG','1','2.44','Root; d__Bacteria; p__Firmicutes'],
                    ['S1.5.ribosomal_protein_L11_rplK','insert','CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTtttCAAGCAGGTGTG','1','2.51','Root; d__Bacteria; p__Firmicutes']]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        cmd = "%s pipe --debug --sequences %s/1_pipe/insert.fna --otu-table /dev/stdout --assignment-method diamond --threads 4 --include-inserts --metapackage %s/S1.5.ribosomal_protein_L11_rplK.gpkg.spkg.smpkg" % (
            path_to_script,
            path_to_data,
            path_to_data)
        self.assertEqual(exp, sorted(extern.run(cmd).split("\n")))

    @unittest.skip("not really supported any more")
    def test_known_tax_table(self):
        expected = [
            self.headers,
            ['4.12.22seqs','small',
             'CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG',
             '4','9.76','Root; d__Bacteria; p__Firmicutes; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Gracilibacillus; s__Gracilibacillus_lacisalsi'],
            ['4.11.22seqs','small',
             'TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA',
             '2','4.88','Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        cmd = "%s pipe --quiet --sequences %s/1_pipe/small.fa --no-diamond-prefilter --no-repair-frameshifts --otu-table /dev/stdout --assignment-method diamond --threads 4 --singlem-packages %s" % (
            path_to_script,
            path_to_data,
            self.two_packages)
        self.assertEqual(exp, sorted(extern.run(cmd).split("\n")))

        expected = [self.headers,
                    ['4.12.22seqs','small',
                     'CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG',
                     '4','9.76','some1'],
                    ['4.11.22seqs','small',
                     'TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA',
                     '2','4.88','Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        with tempfile.NamedTemporaryFile(mode='w',prefix='singlem_test_known') as t:
            t.write('\n'.join(["\t".join(x) for x in expected[:2]]))
            t.flush()

            cmd = "%s --quiet pipe --sequences %s/1_pipe/small.fa --no-diamond-prefilter --no-repair-frameshifts --otu-table /dev/stdout --threads 4 --known_otu_tables %s --singlem-packages %s"\
                 % (path_to_script,
                    path_to_data,
                    t.name,
                    self.two_packages)
            self.assertEqual(exp, sorted(extern.run(cmd).split("\n")))

    def test_diamond_assign_taxonomy(self):
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fasta') as f:
            query = "\n".join(['>HWI-ST1243:156:D1K83ACXX:7:1109:18214:9910 1:N:0:TCCTGAGCCTAAGCCT',
                'GTTAAATTACAAATTCCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTGAACATCATGGGATTCTGTAAAGAGT',''])
            f.write(query)
            f.flush()

            cmd = "%s pipe --debug --sequences %s --otu-table /dev/stdout --assignment_method diamond --threads 4 --metapackage %s/S1.5.ribosomal_protein_L11_rplK.gpkg.spkg.smpkg" % (
                path_to_script,
                f.name,
                path_to_data)

            expected = [self.headers,['S1.5.ribosomal_protein_L11_rplK',os.path.basename(f.name)[:-6],'CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG','1','2.44','Root; d__Bacteria; p__Firmicutes; c__Bacilli_A; o__Thermoactinomycetales; f__Thermoactinomycetaceae']]
            expected = ["\t".join(x) for x in expected]+['']
            observed = extern.run(cmd).split("\n")
            r = re.compile('; c__.*') # Do not test beyond phylum level because updated diamond version change slightly.
            self.assertEqual([r.sub('',e) for e in expected], [r.sub('',e) for e in observed])

    def test_diamond_example_assign_taxonomy(self):
        expected = [self.headers,['S1.5.ribosomal_protein_L11_rplK','minimal','CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG','4','9.76','2513237297']
                    ]
        exp = sorted(["\t".join(x) for x in expected]+[''])

        cmd = "%s pipe --debug --sequences %s/1_pipe/minimal.fa --otu-table /dev/stdout --threads 4 --assignment_method diamond_example --metapackage %s/S1.5.ribosomal_protein_L11_rplK.gpkg.spkg.smpkg" % (
            path_to_script,
            path_to_data,
            path_to_data)
        observed = sorted(extern.run(cmd).split("\n"))
        r = re.compile('\t.*?$') # Do not test the exact genome number because updated diamond version change this slightly.
        self.assertEqual([r.sub('',e) for e in exp], [r.sub('',e) for e in observed])

    def test_one_read_two_orfs_two_diamond_hits(self):
        # what a pain the real world is
        seq = '''>HWI-ST1240:128:C1DG3ACXX:7:2204:6599:65352 1:N:0:GTAGAGGATAGATCGC
ACCCACAGCTCGGGGTTGCCCTTGCCCGACCCCATGCGTGTCTCGGCGGGCTTCTGGTGACGGGCTTGTCCGGGAAGACGCGGATCCAGACCTTGCCTCCGCGCTTGACGTGCCGGGTCATCGCGATACGGGCCGCCTCGATCTGACGTGC
'''
        # As long reads the indel is repaired with an N, as short reads it is not.
        for (input_flag, window) in [
                ('--long-reads', 'CGCGTCTTCCCGGACAAGCCCGTCACCNAGAAGCCCGCCGAGACACGCATGGGGTCGGGC'),
                ('--sequences', 'CGCGTCTTCCCGGACAAGCCCGTCACCAGAAGCCCGCCGAGACACGCATGGGGTCGGGCA')]:
            expected = [
                self.headers,
                ['S1.7.ribosomal_protein_L16_L10E_rplP\t\t{}\t1\t1.64\tGCA_000949295.1'.format(window)]]
            exp = sorted(["\t".join(x) for x in expected]+[''])
            with tempfile.NamedTemporaryFile(mode='w',prefix='singlem_test',suffix='.fa') as t:
                t.write(seq)
                t.flush()
                cmd = "%s pipe --quiet %s %s --otu-table /dev/stdout --threads 4 --assignment_method diamond_example --singlem-packages %s/S1.7.ribosomal_protein_L16_L10E_rplP.gpkg.spkg" % (
                    path_to_script,
                    input_flag,
                    t.name,
                    path_to_data)
                self.assertEqual(exp,
                                 sorted(extern.run(cmd).
                                        replace(
                                            os.path.basename(t.name).replace('.fa',''),
                                            '').
                                        split("\n")))

    @unittest.skip(reason="fails now due to pplacer/jplace versioning issues I think")
    def test_jplace_output(self):
        expected_jpace = {'fields': ['classification',
                                     'distal_length',
                                     'edge_num',
                                     'like_weight_ratio',
                                     'likelihood',
                                     'pendant_length'],
                          'metadata': 'the_metadata',
                          'placements':
                          [{
                              'nm': [['CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG',
                                      2]],
                              'p': [
                                  [
                                      "o__Bacillales",
                                      0.0874346630859,
                                      13,
                                      0.333350512423,
                                      -608.20180926,
                                      6.11351501465e-06
                                  ],
                                  [
                                      "o__Bacillales",
                                      0.0643521435547,
                                      14,
                                      0.333326884837,
                                      -608.201880142,
                                      6.11351501465e-06
                                  ],
                                  [
                                      "p__Firmicutes",
                                      5.97534179688e-06,
                                      15,
                                      0.33332260274,
                                      -608.201892989,
                                      6.11351501465e-06
                                  ]
                              ]}],
                          'tree': 'tree_thanks',
                          'version': 3}

        with tempfile.TemporaryDirectory(prefix='singlem-test') as d:
            cmd = "%s pipe --sequences %s --assignment-method pplacer --otu-table /dev/null --output-jplace %s"\
                  " --singlem-packages %s" % (
                      path_to_script,
                      os.path.join(path_to_data,'1_pipe','jplace_test.fna'),
                      os.path.join(d, "my_jplace"),
                      os.path.join(path_to_data,'4.12.22seqs.spkg'))
            extern.run(cmd)
            jplace_path = os.path.join(d, 'my_jplace_jplace_test_4.12.22seqs.jplace')
            with open(jplace_path) as f:
                j = json.load(f)
            j['tree'] = 'tree_thanks'
            j['metadata'] = 'the_metadata'
            self.assertEqual(expected_jpace, j)

            # Make sure the guppy sing does not croak
            extern.run("guppy sing -o /dev/null '%s'" % jplace_path)

    def test_nucleotide_package(self):
        expected = [
            "\t".join(self.headers),
            '61_otus.v3		GGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGACTGACGCTGATGTGCGAAAGCG	1	2.56	Root; k__Bacteria; p__Proteobacteria',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483 1:N:0:AAGAGGCAAAGGAGTA
GATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTGGGGATCAAACAGGATTAGATACCCTGGTAGT
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'61_otus.v3.gpkg.spkg'))
            self.assertEqual(expected,
                             extern.run(cmd).replace(
                                 os.path.basename(n.name).replace('.fa',''),
                                 '').split("\n"))
            
    def test_nucleotide_package_prefilter(self):
        """ correct behaviour is to fail, as DIAMOND does not have a blastn capability """
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483 1:N:0:AAGAGGCAAAGGAGTA
GATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTGGGGATCAAACAGGATTAGATACCCTGGTAGT
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            try:
                cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s" % (
                    path_to_script, n.name, os.path.join(path_to_data,'61_otus.v3.gpkg.spkg'))
                self.fail() # this is meant to fail
            except:
                pass
                

    def test_revcom_nucleotide_package(self):
        expected = [
            "\t".join(self.headers),
            '61_otus.v3		GGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGACTGACGCTGATGTGCGAAAGCG	1	2.56	Root; k__Bacteria; p__Proteobacteria',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483_revcom
ACTACCAGGGTATCTAATCCTGTTTGATCCCCACGCTTTCGCACATCAGCGTCAGTTACAGACCAGAAAGTCGCCTTCGCCACTGGTGTTCCTCCATATC
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'61_otus.v3.gpkg.spkg'))
            self.assertEqual(expected,
                             extern.run(cmd).replace(
                                 os.path.basename(n.name).replace('.fa',''),
                                 '').split("\n"))

    def test_fwd_and_revcom_nucleotide_package(self):
        expected = [
            "\t".join(self.headers),
            '61_otus.v3		GGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGACTGACGCTGATGTGCGAAAGCG	2	5.13	Root; k__Bacteria; p__Proteobacteria',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483 1:N:0:AAGAGGCAAAGGAGTA
GATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTGGGGATCAAACAGGATTAGATACCCTGGTAGT
>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483_revcom
ACTACCAGGGTATCTAATCCTGTTTGATCCCCACGCTTTCGCACATCAGCGTCAGTTACAGACCAGAAAGTCGCCTTCGCCACTGGTGTTCCTCCATATC
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'61_otus.v3.gpkg.spkg'))
            self.assertEqual(expected,
                             extern.run(cmd).replace(
                                 os.path.basename(n.name).replace('.fa',''),
                                 '').split("\n"))

    def test_two_nucleotide_packages(self):
        expected = [
            "\t".join(self.headers),
            '61_otus.v3		GGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGACTGACGCTGATGTGCGAAAGCG	2	5.13	Root; k__Bacteria; p__Proteobacteria',
            '61_otus.second.v3		TTAGGTAGTTGCTGGGGTAACGTCCCAACAAGCCGATAATCGGTACGGGTTGTGAGAGCA	1	1.66	Root; k__Archaea; p__Euryarchaeota',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483 1:N:0:AAGAGGCAAAGGAGTA
GATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTGGGGATCAAACAGGATTAGATACCCTGGTAGT
>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483_revcom
ACTACCAGGGTATCTAATCCTGTTTGATCCCCACGCTTTCGCACATCAGCGTCAGTTACAGACCAGAAAGTCGCCTTCGCCACTGGTGTTCCTCCATATC
>NS500333:10:H0V2GAGXX:2:13211:8623:16289 1:N:0:GATCAG
ATTAGGTAGTTGCTGGGGTAACGTCCCAACAAGCCGATAATCGGTACGGGTTGTGAGAGCAAGAGCCCGGAGATGGATTCTGAGACACGAATCCAGGTCCTACGGGGCGCAGCAGGCGCGAAAACTTTACACTGCGCGAAAGCGCGATA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s %s" % (
                path_to_script,
                n.name,
                os.path.join(path_to_data,'61_otus.v3.gpkg.spkg'),
                os.path.join(path_to_data,'second_packge.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_no_taxonomy(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s --no-assign-taxonomy" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))
            self.assertEqual(expected,
                             extern.run(cmd).replace(
                                 os.path.basename(n.name).replace('.fa',''),
                                 '').split("\n"))

    def test_sample_name_strange_characters(self):
        expected = [self.headers,
                    ['4.12.22seqs','contigs.fasta.metabat-bins-_-t20_--superspecific.8',
                     'CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG',
                     '4','9.76','Root; d__Bacteria; p__Firmicutes; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Gracilibacillus; s__Gracilibacillus_lacisalsi'],
                    ['4.11.22seqs','contigs.fasta.metabat-bins-_-t20_--superspecific.8',
                     'TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA',
                     '2','4.88','Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179'],
                    ['4.12.22seqs','contigs.fasta.metabat-bins-_-t20_--superspecific.9',
                     'CCTGCAGGTAAAGCGAATCCAGCACCACCAGTTGGTCCAGCATTAGGTCAAGCAGGTGTG',
                     '4','9.76','Root; d__Bacteria; p__Firmicutes; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Gracilibacillus; s__Gracilibacillus_lacisalsi'],
                    ['4.11.22seqs','contigs.fasta.metabat-bins-_-t20_--superspecific.9',
                     'TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA',
                     '2','4.88','Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']]
        cmd = "%s pipe --quiet --sequences "\
        "%s/1_pipe/contigs.fasta.metabat-bins-_-t20_--superspecific.9.fa "\
        "%s/1_pipe/contigs.fasta.metabat-bins-_-t20_--superspecific.8.fa "\
        "--otu-table /dev/stdout --threads 4 --assignment-method diamond --singlem-packages %s" %(
            path_to_script,
            path_to_data,
            path_to_data,
            self.two_packages)
        self.assertEqualOtuTable(expected, extern.run(cmd))

    def test_read_columns_sorted_by_name_keeps_reads_together(self):
        # read_names, read_unaligned_sequences and nucleotides_aligned are
        # parallel, so index i has to describe the same read in all three after
        # sorting. The aligned lengths here differ between reads of the one OTU,
        # which happens when an insert column inside the window's span is a gap in
        # some reads and not others.
        (names, unaligned_sequences, aligned_lengths, variants) = \
            SearchPipe._read_columns_sorted_by_name(
                ['read_c', 'read_a', 'read_b'],
                ['CCC', 'AAA', 'BBB'],
                [63, 60, 57],
                [None, [[1, 'AN', 'A']], None])
        self.assertEqual(['read_a', 'read_b', 'read_c'], names)
        self.assertEqual(['AAA', 'BBB', 'CCC'], unaligned_sequences)
        self.assertEqual([60, 57, 63], aligned_lengths)
        # read_a is the one that was frameshift-repaired, and sorts first.
        self.assertEqual([[[1, 'AN', 'A']], None, None], variants)

    def test_read_columns_sorted_by_name_keeps_duplicate_names_in_order(self):
        (names, unaligned_sequences, aligned_lengths, _) = \
            SearchPipe._read_columns_sorted_by_name(
                ['read_a', 'read_a'], ['first', 'second'], [60, 57], [None, None])
        self.assertEqual(['read_a', 'read_a'], names)
        self.assertEqual(['first', 'second'], unaligned_sequences)
        self.assertEqual([60, 57], aligned_lengths)

    def test_archive_otu_groopm_compatibility(self):
        """This tests for API stability, where the API is used by GroopM 2.0"""
        expected = [('contig_1', '4.11.22seqs', 'Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179')]

        inseqs = '''>contig_1 abcd
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --archive-otu-table /dev/stdout --singlem-packages %s --assignment-method diamond" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'))

            # Read the JSON directly rather than through ArchiveOtuTable, since
            # that is what an external consumer does. From version 6 the OTUs are
            # stored column-wise, with the fields that are the same in every OTU
            # hoisted into constant_fields.
            j = json.loads(extern.run(cmd))
            self.assertEqual(6, j['version'])
            def column(field):
                if field in j['constant_fields']:
                    return [j['constant_fields'][field]] * j['num_otus']
                return j['otus'][field]
            self.assertEqual(expected,
                             [(name, gene, taxonomy)
                              for (gene, taxonomy, read_names) in zip(
                                  column('gene'), column('taxonomy'), column('read_names'))
                              for name in read_names]
                            )

    def _frameshifted_reads(self):
        '''Reads with a base deleted from, or inserted into, the window region
        of one that hits 4.11.22seqs, which DIAMOND reports as frameshifts.'''
        with open(os.path.join(path_to_data, 'nanopore', 'fastas', 'one_hit.fasta')) as f:
            read = f.read().split('\n')[1]
        return {
            'deletion': read[:120] + read[121:],
            'insertion': read[:80] + 'T' + read[80:],
        }

    def _pipe_frameshifted_reads(self, tempdir, reads, extra_args=''):
        fasta = os.path.join(tempdir, 'reads.fa')
        with open(fasta, 'w') as f:
            for (name, seq) in reads.items():
                f.write('>{}\n{}\n'.format(name, seq))
        archive = os.path.join(tempdir, 'archive.json')
        extern.run('{} pipe --long-reads {} --archive-otu-table {} --singlem-packages {} '
                   '--assignment-method diamond {}'.format(
                       path_to_script, fasta, archive,
                       os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'), extra_args))
        with open(archive) as f:
            return (archive, ArchiveOtuTable.read(f))

    def _read_data(self, archive):
        return {
            name: (stored, variants, original)
            for otu in archive
            for (name, stored, variants, original) in zip(
                otu.read_names(), otu.read_unaligned_sequences(),
                otu.read_unaligned_sequence_variants() or [None] * len(otu.read_names()),
                otu.read_original_unaligned_sequences())}

    def test_archive_records_frameshift_repairs_as_variants(self):
        reads = self._frameshifted_reads()
        with tempfile.TemporaryDirectory() as tempdir:
            (_, archive) = self._pipe_frameshifted_reads(tempdir, reads)
        observed = self._read_data(archive)
        self.assertEqual(sorted(reads), sorted(observed))
        # The stored read is the repaired one, and the variants turn it back into
        # the read as sequenced.
        (stored, variants, original) = observed['deletion']
        self.assertEqual([[121, 'AN', 'A']], variants)
        self.assertEqual(len(reads['deletion']) + 1, len(stored))
        self.assertEqual(reads['deletion'], original)
        (stored, variants, original) = observed['insertion']
        self.assertEqual([[79, 'T', 'TT']], variants)
        self.assertEqual(len(reads['insertion']) - 1, len(stored))
        self.assertEqual(reads['insertion'], original)

    def test_otu_table_extras_include_frameshift_variants(self):
        reads = self._frameshifted_reads()
        with tempfile.TemporaryDirectory() as tempdir:
            otu_table = os.path.join(tempdir, 'otu_table.tsv')
            self._pipe_frameshifted_reads(
                tempdir, reads, '--otu-table {} --output-extras'.format(otu_table))
            with open(otu_table) as f:
                rows = list(csv.DictReader(f, delimiter='\t'))
        observed = {}
        for row in rows:
            observed.update(zip(
                row['read_names'].split(' '),
                row['read_unaligned_sequence_variants'].split(' ')))
        self.assertEqual({'deletion': '121:AN>A', 'insertion': '79:T>TT'}, observed)

    def test_archive_frameshift_variants_with_context_window(self):
        # Only the region around the hit is stored, and that it is shorter than
        # the read is not recorded as a variant, so the variants recreate just
        # that region of the read.
        reads = self._frameshifted_reads()
        with tempfile.TemporaryDirectory() as tempdir:
            (_, archive) = self._pipe_frameshifted_reads(
                tempdir, reads, '--context-window 20')
        observed = {name.split(':')[0]: data for (name, data) in self._read_data(archive).items()}
        self.assertEqual(sorted(reads), sorted(observed))
        for (name, (stored, variants, original)) in observed.items():
            self.assertEqual(1, len(variants))
            self.assertLess(len(original), len(reads[name]))
            self.assertIn(original, reads[name])
            self.assertNotEqual(stored, original)

    def test_renew_keeps_frameshift_variants(self):
        reads = self._frameshifted_reads()
        with tempfile.TemporaryDirectory() as tempdir:
            (archive_path, archive) = self._pipe_frameshifted_reads(tempdir, reads)
            renewed_path = os.path.join(tempdir, 'renewed.json')
            extern.run('{} renew --long-reads --input-archive-otu-table {} --singlem-packages {} '
                       '--assignment-method diamond --archive-otu-table {}'.format(
                           path_to_script, archive_path,
                           os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'), renewed_path))
            with open(renewed_path) as f:
                renewed = ArchiveOtuTable.read(f)
        self.assertEqual(self._read_data(archive), self._read_data(renewed))
        self.assertEqual(
            sorted(round(otu.coverage, 6) for otu in archive),
            sorted(round(otu.coverage, 6) for otu in renewed))

    def _run_capturing_stderr(self, cmd):
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            raise Exception("Command failed: {}\n{}".format(cmd, result.stderr))
        return result.stderr

    def test_short_reads_not_run_in_frameshift_mode(self):
        reads = self._frameshifted_reads()
        with tempfile.TemporaryDirectory() as tempdir:
            fasta = os.path.join(tempdir, 'reads.fa')
            with open(fasta, 'w') as f:
                for (name, seq) in reads.items():
                    f.write('>{}\n{}\n'.format(name, seq))
            archive_path = os.path.join(tempdir, 'archive.json')
            stderr = self._run_capturing_stderr(
                '{} pipe --debug --sequences {} --archive-otu-table {} --singlem-packages {} '
                '--assignment-method diamond'.format(
                    path_to_script, fasta, archive_path,
                    os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg')))
            with open(archive_path) as f:
                archive = ArchiveOtuTable.read(f)
        self.assertIn('diamond blastx', stderr)
        self.assertNotIn('--frameshift', stderr)
        self.assertNotIn('treating the input as long reads', stderr)
        # Nothing is repaired without frameshift mode
        for (_, variants, _) in self._read_data(archive).values():
            self.assertIn(variants, (None, []))

    def test_long_reads_given_as_forward_are_detected(self):
        # Pad the reads out so they look long, with sequence that hits nothing.
        padding = 'ACGT' * 100
        reads = {'insertion': padding + self._frameshifted_reads()['insertion'] + padding}
        with tempfile.TemporaryDirectory() as tempdir:
            fasta = os.path.join(tempdir, 'reads.fa')
            with open(fasta, 'w') as f:
                for (name, seq) in reads.items():
                    f.write('>{}\n{}\n'.format(name, seq))
            archive_path = os.path.join(tempdir, 'archive.json')
            stderr = self._run_capturing_stderr(
                '{} pipe --debug --sequences {} --archive-otu-table {} --singlem-packages {} '
                '--assignment-method diamond'.format(
                    path_to_script, fasta, archive_path,
                    os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg')))
            self.assertIn('treating the input as long reads', stderr)
            self.assertIn('--frameshift 15', stderr)
            with open(archive_path) as f:
                archive = ArchiveOtuTable.read(f)
            observed = self._read_data(archive)
            # Frameshift mode is on, so the insertion is repaired
            self.assertEqual([[479, 'T', 'TT']], observed['insertion'][1])

            # renew detects the long reads too
            renewed_path = os.path.join(tempdir, 'renewed.json')
            stderr = self._run_capturing_stderr(
                '{} renew --debug --input-archive-otu-table {} --singlem-packages {} '
                '--assignment-method diamond --archive-otu-table {}'.format(
                    path_to_script, archive_path,
                    os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'), renewed_path))
            self.assertIn('treating them as long reads', stderr)
            self.assertIn('--frameshift 15', stderr)

    def test_read_chunk_size_paired_diamond_failure_does_not_hang(self):
        # When DIAMOND failed on the forward reads, the chunking process for the
        # reverse reads was left blocked opening its FIFO, and pipe waited on it
        # forever.
        fasta = os.path.join(path_to_data, 'nanopore', 'fastas', 'one_hit.fasta')
        cmd = ('{} pipe --sequences {} --reverse {} --otu-table /dev/null --singlem-packages {} '
               '--read-chunk-size 1 --read-chunk-number 1 '
               '--diamond-prefilter-performance-parameters=--not-a-diamond-option').format(
                   path_to_script, fasta, fasta, os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=120)
        self.assertNotEqual(0, result.returncode)
        self.assertIn('not-a-diamond-option', result.stderr)

    def test_long_reads_with_reverse_is_an_error(self):
        fasta = os.path.join(path_to_data, 'nanopore', 'fastas', 'one_hit.fasta')
        result = subprocess.run(
            '{} pipe --long-reads {} --reverse {} --otu-table /dev/null --singlem-packages {}'.format(
                path_to_script, fasta, fasta, os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg')),
            shell=True, capture_output=True, text=True)
        self.assertNotEqual(0, result.returncode)
        self.assertIn('--reverse cannot be used with --long-reads', result.stderr)

    def test_protein_package_non60_length(self):
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTT	1	1.41	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --assignment-method diamond --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'4.11.22seqs.length30.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_nucleotide_package_non60_length(self):
        expected = [
            "\t".join(self.headers),
            '61_otus.v3		GGAGGAACAC	1	1.10	Root; k__Bacteria; p__Proteobacteria',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1105:6981:63483 1:N:0:AAGAGGCAAAGGAGTA
GATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTGGGGATCAAACAGGATTAGATACCCTGGTAGT
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'61_otus.v3.gpkg.length10.spkg'))
            self.assertEqual(expected,
                             extern.run(cmd).replace(
                                 os.path.basename(n.name).replace('.fa',''),
                                 '').split("\n"))

    def test_nucleotide_matches_forward_and_reverse(self):
        '''Not the best test since the read does not actually match the alignment
        region, but at least no error should be thrown.'''
        expected = [
            "\t".join(self.headers),
            '']
        inseqs = '''>seq18975201
GTGAATACGTTCCCGGGCCTTGTACACACCGCCCGTCACGCCATGGAGTCGAGTTGCAGACTCCAATCCGAACTGGGGCCGGTTTTTATGGATTGGCTTCCCCTCGCGGGTTCGCGACCCTTTGTACCGGCCATTGTAACACGTGTGTAGC
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "%s pipe --sequences %s --otu-table /dev/stdout --singlem-packages %s" % (
                path_to_script, n.name, os.path.join(path_to_data,'61_otus.v3.gpkg.spkg'))
            self.assertEqual(expected,
                             extern.run(cmd).replace(
                                 os.path.basename(n.name).replace('.fa',''),
                                 '').split("\n"))

    def test_paired_reads_hello_world(self):
        # Reads should be merged
        expected = [
            "\t".join(self.headers),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT
''' # reverse complement of the forward, so should collapse.
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs_reverse)
                n2.flush()

                cmd = "{} pipe --sequences {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {} --reverse {}".format(
                    path_to_script,
                    n.name,
                    os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'),
                    n2.name)
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_full_seqs_reported_in_extras(self):
        # C then stop codons in each frame - we are testing the full seq is reported
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
CTAAATAAATAAATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        expected = [
            "\t".join(self.headers_with_extras),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.11	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179	HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482	60	False	CTAAATAAATAAATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA	[\'2524614704\']	diamond	.',
            '']
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "{} pipe --sequences {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {} --output-extras".format(
                path_to_script,
                n.name,
                os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))
            
    def test_paired_reads_one_read_each(self):
        # Reads should be merged
        expected = [
            "\t".join(self.headers_with_extras),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	2	4.88	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179	HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 seq2	60 60	False	ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT	[\'2524614704\'] [\'2524614704\']	diamond	. .',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>seq2
AAAAAAAAAAAAAAAAA
'''
        inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
AAAAAAAAAAAAAAAAA
>seq2
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT
''' # reverse complement of the forward, so should collapse.
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs_reverse)
                n2.flush()

                cmd = "{} pipe --sequences {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {} --reverse {} --output-extras".format(
                    path_to_script,
                    n.name,
                    os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'),
                    n2.name)
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_paired_reads_two_reads_each(self):
        # Reads should be merged
        expected = [
            "\t".join(self.headers_with_extras),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	3	7.32	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179	HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 seq2 seq3	60 60 60	False	ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA	[\'2524614704\'] [\'2524614704\'] [\'2524614704\']	diamond	. . .',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>seq2
AAAAAAAAAAAAAAAAA
>seq3
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
'''
        inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
AAAAAAAAAAAAAAAAA
>seq2
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT
>seq3
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT
''' # reverse complement of the forward, so should collapse.
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs_reverse)
                n2.flush()

                cmd = "{} pipe --sequences {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {} --reverse {} --output-extras".format(
                    path_to_script,
                    n.name,
                    os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'),
                    n2.name)
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


    def test_paired_reads_one_read_each_diamond(self):
        # Reads should be merged
        expected = [
            "\t".join(self.headers_with_extras),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	2	4.88	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179	HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 seq2	60 60	False	ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT	[\'2524614704\'] [\'2524614704\']	diamond	. .',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>seq2
AAAAAAAAAAAAAAAAA
'''
        inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
AAAAAAAAAAAAAAAAA
>seq2
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT
''' # reverse complement of the forward, so should collapse.
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs_reverse)
                n2.flush()

                cmd = "{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --reverse {} --output-extras --assignment_method diamond".format(
                    path_to_script,
                    n.name,
                    os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'),
                    n2.name)
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


    def test_paired_reads_one_read_each_diamond_example(self):
        # Reads should be merged
        expected = [
            "\t".join(self.headers_with_extras),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	2	4.88	2524614704	HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 seq2	60 60	False	ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT	None	diamond_example	. .',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>seq2
AAAAAAAAAAAAAAAAA
'''
        inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
AAAAAAAAAAAAAAAAA
>seq2
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT
''' # reverse complement of the forward, so should collapse.
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs_reverse)
                n2.flush()

                cmd = "{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --reverse {} --output-extras --assignment_method diamond_example".format(
                    path_to_script,
                    n.name,
                    os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'),
                    n2.name)
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))


#     def test_paired_reads_one_read_query_reverse_diamond(self):
#         # See issue 252
#         # Reads should be merged
#         expected = [
#             "\t".join(self.headers_with_extras),
#             '4.11.22seqs		TTACGTNGACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTC	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179	HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482	60	False	ATTAACAGTAGCTGAAGTTACTGACTTACGTNGACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTCCGTCGTGCAGCTGAA	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179	singlem_query_based',
#             '']
#         inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
# ATTAACAGTAGCTGAAGTTACTGACTTACGTNGACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTCCGTCGTGCAGCTGAA
# '''
# #------------------------WWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW---------------
#         inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
# TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAAT
# ''' # reverse complement of the forward, so should collapse.
#         with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
#             n.write(inseqs)
#             n.flush()
#             with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
#                 n2.write(inseqs_reverse)
#                 n2.flush()

#                 with tempfile.NamedTemporaryFile(mode='w',suffix='.csv') as output_tax:
#                     cmd = "{} pipe --sequences {} --reverse {} --otu-table /dev/stdout --output-extras --metapackage {} --assignment-method smafa_naive_then_diamond -p {}".format(
#                         path_to_script,
#                         n.name,
#                         n2.name,
#                         os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg.smpkg'),
#                         output_tax.name
#                         # os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.smafa_naive.sdb'),
#                         )
#                     self.assertEqualOtuTable(
#                         list([line.split("\t") for line in expected]),
#                         extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_two_orfs_in_same_read(self):
        # Read finds 2 ORFs, pretty rare for reads (but happens for genomes
        # more frequently)
        # As long reads, the indel in the read is repaired with an N.
        expected_long = [
            "\t".join(self.headers_with_extras),
            'S1.12.ribosomal_protein_S12_S23		CGTGGTGTCTGCACCCGGGTGTACACCACCACCNCGAAGAAGCCGAACTCGGCGTTGCGC	1	1.64	Root; d__Bacteria; p__Actinobacteria; c__Actinobacteria; o__Propionibacteriales; f__Nocardioidaceae; g__Aeromicrobium	A00178:38:H5NYYDSXX:2:1552:32524:1517	60	False	CGGGATGTAGGCAGTGACCTCCACGCCTGAGGAGAGCCGGACGCGTGCGACCTTGCGCAACGCCGAGTTCGGCTTCTTCGNGGTGGTGGTGTACACCCGGGTGCAGACACCACGGCGCTGGGGCGAACCCTTGAGCGCAGGGGTGTTGGTCT	[\'GCA_001426755.1\', \'GCA_900167475.1\']	diamond	80:GN>G',
            '']
        # As short reads, DIAMOND is not run in frameshift mode, so the indel
        # is neither repaired nor tolerated by the taxonomy assignment.
        expected_short = [
            "\t".join(self.headers_with_extras),
            "S1.12.ribosomal_protein_S12_S23		CGTGGTGTCTGCACCCGGGTGTACACCACCACCCGAAGA---------AGCCGAACTCGG	1	1.50	Root; d__Bacteria; p__Actinobacteria; c__Acidimicrobiia; o__Microtrichales; f__TK06; g__MedAcidi-G3; s__MedAcidi-G3_sp4	A00178:38:H5NYYDSXX:2:1552:32524:1517	51	False	CGGGATGTAGGCAGTGACCTCCACGCCTGAGGAGAGCCGGACGCGTGCGACCTTGCGCAACGCCGAGTTCGGCTTCTTCGGGTGGTGGTGTACACCCGGGTGCAGACACCACGGCGCTGGGGCGAACCCTTGAGCGCAGGGGTGTTGGTCT	['GCA_000817105.1']	diamond	.",
            '']
        inseqs = '''>A00178:38:H5NYYDSXX:2:1552:32524:1517 1:N:0:CAACGGA+ATCCGTT
CGGGATGTAGGCAGTGACCTCCACGCCTGAGGAGAGCCGGACGCGTGCGACCTTGCGCAACGCCGAGTTCGGCTTCTTCGGGTGGTGGTGTACACCCGGGTGCAGACACCACGGCGCTGGGGCGAACCCTTGAGCGCAGGGGTGTTGGTCT
'''
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            for (input_flag, expected) in [('--sequences', expected_short), ('--long-reads', expected_long)]:
                cmd = "{} pipe {} {} --otu-table /dev/stdout --singlem-packages {} --output-extras --assignment-method diamond".format(
                    path_to_script,
                    input_flag,
                    n.name,
                    os.path.join(path_to_data, 'S1.12.ribosomal_protein_S12_S23.gpkg.spkg'))
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_split_genes(self):
        # 2 ORFs found causing GraftM to do its "split" thing
        expected = [
            "\t".join(self.headers),
            "S1.2.ribosomal_protein_L3_rplC	aa_orf_split_bug	GTTGACGTGGCGGCCATCACAAAGGGCAAGGGATGGCAGGGCGTCCTGAAGCGGTGGAAC	1	1.05	Root; d__Archaea; p__Crenarchaeota; c__Nitrososphaeria; o__Nitrososphaerales; f__Nitrosopumilaceae; g__Nitrosopumilus",
            '']
        cmd = "{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --assignment-method diamond".format(
            path_to_script,
            os.path.join(path_to_data, 'aa_orf_split_bug.fna'),
            os.path.join(path_to_data, 'S1.2.ribosomal_protein_L3_rplC.gpkg.spkg'))
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_no_results(self):
        # ORFs but no hits at all 
        expected = [
            "\t".join(self.headers),
            '']
        cmd = "{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {}".format(
            path_to_script,
            os.path.join(path_to_data, 'random.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_no_results_diamond_prefilter(self):
        # ORFs but no hits at all 
        expected = [
            "\t".join(self.headers),
            '']
        cmd = "{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {}".format(
            path_to_script,
            os.path.join(path_to_data, 'random.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_genome(self):
        expected = [
            "\t".join(self.headers),
            'S1.13.ribosomal_protein_S15P_S13e	uap2	AAGGATTTGAGTGCAAAAAGAGGACTCGATTTTACAGAGGCAAAGATAAGAAAACTTGGA	1	1.00	Root; d__Archaea; p__Halobacterota; c__Methanomicrobia; o__Methanomicrobiales; f__Methanocullaceae; g__Methanoculleus',
            '']

        cmd = '{} pipe --genome-fasta-files {}//uap2.fna --singlem-packages {}/S1.13.chainsaw.gpkg.spkg --otu-table /dev/stdout --assignment-method diamond --assignment-method diamond'.format(
            path_to_script,
            path_to_data,
            path_to_data,
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_genome_directory_input(self):
        expected = [
            "\t".join(self.headers),
            'S1.13.ribosomal_protein_S15P_S13e\tuap2\tAAGGATTTGAGTGCAAAAAGAGGACTCGATTTTACAGAGGCAAAGATAAGAAAACTTGGA\t1\t1.00\tRoot; d__Archaea; p__Halobacterota; c__Methanomicrobia; o__Methanomicrobiales; f__Methanocullaceae; g__Methanoculleus',
            ''
        ]
        with tempfile.TemporaryDirectory() as d:
            shutil.copy(os.path.join(path_to_data, 'uap2.fna'), os.path.join(d, 'uap2.fa'))
            cmd = '{} pipe --genome-fasta-directory {} --genome-fasta-extension fa --singlem-packages {}/S1.13.chainsaw.gpkg.spkg --otu-table /dev/stdout --assignment-method diamond'.format(
                path_to_script,
                d,
                path_to_data,
            )
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd))

    def test_genome_fasta_list_input(self):
        expected = [
            "\t".join(self.headers),
            'S1.13.ribosomal_protein_S15P_S13e\tuap2\tAAGGATTTGAGTGCAAAAAGAGGACTCGATTTTACAGAGGCAAAGATAAGAAAACTTGGA\t1\t1.00\tRoot; d__Archaea; p__Halobacterota; c__Methanomicrobia; o__Methanomicrobiales; f__Methanocullaceae; g__Methanoculleus',
            ''
        ]
        with tempfile.NamedTemporaryFile(mode='w', suffix='.lst') as lst:
            lst.write(os.path.join(path_to_data, 'uap2.fna'))
            lst.flush()
            cmd = '{} pipe --genome-fasta-list {} --singlem-packages {}/S1.13.chainsaw.gpkg.spkg --otu-table /dev/stdout --assignment-method diamond'.format(
                path_to_script,
                lst.name,
                path_to_data,
            )
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd))

    def test_prefilter_piped_in_input(self):
        with tempfile.NamedTemporaryFile(suffix='.mkfifo.fna') as fifo:
            with tempfile.NamedTemporaryFile(suffix='.mkfifo.fna') as script:
                script.write("mkfifo {}\n".format(fifo.name).encode())
                script.write("cat {}/1_pipe/small.fa > {} &\n".format(path_to_data, fifo.name).encode())
                script.write('{} pipe --forward {} --singlem-packages {}/4.11.22seqs.gpkg.spkg --otu-table /dev/stdout --assignment-method diamond --assignment-method diamond'.format(
                    path_to_script,
                    fifo.name,
                    path_to_data,
                ).encode())
                script.flush()

                expected = [
                    "\t".join(self.headers),
                    '4.11.22seqs	{}	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	2	4.88	Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179'.format(os.path.basename(fifo.name.replace('.fna',''))),
                    '']
                
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run('bash {}'.format(script.name)))

    def test_read_chunk_size_forward_gzip(self):
        target_seq_aln = 'TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA'
        target_seq = 'ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA'
        reads = f'''>skip
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTTTAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>skip2
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTTTAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>target
{target_seq}
'''
        expected_full = [
            "\t".join(self.headers),
            f'4.11.22seqs\t\t{target_seq_aln}\t1\t2.44\tRoot; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            f'4.11.22seqs\t\tTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTTTAAAGTATACAAAAACACTATGGTA\t2\t4.88\tRoot; d__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Carnobacteriaceae; g__Carnobacterium; s__Carnobacterium_gallinarum',
            ''
        ]
        expected = [
            "\t".join(self.headers),
            f'4.11.22seqs\t\t{target_seq_aln}\t1\t2.44\tRoot; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
            ''
        ]
        with tempfile.TemporaryDirectory() as td:
            gz_path = os.path.join(td, 'chunked_reads.fa.gz')
            with gzip.open(gz_path, 'wt') as handle:
                handle.write(reads)

            # First ensure it works without chunking
            cmd = "{} pipe --sequences {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {}".format(
                path_to_script,
                gz_path,
                os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected_full]),
                extern.run(cmd).replace('chunked_reads',''))

            # Now with chunking
            cmd = "{} pipe --sequences {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {} --read-chunk-size 2 --read-chunk-number 2".format(
                path_to_script,
                gz_path,
                os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace('chunked_reads',''))

    def test_weebill_profile_without_marker_hits(self):
        # The reads hit no marker, but weebill detects a species in them, which
        # should still be profiled rather than pipe stopping for lack of hits.
        with tempfile.TemporaryDirectory() as td:
            metapackage = os.path.join(td, 'a.smpkg')
            shutil.copytree(os.path.join(path_to_data, 'archaeal_small.v4.smpkg'), metapackage)
            contents_path = os.path.join(metapackage, 'CONTENTS.json')
            with open(contents_path) as f:
                contents = json.load(f)
            contents.update({
                'singlem_metapackage_version': 7,
                'taxonomy_database_name': 'test', 'taxonomy_database_version': None,
                'diamond_prefilter_performance_parameters': None,
                'diamond_taxonomy_assignment_performance_parameters': None,
                'makeidx_sensitivity_params': None, 'avg_num_genes_per_species': None,
                'weebill_dbs': [{'db': 'fake.syl2db', 'c': 100}]})
            with open(contents_path, 'w') as f:
                json.dump(contents, f)
            open(os.path.join(metapackage, 'fake.syl2db'), 'w').close()

            # Stands in for weebill, reporting one genome the metapackage knows.
            bin_dir = os.path.join(td, 'bin')
            os.mkdir(bin_dir)
            fake_weebill = os.path.join(bin_dir, 'weebill')
            with open(fake_weebill, 'w') as f:
                f.write('#!/bin/bash\n'
                        'while [ $# -gt 0 ]; do\n'
                        '  if [ "$1" = -o ]; then out=$2; fi\n'
                        '  if [ "$1" = -r ]; then reads=$2; fi\n'
                        '  shift\n'
                        'done\n'
                        'printf "Sample_file\\tGenome_file\\tTrue_cov\\n%s\\tGCA_011042755.1_genomic.fna.gz\\t3.5\\n" '
                        '"$reads" > "$out"\n')
            os.chmod(fake_weebill, 0o755)

            reads = os.path.join(td, 'reads.fa')
            with open(reads, 'w') as f:
                f.write('>r1\n{}\n>r2\n{}\n'.format('ACGT' * 50, 'TTGCA' * 40))
            otu_table = os.path.join(td, 'otu_table.tsv')
            profile = os.path.join(td, 'profile.tsv')
            extern.run('PATH={}:$PATH {} pipe --sequences {} --metapackage {} --otu-table {} -p {}'.format(
                bin_dir, path_to_script, reads, metapackage, otu_table, profile))
            with open(otu_table) as f:
                self.assertEqual(['gene\tsample\tsequence\tnum_hits\tcoverage\ttaxonomy\n'], f.readlines())
            with open(profile) as f:
                rows = [line.rstrip('\n').split('\t') for line in f]
        self.assertEqual(['sample', 'coverage', 'taxonomy'], rows[0])
        self.assertIn(
            ['reads', '3.5', 'Root; d__Archaea; p__Thermoproteota; c__Korarchaeia; o__Korarchaeales; '
             'f__Korarchaeaceae; g__DRBY01; s__DRBY01 sp011042755'],
            rows[1:])

    def _viral_metapackage(self, td, weebill_dbs):
        # A v7 metapackage usable by lyrebird (viral mode needs
        # avg_num_genes_per_species), optionally bundling a (fake) weebill database.
        metapackage = os.path.join(td, 'a.smpkg')
        shutil.copytree(os.path.join(path_to_data, 'archaeal_small.v4.smpkg'), metapackage)
        contents_path = os.path.join(metapackage, 'CONTENTS.json')
        with open(contents_path) as f:
            contents = json.load(f)
        contents.update({
            'singlem_metapackage_version': 7,
            'taxonomy_database_name': 'test', 'taxonomy_database_version': None,
            'diamond_prefilter_performance_parameters': None,
            'diamond_taxonomy_assignment_performance_parameters': None,
            'makeidx_sensitivity_params': None, 'avg_num_genes_per_species': 3,
            'weebill_dbs': [{'db': 'fake.syl2db', 'c': 100}] if weebill_dbs else []})
        with open(contents_path, 'w') as f:
            json.dump(contents, f)
        open(os.path.join(metapackage, 'fake.syl2db'), 'w').close()
        return metapackage

    def test_lyrebird_weebill_profile_by_default(self):
        # lyrebird pipe runs weebill when the metapackage bundles a database, and
        # maps its genomes to taxonomy by file name rather than GTDB accession.
        with tempfile.TemporaryDirectory() as td:
            metapackage = self._viral_metapackage(td, True)
            bin_dir = os.path.join(td, 'bin')
            os.mkdir(bin_dir)
            fake_weebill = os.path.join(bin_dir, 'weebill')
            with open(fake_weebill, 'w') as f:
                f.write('#!/bin/bash\n'
                        'echo "$@" >> {}\n'
                        'while [ $# -gt 0 ]; do\n'
                        '  if [ "$1" = -o ]; then out=$2; fi\n'
                        '  if [ "$1" = -r ]; then reads=$2; fi\n'
                        '  shift\n'
                        'done\n'
                        'printf "Sample_file\\tGenome_file\\tTrue_cov\\n%s\\t/genomes/GB_GCA_011042755.1.fna\\t3.5\\n" '
                        '"$reads" > "$out"\n'.format(os.path.join(td, 'weebill_args')))
            os.chmod(fake_weebill, 0o755)

            reads = os.path.join(td, 'reads.fa')
            with open(reads, 'w') as f:
                f.write('>r1\n{}\n>r2\n{}\n'.format('ACGT' * 50, 'TTGCA' * 40))
            profile = os.path.join(td, 'profile.tsv')
            extern.run('PATH={}:$PATH lyrebird pipe --sequences {} --metapackage {} -p {}'.format(
                bin_dir, reads, metapackage, profile))
            with open(profile) as f:
                rows = [line.rstrip('\n').split('\t') for line in f]
            with open(os.path.join(td, 'weebill_args')) as f:
                weebill_args = f.read()
        self.assertIn('profile --two-stage', weebill_args)
        self.assertIn('-u', weebill_args.split())
        self.assertEqual(['sample', 'coverage', 'taxonomy'], rows[0])
        self.assertIn(
            ['reads', '3.5', 'Root; d__Archaea; p__Thermoproteota; c__Korarchaeia; o__Korarchaeales; '
             'f__Korarchaeaceae; g__DRBY01; s__DRBY01 sp011042755'],
            rows[1:])

    def test_lyrebird_without_weebill_db_warns(self):
        with tempfile.TemporaryDirectory() as td:
            metapackage = self._viral_metapackage(td, False)
            reads = os.path.join(td, 'reads.fa')
            with open(reads, 'w') as f:
                f.write('>r1\n{}\n'.format('ACGT' * 50))
            proc = subprocess.run(
                'lyrebird pipe --sequences {} --metapackage {} -p {}'.format(
                    reads, metapackage, os.path.join(td, 'profile.tsv')),
                shell=True, capture_output=True, text=True)
            self.assertEqual(0, proc.returncode, proc.stderr)
            self.assertIn('does not bundle a weebill database', proc.stderr)

            proc = subprocess.run(
                'lyrebird pipe --sequences {} --metapackage {} -p {} --no-weebill'.format(
                    reads, metapackage, os.path.join(td, 'profile.tsv')),
                shell=True, capture_output=True, text=True)
            self.assertEqual(0, proc.returncode, proc.stderr)
            self.assertNotIn('does not bundle a weebill database', proc.stderr)

    def test_read_chunk_number_incompatible_with_weebill(self):
        # weebill would see the whole of the reads, not just the chunk.
        with tempfile.TemporaryDirectory() as td:
            metapackage = os.path.join(td, 'a.smpkg')
            extern.run("{} metapackage --singlem-packages {} --no-nucleotide-sdb --no-taxon-genome-lengths "
                "--weebill-db {} --weebill-c 100 --metapackage {}".format(
                    path_to_script,
                    os.path.join(path_to_data, '4.11.22seqs.v3_archaea_targetted.gpkg.spkg'),
                    os.path.join(path_to_data, 'dummy.syl2db'),
                    metapackage))
            cmd = "{} pipe --sequences {} --otu-table /dev/null --metapackage {} --read-chunk-size 2 " \
                "--read-chunk-number 1 --output-weebill-sketch {}".format(
                    path_to_script,
                    os.path.join(path_to_data, '1_pipe', 'small.fa'),
                    metapackage,
                    os.path.join(td, 'sketch'))
            with self.assertRaises(extern.ExternCalledProcessError) as context:
                extern.run(cmd)
            self.assertIn('--read-chunk-number is incompatible with a weebill', str(context.exception))

    def test_read_chunk_size_paired(self):
        target_seq_aln = 'TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA'
        target_seq = 'ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA'
        forward_reads = f'''>skip
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTTTAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>skip2
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTTTAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA
>target
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
'''
        reverse_reads = f'''>skip
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
>skip2
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
>target
{target_seq}
'''
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fa') as forward, \
                tempfile.NamedTemporaryFile(mode='w', suffix='.fa') as reverse:
            forward.write(forward_reads)
            forward.flush()
            reverse.write(reverse_reads)
            reverse.flush()

            sample_name = os.path.basename(forward.name).replace('.fa', '')

            # Test no seqs from the first chunk
            cmd = "{} pipe --sequences {} --reverse {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {} --read-chunk-size 2 --read-chunk-number 1".format(
                path_to_script,
                forward.name,
                reverse.name,
                os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
            expected = [
                "\t".join(self.headers),
                f'4.11.22seqs\t{sample_name}\tTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTTTAAAGTATACAAAAACACTATGGTA\t2\t4.88\tRoot; d__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Carnobacteriaceae; g__Carnobacterium; s__Carnobacterium_gallinarum',
                ''
            ]
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd))

            # Seqs should b found in the second chunk
            cmd = "{} pipe --sequences {} --reverse {} --otu-table /dev/stdout --assignment-method diamond --singlem-packages {} --read-chunk-size 2 --read-chunk-number 2".format(
                path_to_script,
                forward.name,
                reverse.name,
                os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'))
            expected = [
                "\t".join(self.headers),
                f'4.11.22seqs\t{sample_name}\t{target_seq_aln}\t1\t2.44\tRoot; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179',
                ''
            ]
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd))

    @unittest.skipIf(not TEST_ANNOY, "annoy not installed")
    def test_annoy_only_assignment_single(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy',
        '4.11.22seqs	4.11.22seqs.gpkg.spkg_inseqs	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']
        cmd = '{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method annoy'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    @unittest.skipIf(not TEST_ANNOY, "annoy not installed")
    def test_annoy_only_assignment_paired(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy',
        '4.11.22seqs	4.11.22seqs.gpkg.spkg_inseqs	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']
        cmd = '{} pipe --forward {} --reverse {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method annoy'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs2.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    @unittest.skipIf(not TEST_ANNOY, "annoy not installed")
    def test_annoy_only_assignment_output_extras_single(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy	read_names	nucleotides_aligned	taxonomy_by_known?	read_unaligned_sequences	equal_best_hit_taxonomies	taxonomy_assignment_method	read_unaligned_sequence_variants',
        '4.11.22seqs	4.11.22seqs.gpkg.spkg_inseqs	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb	HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482	60	False	ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179 Root; part_of_sdb; novel_domain	singlem_query_based	.']
        cmd = '{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method annoy --output-extras'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs_and_inseqs2.manually_different_species.otu_table.csv.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    @unittest.skipIf(not TEST_ANNOY, "annoy not installed")
    def test_annoy_only_assignment_output_archive_single(self):
        cmd = '{} pipe --sequences {} --archive-otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method annoy'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs_and_inseqs2.manually_different_species.otu_table.csv.sdb'),
        )
        # Compared as OTUs rather than as JSON, since the same OTUs have more than
        # one valid on-disk spelling from archive version 6 on.
        observed = ArchiveOtuTable.read(StringIO(extern.run(cmd)))
        self.assertEqual(ArchiveOtuTable.version, observed.version)
        self.assertEqual(["4b0bf5b3d7fd2ca16e54eed59d3a07eab388f70f7078ac096bf415f1c04731d9"],
                         observed.alignment_hmm_sha256s)
        self.assertEqual(["e4de3077fe4f7869ae1d9c49fc650c664153325fd2bc5997044c983dedd36a48"],
                         observed.singlem_package_sha256s)
        self.assertEqual(
            [["4.11.22seqs", "4.11.22seqs.gpkg.spkg_inseqs", "TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA", 1, 2.4390243902439024, "Root; part_of_sdb", ["HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482"], [60], False, ["ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAA"], ["Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179", "Root; part_of_sdb; novel_domain"], "singlem_query_based", None]],
            observed.data)

    def test_smafa_naive_then_diamond_single(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy',
        '4.11.22seqs	4.11.22seqs.gpkg.spkg_inseqs	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']
        cmd = '{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method smafa_naive_then_diamond'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.smafa_naive.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    @unittest.skip('scann not currently working on small DBs')
    def test_scann_then_diamond_assignment_single(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy',
        '4.11.22seqs	4.11.22seqs.gpkg.spkg_inseqs	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']
        cmd = '{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method scann_then_diamond'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_smafa_naive_then_diamond_assignment_paired(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy',
        '4.11.22seqs	4.11.22seqs.gpkg.spkg_inseqs	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']
        cmd = '{} pipe --forward {} --reverse {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method smafa_naive_then_diamond'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs2.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.smafa_naive.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_smafa_naive_then_diamond_assignment_paired_only_read2_hits(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy',
        '4.11.22seqs	random	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']
        cmd = '{} pipe --forward {} --reverse {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method smafa_naive_then_diamond'.format(
            path_to_script,
            os.path.join(path_to_data, 'random.fna'), # i.e. no hits
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs2.fna'),
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.smafa_naive.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_smafa_naive_then_diamond_assignment_paired_only_read1_hits(self):
        expected = ['gene	sample	sequence	num_hits	coverage	taxonomy',
        '4.11.22seqs	4.11.22seqs.gpkg.spkg_inseqs2	TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	1	2.44	Root; part_of_sdb; Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179']
        cmd = '{} pipe --forward {} --reverse {} --otu-table /dev/stdout --singlem-packages {} --assignment-singlem-db {} --assignment-method smafa_naive_then_diamond'.format(
            path_to_script,
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs2.fna'),
            os.path.join(path_to_data, 'random.fna'), # i.e. no hits
            os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
            os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.smafa_naive.sdb'),
        )
        self.assertEqualOtuTable(
            list([line.split("\t") for line in expected]),
            extern.run(cmd))

    def test_paired_full_read_recorded_when_only_one_read_hits(self):
        # The read is padded so that the prefilter hit covers only part of it,
        # and the whole read should still be recorded whichever side it is on.
        padded = os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg_inseqs2.padded.fna')
        with open(padded) as f:
            full_read = f.read().split('\n')[1]
        for (forward, reverse) in [
                (padded, os.path.join(path_to_data, 'random.fna')),
                (os.path.join(path_to_data, 'random.fna'), padded)]:
            cmd = '{} pipe --forward {} --reverse {} --otu-table /dev/stdout --output-extras --singlem-packages {} --assignment-singlem-db {} --assignment-method smafa_naive_then_diamond'.format(
                path_to_script,
                forward,
                reverse,
                os.path.join(path_to_data, '4.11.22seqs.gpkg.spkg'),
                os.path.join(path_to_data, '4.11.22seqs.paired.manual.json.v5.smafa_naive.sdb'),
            )
            lines = extern.run(cmd).strip().split('\n')
            header = lines[0].split('\t')
            self.assertEqual(2, len(lines))
            row = dict(zip(header, lines[1].split('\t')))
            self.assertEqual('padded_read', row['read_names'])
            self.assertEqual(full_read, row['read_unaligned_sequences'])

    def test_exclude_off_target_hits(self):
        without_exclude = "gene    sample  sequence        num_hits        coverage        taxonomy\n" \
                "4.11.22seqs     4.11.22seqs.gpkg.spkg_inseqs    TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA    1       2.44    Root; d__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; f__Lachnospiraceae; g__[Lachnospiraceae_bacterium_NK4A179]; s__Lachnospiraceae_bacterium_NK4A179\n"
        cmd = f"{path_to_script} pipe --forward {path_to_data}/4.11.22seqs.gpkg.spkg_inseqs.fna --assignment-method diamond --singlem-package {path_to_data}/4.11.22seqs.v3_archaea_targetted.gpkg.spkg --otu-table /dev/stdout"
        self.assertEqualOtuTable(without_exclude, extern.run(cmd))

        with_exclude = "gene    sample  sequence        num_hits        coverage        taxonomy\n"
        cmd = f"{path_to_script} pipe --forward {path_to_data}/4.11.22seqs.gpkg.spkg_inseqs.fna --assignment-method diamond --singlem-package {path_to_data}/4.11.22seqs.v3_archaea_targetted.gpkg.spkg --otu-table /dev/stdout --exclude-off-target-hits"
        self.assertEqualOtuTable(with_exclude, extern.run(cmd))

    def test_genome_input_dereplication(self):
        # The sequence hit here was different in 0.20.3 compared to 0.19.x and
        # was changed back in 0.21.x. Not entirely sure what the go was with
        # that.
        expected = 'gene    sample  sequence        num_hits        coverage        taxonomy\n' \
            '4.12.22seqs     GCA_000309865.1_genomic  GATGGCGGTAAAGCCACTCCCGGCCCACCATTAGGTCCAGCAATCGGACCCCTAGGTATC    1       1.00    '
        # ~/git/singlem/bin/singlem pipe --genome-fasta-files genomes/GCA_000309865.1_genomic.fna --singlem-package ../4.12.22seqs.spkg/ --otu-table /dev/stdout --no-assign-taxonomy --min-orf-length 96
        cmd = '{} pipe --translation-table 11 --genome-fasta-files {} --singlem-package {} --otu-table /dev/stdout --no-assign-taxonomy --min-orf-length 96'.format(
            path_to_script,
            os.path.join(path_to_data, 'methanobacteria/genomes/GCA_000309865.1_genomic.fna'),
            os.path.join(path_to_data, '4.12.22seqs.spkg'),
        )
        self.assertEqualOtuTable(
            expected,
            extern.run(cmd))

    def test_genome_input_zstd(self):
        expected = 'gene    sample  sequence        num_hits        coverage        taxonomy\n' \
            '4.12.22seqs     GCA_000309865.1_genomic  GATGGCGGTAAAGCCACTCCCGGCCCACCATTAGGTCCAGCAATCGGACCCCTAGGTATC    1       1.00    '
        src = os.path.join(path_to_data, 'methanobacteria/genomes/GCA_000309865.1_genomic.fna')
        with tempfile.TemporaryDirectory() as td:
            zstd_path = os.path.join(td, 'GCA_000309865.1_genomic.fna.zst')
            self._compress_to_zstd(src, zstd_path)
            cmd = 'timeout 20s {} pipe --translation-table 11 --genome-fasta-files {} --singlem-package {} --otu-table /dev/stdout --no-assign-taxonomy --min-orf-length 96'.format(
                path_to_script,
                zstd_path,
                os.path.join(path_to_data, '4.12.22seqs.spkg'),
            )
            self.assertEqualOtuTable(
                expected,
                extern.run(cmd))

    def test_genome_multiplexing(self):
        cmd_stub = '{} pipe --metapackage {} --output-extras --otu-table /dev/stdout --assignment-method diamond --genome-fasta-files '.format(
            path_to_script,
            os.path.join(path_to_data, 'archaeal_small.v4.smpkg'),
        )
        g1 = os.path.join(path_to_data, 'methanobacteria/genomes/GCA_000309865.1_genomic.fna')
        g2 = os.path.join(path_to_data, 'methanobacteria/genomes/GCF_000191585.1_genomic.fna')
        cmd_t1 = cmd_stub + g1
        cmd_t2 = cmd_stub + g2
        cmd_both = cmd_stub + g1 + ' ' + g2

        r1 = extern.run(cmd_t1)
        r2 = extern.run(cmd_t2)
        r_both = extern.run(cmd_both)
        
        lines2 = r2.split('\n')
        r2 = '\n'.join(lines2[1:]) # Remove header
        self.assertEqualOtuTable(r1+r2, r_both)

    def test_translation_table4_no_diamond_prefilter(self):
        expected = 'gene    sample  sequence        num_hits        coverage        taxonomy\n' \
            'S1.2.ribosomal_protein_L3_rplC  tt4_s1.2        ATAAACTTAATAGGTACATCAAAAGGTAAAGGTTTTCAATGAGTTATGAAAAGATTTCAT    1       1.11    Root; d__Bacteria; p__Firmicutes; c__Bacilli; o__RF39; f__CAG-1000; g__CAG-460; s__CAG-460_sp1'
        cmd = f'{path_to_script} pipe --forward {path_to_data}/tt4_s1.2.fna --otu-table /dev/stdout --no-diamond-prefilter --no-repair-frameshifts --translation-table 4 --threads 32 --singlem-package {path_to_data}/S1.2.ribosomal_protein_L3_rplC.gpkg.spkg/ --assignment-method diamond'
        self.assertEqualOtuTable(
            expected,
            extern.run(cmd))

    def test_translation_table4_diamond_prefilter(self):
        expected = 'gene    sample  sequence        num_hits        coverage        taxonomy\n' \
            'S1.2.ribosomal_protein_L3_rplC  tt4_s1.2        ATAAACTTAATAGGTACATCAAAAGGTAAAGGTTTTCAATGAGTTATGAAAAGATTTCAT    1       1.11    Root; d__Bacteria; p__Firmicutes; c__Bacilli; o__RF39; f__CAG-1000; g__CAG-460; s__CAG-460_sp1'
        cmd = f'{path_to_script} pipe --forward {path_to_data}/tt4_s1.2.fna --otu-table /dev/stdout --translation-table 4 --threads 32 --singlem-package {path_to_data}/S1.2.ribosomal_protein_L3_rplC.gpkg.spkg/ --assignment-method diamond'
        self.assertEqualOtuTable(
            expected,
            extern.run(cmd))

    def test_read_name_parsing(self):
        # ensures that the read name does not become corrupted during processing
        # e.g. read~name used to get split due to internal string parsing

        # all non-space, standard ASCII characters, see https://www.ascii-code.com/ for details
        all_ascii_chars = ''.join(chr(i) for i in list(range(33, 127)) + list(range(161, 255)))
        expected = [
            "\t".join(self.headers_with_extras),
            f'S1.12.ribosomal_protein_S12_S23		CGTGGTGTCTGCACCCGGGTGTACACCACCACCNCGAAGAAGCCGAACTCGGCGTTGCGC	1	1.64	Root; d__Bacteria; p__Actinobacteria; c__Actinobacteria; o__Propionibacteriales; f__Nocardioidaceae; g__Aeromicrobium	{all_ascii_chars}	60	False	CGGGATGTAGGCAGTGACCTCCACGCCTGAGGAGAGCCGGACGCGTGCGACCTTGCGCAACGCCGAGTTCGGCTTCTTCGNGGTGGTGGTGTACACCCGGGTGCAGACACCACGGCGCTGGGGCGAACCCTTGAGCGCAGGGGTGTTGGTCT	[\'GCA_001426755.1\', \'GCA_900167475.1\']	diamond	80:GN>G',
            '']
        inseqs = inseqs = (
            f'>{all_ascii_chars}\n'
            f'CGGGATGTAGGCAGTGACCTCCACGCCTGAGGAGAGCCGGACGCGTGCGACCTTGCGCAACGCCGAGTTCGGCTTCTTCGGGTGGTGGTGTACACCCGGGTGCAGACACCACGGCGCTGGGGCGAACCCTTGAGCGCAGGGGTGTTGGTCT\n'
        )
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()

            cmd = "{} pipe --long-reads {} --otu-table /dev/stdout --singlem-packages {} --output-extras --assignment-method diamond".format(
                path_to_script,
                n.name,
                os.path.join(path_to_data, 'S1.12.ribosomal_protein_S12_S23.gpkg.spkg'))
            self.assertEqualOtuTable(
                list([line.split("\t") for line in expected]),
                extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_no_assign_taxonomy_keeps_full_qseq(self):
        '''At one point, --no-assign-taxonomy caused the query sequence to be
        truncated, and the wrong coverage value to be reported.'''
        expected = [
            "\t".join(self.headers_with_extras),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	2	2.54		HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 seq2	60 60	True	ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAATAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA	None	no_assign_taxonomy	. .',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
>seq2
AAAAAAAAAAAAAAAAA
'''
        inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
AAAAAAAAAAAAAAAAA
>seq2
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAATAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
''' # reverse complement of the forward, so should collapse.
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs_reverse)
                n2.flush()

                cmd = "{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --reverse {} --output-extras --no-assign-taxonomy".format(
                    path_to_script,
                    n.name,
                    os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'),
                    n2.name)
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    def test_context_window_no_assign_taxonomy(self):
        '''At one point, --no-assign-taxonomy caused the query sequence to be
        truncated, and the wrong coverage value to be reported.'''
        expected = [
            "\t".join(self.headers_with_extras),
            '4.11.22seqs		TTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTA	2	2.54		HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482:1-99,253 seq2:2-104,304	60 60	True	ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGA TCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAATAAAA	None	no_assign_taxonomy	. .',
            '']
        inseqs = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
ATTAACAGTAGCTGAAGTTACTGACTTACGTTCACAATTACGTGAAGCTGGTGTTGAGTATAAAGTATACAAAAACACTATGGTACGTCGTGCAGCTGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
>seq2
AAAAAAAAAAAAAAAAA
'''
        inseqs_reverse = '''>HWI-ST1243:156:D1K83ACXX:7:1106:18671:79482 1:N:0:TAAGGCGACTAAGCCT
AAAAAAAAAAAAAAAAA
>seq2
TTCAGCTGCACGACGTACCATAGTGTTTTTGTATACTTTATACTCAACACCAGCTTCACGTAATTGTGAACGTAAGTCAGTAACTTCAGCTACTGTTAATAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
''' # reverse complement of the forward, so should collapse.
        with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n:
            n.write(inseqs)
            n.flush()
            with tempfile.NamedTemporaryFile(mode='w',suffix='.fa') as n2:
                n2.write(inseqs_reverse)
                n2.flush()

                cmd = "{} pipe --sequences {} --otu-table /dev/stdout --singlem-packages {} --reverse {} --output-extras --no-assign-taxonomy  --context-window 5".format(
                    path_to_script,
                    n.name,
                    os.path.join(path_to_data,'4.11.22seqs.gpkg.spkg'),
                    n2.name)
                self.assertEqualOtuTable(
                    list([line.split("\t") for line in expected]),
                    extern.run(cmd).replace(os.path.basename(n.name).replace('.fa',''),''))

    @staticmethod
    def _mate_readset(names):
        return SimpleNamespace(unknown_sequences=[SimpleNamespace(name=n) for n in names])

    @staticmethod
    def _mate_readset_names(readset):
        return [u.name for u in readset.unknown_sequences]

    def test_mate_removal_same_prefilter_suffix_counted_once(self):
        pair = [self._mate_readset(['r1••rplB']), self._mate_readset(['r1••rplB'])]
        SearchPipe._remove_reverse_reads_detected_in_forward(pair)
        self.assertEqual(['r1••rplB'], self._mate_readset_names(pair[0]))
        self.assertEqual([], self._mate_readset_names(pair[1]))

    def test_mate_removal_different_prefilter_suffix_counted_once(self):
        # Reference sequences without a '<marker>~' prefix give each mate the
        # ID of its own best prefilter hit.
        pair = [self._mate_readset(['r1••GB_GCA_000001.1']), self._mate_readset(['r1••GB_GCA_000002.1'])]
        SearchPipe._remove_reverse_reads_detected_in_forward(pair)
        self.assertEqual(['r1••GB_GCA_000001.1'], self._mate_readset_names(pair[0]))
        self.assertEqual([], self._mate_readset_names(pair[1]))

    def test_mate_removal_without_prefilter_suffix_counted_once(self):
        pair = [self._mate_readset(['r1']), self._mate_readset(['r1'])]
        SearchPipe._remove_reverse_reads_detected_in_forward(pair)
        self.assertEqual([], self._mate_readset_names(pair[1]))

    def test_mate_removal_reverse_only_reads_kept(self):
        pair = [self._mate_readset(['r1••a']), self._mate_readset(['r1••b', 'r2••a', 'r3'])]
        SearchPipe._remove_reverse_reads_detected_in_forward(pair)
        self.assertEqual(['r1••a'], self._mate_readset_names(pair[0]))
        self.assertEqual(['r2••a', 'r3'], self._mate_readset_names(pair[1]))

    def test_mate_removal_read_name_prefix_is_not_a_match(self):
        pair = [self._mate_readset(['r1••a']), self._mate_readset(['r10••a'])]
        SearchPipe._remove_reverse_reads_detected_in_forward(pair)
        self.assertEqual(['r10••a'], self._mate_readset_names(pair[1]))


if __name__ == "__main__":
    unittest.main()
