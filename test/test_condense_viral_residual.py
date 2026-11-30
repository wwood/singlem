#!/usr/bin/env python3

# Tests of lyrebird condense --weebill-residual: viral profiling in which known phage
# come from a weebill k-mer profile and novel phage from the marker coverage those
# known phage do not explain.

import unittest
import os.path
import sys
import tempfile
import extern

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)), '..')] + sys.path
from singlem.archive_otu_table import ArchiveOtuTable
from singlem.condense import Condenser, WeebillHit, _canonical_species_key
from singlem.condense_viral_residual import ViralWeebillResidual
from singlem.taxonomy import QUERY_BASED_ASSIGNMENT_METHOD, DIAMOND_ASSIGNMENT_METHOD

LINEAGE_1 = 'Root; d__Viruses; p__P; c__C; o__O; f__F; g__G1'
LINEAGE_2 = 'Root; d__Viruses; p__P; c__C; o__O; f__F; g__G2'
SP_A = LINEAGE_1 + '; s__A'
SP_C = LINEAGE_1 + '; s__C'
SP_B = LINEAGE_2 + '; s__B'
MARKERS = ['g1', 'g2', 'g3']
AVG_GENES = 3


class FakeSpkg:
    def __init__(self, name):
        self.name = name

    def graftm_package_basename(self):
        return self.name

    def target_domains(self):
        return ['Viruses']


class FakeViralMetapackage:
    '''Just enough of a v6 Lyrebird metapackage for viral condense.'''
    version = 6

    def __init__(self, diamond_id_to_taxonomy=None):
        self.diamond_id_to_taxonomy = diamond_id_to_taxonomy or {}

    def avg_num_genes_per_species(self):
        return AVG_GENES

    def get_taxon_marker_counts(self, taxons):
        return {t: len(MARKERS) for t in taxons}

    def get_taxonomy_of_reads(self, ids):
        return {i: self.diamond_id_to_taxonomy[i] for i in ids}

    singlem_packages = [FakeSpkg(m) for m in MARKERS]


def _otu(marker, coverage, num_hits, best_hits, method=QUERY_BASED_ASSIGNMENT_METHOD, taxonomy=None):
    if taxonomy is None:
        taxonomy = best_hits[0] if len(best_hits) == 1 else LINEAGE_1
    return [marker, 'sample1', 'ACGT', num_hits, coverage, taxonomy, [], [], False, [], best_hits, method]


def _table(rows):
    otus = ArchiveOtuTable()
    otus.fields = ArchiveOtuTable.FIELDS_VERSION4
    otus.data = rows
    return otus


def _hits(*species_and_coverage):
    return {_canonical_species_key(s): WeebillHit(s.replace('Root; ', ''), c) for s, c in species_and_coverage}


def _profile(rows, weebill_hits, alpha=1.0, ceiling=2.0, metapackage=None):
    '''{taxonomy: coverage} of a viral residual condense, rounded to 2 decimals.'''
    markers = {m: ['Viruses'] for m in MARKERS}
    target_domains = {'Archaea': [], 'Bacteria': [], 'Eukaryota': [], 'Viruses': MARKERS}
    profile = Condenser()._condense_a_sample(
        'sample1', _table(rows), markers, target_domains, 0.1, 0.35, True, True,
        metapackage or FakeViralMetapackage(), False, True, weebill_hits=weebill_hits, alpha=alpha,
        weebill_residual=True, weebill_residual_ceiling=ceiling)
    return {'; '.join(n.get_taxonomy()): round(n.coverage, 2)
            for n in profile.breadth_first_iter() if round(n.coverage, 2) != 0}


class Tests(unittest.TestCase):
    maxDiff = None

    def test_known_phage_only(self):
        # A is at 5x by weebill, and its markers read 5x: it is fully explained,
        # reported at its weebill coverage, and nothing is left as novel.
        rows = [_otu(m, 5.0, 5, [SP_A]) for m in MARKERS]
        self.assertEqual({SP_A: 5.0}, _profile(rows, _hits((SP_A, 5.0))))

    def test_weebill_coverage_wins_over_marker_coverage(self):
        # Marker coverage of a known phage is noisy (here 3x-7x); the reported
        # coverage is weebill's genome-wide 5x.
        rows = [_otu('g1', 3.0, 3, [SP_A]), _otu('g2', 7.0, 7, [SP_A])]
        self.assertEqual({SP_A: 5.0}, _profile(rows, _hits((SP_A, 5.0))))

    def test_novel_phage_from_residual(self):
        # B is in the marker database but weebill did not see it, so its windows are
        # novelty in its genus, condensed over the average gene count (3): (4+4+0)/3.
        rows = [_otu(m, 5.0, 5, [SP_A]) for m in MARKERS] + \
            [_otu('g1', 4.0, 4, [SP_B]), _otu('g2', 4.0, 4, [SP_B])]
        profile = _profile(rows, _hits((SP_A, 5.0)))
        self.assertEqual(5.0, profile[SP_A])
        self.assertNotIn(SP_B, profile)
        self.assertEqual(2.67, profile[LINEAGE_2])

    def test_diamond_window_is_novel(self):
        # A genus-level DIAMOND assignment cannot be a weebill species' marker.
        metapackage = FakeViralMetapackage({'seqX': ['Root'] + [w.strip() for w in SP_B.split(';')[1:]]})
        rows = [_otu(m, 5.0, 5, [SP_A]) for m in MARKERS] + \
            [_otu('g3', 6.0, 6, [['seqX']], method=DIAMOND_ASSIGNMENT_METHOD, taxonomy=LINEAGE_2)]
        profile = _profile(rows, _hits((SP_A, 5.0)), metapackage=metapackage)
        self.assertEqual(5.0, profile[SP_A])
        self.assertEqual(2.0, profile[LINEAGE_2])

    def test_low_coverage_single_read_is_not_novel(self):
        # At 0.2x, a marker hit is a single read worth ~1.6x. That is what a 0.2x
        # phage looks like, not evidence of a second one.
        rows = [_otu('g1', 1.6, 1, [SP_A])]
        self.assertEqual({SP_A: 0.2}, _profile(rows, _hits((SP_A, 0.2))))

    def test_shared_gene_excess_is_novel(self):
        # g1 reads 50x on A, which is at 5x: far more than A can explain. The
        # excess comes from another phage sharing the gene, and stays as novelty
        # in A's genus. A at 5x with 1 read per 1x is ~5 reads expected; the Poisson
        # 0.999 quantile at 2 * 5 = 10 is 21 reads, so 29x is left over: 29/3.
        rows = [_otu('g1', 50.0, 50, [SP_A]), _otu('g2', 5.0, 5, [SP_A]), _otu('g3', 5.0, 5, [SP_A])]
        profile = _profile(rows, _hits((SP_A, 5.0)))
        self.assertEqual(5.0, profile[SP_A])
        self.assertEqual(9.67, profile[LINEAGE_1])

    def test_ceiling_controls_excess(self):
        rows = [_otu('g1', 50.0, 50, [SP_A]), _otu('g2', 5.0, 5, [SP_A]), _otu('g3', 5.0, 5, [SP_A])]
        self.assertEqual({SP_A: 5.0}, _profile(rows, _hits((SP_A, 5.0)), ceiling=10.0))

    def test_window_shared_by_two_weebill_species(self):
        # A window hitting both A and C is explained by the two together.
        rows = [_otu(m, 8.0, 8, [SP_A, SP_C]) for m in MARKERS]
        self.assertEqual({SP_A: 6.0, SP_C: 2.0}, _profile(rows, _hits((SP_A, 6.0), (SP_C, 2.0))))

    def test_weebill_only_phage(self):
        # Weebill sees A, which no marker hit.
        rows = [_otu(m, 4.0, 4, [SP_B]) for m in MARKERS]
        profile = _profile(rows, _hits((SP_A, 0.5)))
        self.assertEqual(0.5, profile[SP_A])
        self.assertEqual(4.0, profile[LINEAGE_2])

    def test_no_marker_otus(self):
        self.assertEqual({SP_A: 0.5}, _profile([], _hits((SP_A, 0.5))))

    def test_alpha_scales_weebill(self):
        rows = [_otu(m, 5.0, 5, [SP_A]) for m in MARKERS]
        self.assertEqual({SP_A: 5.0}, _profile(rows, _hits((SP_A, 2.5)), alpha=2.0))

    def test_estimate_alpha(self):
        # A reads a median of 6x on three unique markers where weebill says 3x.
        rows = [_otu('g1', 5.0, 5, [SP_A]), _otu('g2', 6.0, 6, [SP_A]), _otu('g3', 9.0, 9, [SP_A]),
                # Ambiguous between species, so not an anchor
                _otu('g1', 100.0, 100, [SP_A, SP_C])]
        self.assertEqual(2.0, ViralWeebillResidual.estimate_alpha(_table(rows), _hits((SP_A, 3.0))))
        # Too few markers to anchor on
        self.assertEqual(1.0, ViralWeebillResidual.estimate_alpha(_table(rows[:2]), _hits((SP_A, 3.0))))
        # Alpha is estimated when not given
        self.assertEqual({SP_A: 6.0}, _profile(rows[:3], _hits((SP_A, 3.0)), alpha=None))

    def test_subtract_residual_otus(self):
        known = ViralWeebillResidual.known_species(_hits((SP_A, 5.0)), 1.0)
        rows = [_otu('g1', 50.0, 50, [SP_A]), _otu('g2', 4.0, 4, [SP_B]), _otu('g3', 5.0, 5, [SP_A])]
        residual, explained = ViralWeebillResidual().subtract(_table(rows), known)
        self.assertAlmostEqual(26.0, explained)
        data = sorted(residual.data)
        self.assertEqual(2, len(data))
        self.assertEqual(['g1', 29.0, LINEAGE_1, ['Root;d__Viruses;p__P;c__C;o__O;f__F;g__G1'], DIAMOND_ASSIGNMENT_METHOD],
            [data[0][0], data[0][4], data[0][5], data[0][10], data[0][11]])
        self.assertEqual(['g2', 4.0, LINEAGE_2, ['Root;d__Viruses;p__P;c__C;o__O;f__F;g__G2'], DIAMOND_ASSIGNMENT_METHOD],
            [data[1][0], data[1][4], data[1][5], data[1][10], data[1][11]])
        # The original OTUs are untouched
        self.assertEqual(SP_A, rows[0][5])

    def test_viral_injection_without_residual(self):
        # Without --weebill-residual, the standard viral condense runs and weebill-only
        # phage are injected, drawing down their genus' unresolved coverage.
        rows = [_otu(m, 4.0, 4, [SP_B]) for m in MARKERS]
        markers = {m: ['Viruses'] for m in MARKERS}
        target_domains = {'Archaea': [], 'Bacteria': [], 'Eukaryota': [], 'Viruses': MARKERS}
        profile = Condenser()._condense_a_sample(
            'sample1', _table(rows), markers, target_domains, 0.1, 0.35, True, True,
            FakeViralMetapackage(), False, True, weebill_hits=_hits((SP_A, 0.5)), alpha=1.0)
        coverages = {'; '.join(n.get_taxonomy()): round(n.coverage, 2)
                     for n in profile.breadth_first_iter() if round(n.coverage, 2) != 0}
        self.assertEqual({SP_A: 0.5, SP_B: 4.0}, coverages)

    def test_residual_requires_viral_mode_and_profile(self):
        from singlem.otu_table_collection import StreamingOtuTableCollection
        for kwargs, message in [
                ({'viral_mode': True}, 'requires a weebill profile'),
                ({'weebill_profile': 'x.tsv'}, 'only supported in viral'),
            ]:
            with self.assertRaisesRegex(Exception, message):
                list(Condenser()._condense_to_otu_table(
                    FakeViralMetapackage(), input_streaming_otu_table=StreamingOtuTableCollection(),
                    weebill_residual=True, **kwargs))

    def test_cmdline_requires_weebill_profile(self):
        with tempfile.NamedTemporaryFile(suffix='.json') as f:
            with self.assertRaises(extern.ExternCalledProcessError) as e:
                extern.run("lyrebird condense --input-archive-otu-tables {} --weebill-residual -p /dev/null "
                    "--metapackage {}".format(f.name, os.path.join(
                        os.path.dirname(os.path.realpath(__file__)), 'data', '4.11.22seqs.gpkg.spkg.smpkg')))
            self.assertIn('requires a weebill profile', str(e.exception))


if __name__ == "__main__":
    unittest.main()
