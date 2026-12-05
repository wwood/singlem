'''Viral (Lyrebird) profiling with a weebill k-mer profile, by subtraction.

The joint SingleM + weebill deconvolution cannot be used for phage: it caps the novel
coverage of each domain at the total its universal single-copy markers imply, and phage
have no universal markers, so there is no total to cap against. This module avoids
needing one. It asks, of each marker window, how much of its coverage the phage weebill
detected fail to explain, rather than how much phage there is in all:

1. Each weebill species s is taken at its genome-wide coverage c_s = alpha * e_s.
2. A window whose equal-best hits include a weebill species is that species' marker.
   Its coverage is attributed to the weebill species it hits (shared in proportion to
   c_s when it hits several), up to what c_s can plausibly put on that marker: a
   Poisson upper quantile of the reads expected at `ceiling` times c_s, so that the
   one or two reads a low-coverage phage leaves on a marker are not mistaken for
   novelty, while a gene shared at high coverage with an unknown phage is.
3. Everything else -- windows matching no weebill species, and the excess on those
   that do -- is the residual: marker signal from phage weebill cannot see. Its
   species-level assignments are dropped to genus, since a database species weebill
   did not report is taken to be absent (weebill being the more sensitive of the two
   for known genomes), so a window matching it is evidence of a relative in its genus.
4. The residual is condensed by the standard viral algorithm (genus EM, then trimmed
   means padded to the average gene count per species), and the weebill species are
   added to that tree as leaves at c_s.

No community total is needed: the known phage come from k-mers, and each piece of
novel coverage is anchored to the markers that saw it.'''

import logging

from .archive_otu_table import ArchiveOtuTable
from .taxonomy import QUERY_BASED_ASSIGNMENT_METHOD, DIAMOND_ASSIGNMENT_METHOD

DEFAULT_RESIDUAL_CEILING = 2.0
# Chance that a marker carries more reads than its weebill species explains when no
# other phage contributes to it. Small, because each false call becomes novelty.
DEFAULT_RESIDUAL_FALSE_POSITIVE_RATE = 1e-3
# Minimum number of distinct markers a weebill species must be uniquely detected on to
# serve as an anchor when estimating alpha for an Eff_cov profile.
ALPHA_ANCHOR_MIN_MARKERS = 3

# Number of ranks, including Root, in a genus-level taxonomy.
_GENUS_DEPTH = 7


def _canonical_key(taxon_string):
    parts = [p.strip() for p in taxon_string.split(';')]
    return ';'.join([p for p in parts if p != '' and p != 'Root'])


def _wordnode_array(taxon_string):
    parts = [p.strip() for p in taxon_string.split(';')]
    return ['Root'] + [p for p in parts if p != '' and p != 'Root']


class KnownViralSpecies:
    def __init__(self, key, word_array, coverage):
        self.key = key
        self.word_array = word_array  # ['Root', 'd__..', .., 's__..']
        self.coverage = coverage  # In SingleM coverage units, i.e. alpha * weebill coverage


class ViralWeebillResidual:
    def __init__(self, ceiling=DEFAULT_RESIDUAL_CEILING,
                 false_positive_rate=DEFAULT_RESIDUAL_FALSE_POSITIVE_RATE):
        if ceiling <= 0:
            raise Exception("The weebill residual ceiling must be positive, found {}".format(ceiling))
        self.ceiling = ceiling
        self.false_positive_rate = false_positive_rate

    @staticmethod
    def estimate_alpha(sample_otus, weebill_hits, min_markers=ALPHA_ANCHOR_MIN_MARKERS):
        '''Scale from weebill coverage to SingleM coverage, for a profile that is not
        already on SingleM's scale (Eff_cov rather than weebill -u's True_cov). Over
        species weebill detected and that windows resolve to alone on at least
        min_markers markers, the median of (median per-marker coverage / weebill
        coverage). 1 if no species qualifies. Like the joint mode's anchor it is biased
        upwards at low coverage, where only markers that happened to be hit are seen.'''
        per_species_marker = {}
        for otu in sample_otus:
            if otu.taxonomy_assignment_method() != QUERY_BASED_ASSIGNMENT_METHOD:
                continue
            best_hits = otu.equal_best_hit_taxonomies()
            if best_hits is None or len(best_hits) != 1:
                continue
            key = _canonical_key(best_hits[0])
            if key not in weebill_hits:
                continue
            markers = per_species_marker.setdefault(key, {})
            markers[otu.marker] = markers.get(otu.marker, 0.0) + otu.coverage

        ratios = []
        for key, markers in per_species_marker.items():
            eff_cov = weebill_hits[key].eff_cov
            if len(markers) >= min_markers and eff_cov > 0:
                coverages = sorted(markers.values())
                ratios.append(_median(coverages) / eff_cov)
        if len(ratios) == 0:
            logging.info("No weebill species is uniquely detected on >= {} markers, so alpha defaults to 1".format(
                min_markers))
            return 1.0
        alpha = _median(sorted(ratios))
        logging.info("Estimated alpha={:.4f} from {} weebill species detected on their markers".format(
            alpha, len(ratios)))
        return alpha

    @staticmethod
    def known_species(weebill_hits, alpha):
        '''{canonical key: KnownViralSpecies} of the weebill hits with a species rank
        and positive coverage.'''
        known = {}
        for key, hit in weebill_hits.items():
            coverage = alpha * hit.eff_cov
            word_array = _wordnode_array(hit.taxonomy)
            if coverage <= 0:
                continue
            if len(word_array) < 2 or not word_array[-1].startswith('s__'):
                logging.debug("Skipping weebill taxon without a species rank: {}".format(hit.taxonomy))
                continue
            known[key] = KnownViralSpecies(key, word_array, coverage)
        return known

    def subtract(self, sample_otus, known):
        '''Return (residual, explained_coverage): an ArchiveOtuTable of the coverage
        the known species do not explain, every taxonomy in it at genus level or
        above and every OTU marked as DIAMOND-assigned so that the genus EM spreads
        it across its candidate genera, and the total coverage attributed to known
        species. DIAMOND equal-best hits must already be taxon strings
        (Condenser._convert_diamond_best_hit_ids_to_taxonomies).'''
        from scipy.stats import poisson

        otus = list(sample_otus)

        # Share each window among the known species it hits, in proportion to their
        # coverage.
        otu_shares = []  # per OTU: list of (key, share)
        group_coverage = {}  # (marker, key) -> coverage attributable before the ceiling
        group_reads = {}
        for otu in otus:
            shares = []
            best_hits = otu.equal_best_hit_taxonomies()
            if otu.taxonomy_assignment_method() == QUERY_BASED_ASSIGNMENT_METHOD and best_hits:
                hit_keys = sorted(set(_canonical_key(t) for t in best_hits if _canonical_key(t) in known))
                total = sum(known[k].coverage for k in hit_keys)
                for k in hit_keys:
                    share = known[k].coverage / total
                    shares.append((k, share))
                    group = (otu.marker, k)
                    group_coverage[group] = group_coverage.get(group, 0.0) + share * otu.coverage
                    group_reads[group] = group_reads.get(group, 0.0) + share * otu.count
            otu_shares.append(shares)

        # How much of each (marker, species) group the species can explain.
        explained_fraction = {}
        for group, observed_coverage in group_coverage.items():
            observed_reads = group_reads[group]
            if observed_reads <= 0 or observed_coverage <= 0:
                explained_fraction[group] = 1.0
                continue
            coverage_per_read = observed_coverage / observed_reads
            expected_reads = known[group[1]].coverage / coverage_per_read
            allowed_reads = poisson.ppf(1 - self.false_positive_rate, self.ceiling * expected_reads)
            explained_fraction[group] = min(1.0, allowed_reads / observed_reads)
            if explained_fraction[group] < 1.0:
                logging.debug("Marker {} carries {:.1f} reads on weebill species {}, more than the {:.0f} its "
                    "coverage of {:.2f} explains; the excess is treated as novel".format(
                        group[0], observed_reads, group[1], allowed_reads, known[group[1]].coverage))

        residual = ArchiveOtuTable()
        residual.fields = sample_otus.fields
        explained_total = 0.0
        num_excess_groups = sum(1 for f in explained_fraction.values() if f < 1.0)
        for otu, shares in zip(otus, otu_shares):
            explained = sum(share * otu.coverage * explained_fraction[(otu.marker, k)] for (k, share) in shares)
            explained_total += explained
            remaining = otu.coverage - explained
            if remaining <= 1e-9 * max(1.0, otu.coverage):
                continue
            residual.data.append(self._residual_otu_data(otu, remaining))

        logging.info("Weebill species explain {:.2f} of {:.2f} marker coverage; {} marker/species pairs carry "
            "more than their species explains. Residual of {:.2f} treated as novel".format(
                explained_total, sum(o.coverage for o in otus), num_excess_groups,
                sum(o[ArchiveOtuTable.COVERAGE_FIELD_INDEX] for o in residual.data)))
        return residual, explained_total

    @staticmethod
    def _residual_otu_data(otu, remaining):
        data = list(otu.data)
        fraction = remaining / otu.coverage
        data[ArchiveOtuTable.COVERAGE_FIELD_INDEX] = remaining
        data[3] = otu.count * fraction  # num_hits

        taxonomy = otu.taxonomy_array()
        data[ArchiveOtuTable.TAXONOMY_FIELD_INDEX] = '; '.join(taxonomy[:_GENUS_DEPTH])

        if otu.taxonomy_assignment_method() == QUERY_BASED_ASSIGNMENT_METHOD:
            best_hits = otu.equal_best_hit_taxonomies()
            genera = set()
            for hit in (best_hits or []):
                words = _wordnode_array(hit)
                genera.add(';'.join(words[:_GENUS_DEPTH]))
            if len(genera) == 0:
                genera.add(';'.join(taxonomy[:_GENUS_DEPTH]))
            data[ArchiveOtuTable.EQUAL_BEST_HIT_TAXONOMIES_INDEX] = sorted(genera)
            data[ArchiveOtuTable.TAXONOMY_ASSIGNMENT_METHOD_INDEX] = DIAMOND_ASSIGNMENT_METHOD
        return data


def _median(sorted_values):
    n = len(sorted_values)
    mid = n // 2
    if n % 2 == 1:
        return sorted_values[mid]
    return (sorted_values[mid - 1] + sorted_values[mid]) / 2
