import logging

import numpy as np

from .condense import (
    WordNode,
    CondensedCommunityProfile,
    DEFAULT_TRIM_PERCENT,
    _canonical_species_key,
    _gtdb_string_to_wordnode_array,
    _tmean,
)


def _is_species_string(taxonomy):
    '''True if the taxonomy string resolves to species level (last rank s__).'''
    key = _canonical_species_key(taxonomy)
    if key == '':
        return False
    return key.split(';')[-1].startswith('s__')


class JointDeconvolver:
    '''Joint SingleM + weebill taxonomic profiling by penalised, weighted,
    non-negative least-squares deconvolution.

    Replaces condense's heuristic EM + trimmed-mean tree-condense with a single
    optimisation per sample:

        minimise_{a>=0}  || W^(1/2) (b - A a) ||_2^2  +  l1_penalty * sum(a)

    where a is genome-equivalent coverage over an augmented GTDB tree (one column
    per candidate species plus one "novel-at-clade" column per clade SingleM
    signal only resolves to). The observation blocks are the SingleM marker
    coverages (b = M a), the weebill effective coverages (b = alpha * a), and
    high-weight zero rows for DB-candidate species weebill did not report. alpha is
    fit by variable projection; SingleM rows are robustified by IRLS.'''

    def solve(self, sample, sample_otus, weebill_hits, domain_marker_counts=None, alpha=None,
              l1_penalty=1.0, absence_weight=100.0, weebill_weight=150.0, min_markers=3,
              max_outer_iterations=25, tolerance=1e-4, prune_below=0.05,
              min_singlem_coverage=0.35, robust_coverage_floor=1.0, robust_min_weight=1e-3,
              alpha_min_coverage=0.1, coherence_weight=1000.0, weebill_ceiling=1.5,
              adaptive_weebill_weight=False, weebill_weight_max_multiplier=100.0,
              pin_weebill_species=False, domain_coverage_estimates=None,
              novel_budget_weight=1000.0,
              trim_percent=DEFAULT_TRIM_PERCENT / 100.0):
        try:
            from scipy.optimize import minimize
            from scipy.sparse import csr_matrix
        except ImportError:
            raise Exception("condense --joint requires scipy, which could not be imported")

        columns, singlem_rows, observed_markers, unique_markers, unique_marker_coverage, \
            rollup_per_marker = self._build_columns_and_singlem_rows(sample_otus, weebill_hits, min_markers)
        if len(columns) == 0:
            logging.warning("Sample {}: no SingleM or weebill taxa to deconvolve".format(sample))
            return CondensedCommunityProfile(sample, WordNode(None, 'Root'))

        # The problem is set up and solved again each time low-coverage columns are
        # moved up the tree (see below), since moving changes the columns and rows.
        moved_columns = set()
        while True:
            # Rows whose every column is fixed to zero (by the identifiability floor,
            # pinning, or an earlier move) cannot be explained by anything, so their
            # coverage would be lost from the profile. Settle them up the tree first.
            singlem_rows, rollup_per_marker = self._settle_orphan_rows(
                sample, columns, singlem_rows, weebill_hits, moved_columns, observed_markers,
                unique_markers, unique_marker_coverage, rollup_per_marker, min_markers,
                pin_weebill_species)
            num_columns = len(columns)
            observed_marker_count = [len(observed_markers.get(i, ())) for i in range(num_columns)]
            unique_marker_count = [len(unique_markers.get(i, ())) for i in range(num_columns)]

            # Marker-count normalisation: each column's coverage is averaged over its
            # taxon's full single-copy marker complement, so a column observed on only
            # a few markers is penalised toward zero by its unobserved markers (the
            # zero-padding the trimmed-mean condense applies). padding_weight[c] is the
            # number of unobserved markers for column c.
            domain_marker_counts = domain_marker_counts or {}
            padding_weight = np.zeros(num_columns)
            for idx, column in enumerate(columns):
                domain = column.key.split(';')[0].replace('d__', '')
                expected = domain_marker_counts.get(domain, observed_marker_count[idx])
                padding_weight[idx] = max(0.0, float(expected) - observed_marker_count[idx])

            # SingleM design matrix M (coefficients all 1) and target b_M.
            row_idx, col_idx = [], []
            b_singlem = np.empty(len(singlem_rows), dtype=float)
            for r, (cols, coverage, _) in enumerate(singlem_rows):
                b_singlem[r] = coverage
                for c in cols:
                    row_idx.append(r)
                    col_idx.append(c)
            num_singlem = len(singlem_rows)
            if num_singlem > 0:
                M = csr_matrix((np.ones(len(row_idx)), (row_idx, col_idx)),
                               shape=(num_singlem, num_columns))
                Mt = M.transpose().tocsr()
            else:
                M = Mt = None

            # Weebill presence rows (coefficient alpha) and absence rows (zero target).
            weebill_col, weebill_eff, absence_col = [], [], []
            for idx, column in enumerate(columns):
                if column.kind != 'species':
                    continue
                hit = weebill_hits.get(column.key)
                if hit is not None:
                    weebill_col.append(idx)
                    weebill_eff.append(hit.eff_cov)
                else:
                    absence_col.append(idx)
            weebill_col = np.array(weebill_col, dtype=int)
            weebill_eff = np.array(weebill_eff, dtype=float)
            # weebill_w (per-species deference weight) is set below, after alpha is anchored,
            # so the adaptive path can compare each species' marker coverage to weebill's.
            absence_col = np.array(absence_col, dtype=int)

            centres = self._column_marker_centres(columns, unique_marker_coverage, num_columns, min_markers)
            # A rolled-up novel placement is held to the zero-padded trimmed mean of its
            # per-marker coverage over its domain's full marker complement -- the same summary
            # the standard condense computes for a taxon. A placement seen on nearly its whole
            # complement (coherent novelty) keeps its coverage; one seen on a handful of
            # markers (a misassignment sink) is padded with zeros toward its noise floor and
            # the spikes are trimmed, so it cannot inflate into fabricated novelty.
            for placement, per_marker_coverages in rollup_per_marker.items():
                domain = columns[placement].key.split(';')[0].replace('d__', '')
                total = max(domain_marker_counts.get(domain, len(per_marker_coverages)),
                            len(per_marker_coverages))
                padded = per_marker_coverages + [0.0] * (total - len(per_marker_coverages))
                ceiling = _tmean(padded, trim_percent) if trim_percent > 0 else sum(padded) / total
                centres[placement] = min(centres[placement], ceiling)

            # Alpha, the scale between weebill's coverage units and SingleM's, is anchored to
            # the species' unambiguous marker coverages -- evidence that does not depend on
            # the fit. Estimating it from the fitted coverages instead is degenerate as soon
            # as the model defers to weebill: the fit then sits at a = e/alpha, which satisfies
            # the weebill rows for *any* alpha, so alpha is pinned only by whatever weight the
            # SingleM rows still carry, and it drifts. Alpha drifting is not a cosmetic
            # problem: the weebill-supported species are placed on weebill's scale while the
            # novel columns, which weebill cannot see, stay on SingleM's, and a profile whose
            # taxa are on two different scales has the wrong composition even when every
            # individual coverage looks plausible.
            if alpha is None:
                current_alpha = 1.0
                fit_alpha = len(weebill_col) > 0
                # Any unambiguous marker will do to anchor the scale, so this does not wait
                # for the min_markers the coherence ceiling insists on: a noisy anchor from
                # one marker is worth more than an alpha free to drift.
                ratios = []
                for i, c in enumerate(weebill_col):
                    markers = unique_marker_coverage.get(int(c))
                    if not markers:
                        continue
                    singlem_coverage = float(np.median(list(markers.values())))
                    if singlem_coverage > 0:
                        ratios.append(weebill_eff[i] / singlem_coverage)
                if len(ratios) > 0:
                    current_alpha = float(np.median(ratios))
                    fit_alpha = False
                    logging.info("Anchored alpha={:.4f} to the unambiguous marker coverage of {} "
                                 "weebill species".format(current_alpha, len(ratios)))
            else:
                current_alpha = float(alpha)
                fit_alpha = False

            # Deferring to weebill is a ceiling, not just a quadratic pull. The weebill rows are
            # a squared penalty on an absolute residual, so a species can be dragged far
            # above weebill's value whenever enough SingleM rows want it there: in known50,
            # weebill puts S. sp900091845 at 0.19x (it is truly absent) and the model gave it
            # 14x, because thirty Streptomyces rows carrying ~1000x each outvote one weebill
            # row, and the novel column that should have taken the coverage is priced out of
            # the row by the padding ridge. A rare species then becomes the cheapest sink in
            # its genus. Weebill's effective coverage is a fixed multiple of the truth to
            # within a few percent over a 300-fold range, so a species it reports has no
            # business sitting far above e/alpha, and the one-sided coherence ceiling already
            # in the objective is the natural place to say so. Slack is allowed because weebill
            # is biased upward near its detection limit and falls back to an integer k-mer
            # multiplicity at high coverage; the ceiling is meant to stop a species absorbing
            # a clade's ambiguous coverage, not to pin it to weebill's third decimal place.
            for i, c in enumerate(weebill_col):
                centres[c] = min(centres[c], weebill_ceiling * weebill_eff[i] / current_alpha)

            # Adaptive per-species deference. The fixed weebill_weight is a compromise: raise
            # it and the fit tracks weebill's precise genome-wide coverage, which is right when
            # weebill names the organism that was actually sequenced (a known species); lower
            # it and SingleM's markers can overrule weebill, which is right when weebill has
            # matched a diverged strain to the wrong database representative. Neither is
            # right everywhere, but the sample says which case each species is in: a species
            # whose own unambiguous markers read the coverage weebill implies (weebill_eff/alpha)
            # is corroborated, and one whose markers disagree is where weebill and SingleM
            # genuinely conflict. Alpha is the community-median of exactly this ratio, so
            # agreement is measured against it for free. The multiplier only ever raises the
            # weight above the base -- a disagreeing species keeps the base weight that the
            # novel-strain benchmarks are tuned for, while a corroborated one is trusted up
            # to weebill_weight_max_multiplier times as much. Species with no unambiguous
            # markers (including weebill-only injections) have no independent evidence and keep
            # the base weight.
            weebill_w = np.full(len(weebill_col), float(weebill_weight))
            if adaptive_weebill_weight and len(weebill_col) > 0 and current_alpha > 0:
                for i, c in enumerate(weebill_col):
                    markers = unique_marker_coverage.get(int(c))
                    if not markers:
                        continue
                    observed = float(np.median(list(markers.values())))
                    predicted = weebill_eff[i] / current_alpha
                    lo, hi = min(observed, predicted), max(observed, predicted)
                    if hi < robust_coverage_floor:
                        continue  # both near zero; no informative ratio
                    agreement = lo / hi if hi > 0 else 0.0  # in [0, 1]; 1 == exact match
                    weebill_w[i] = float(weebill_weight) * (1.0 + (weebill_weight_max_multiplier - 1.0) * agreement)
                logging.info("Adaptive weebill weight over {} species: multiplier median {:.1f}, max {:.1f}".format(
                    len(weebill_w), float(np.median(weebill_w / weebill_weight)), float(np.max(weebill_w / weebill_weight))))

            logging.info("Joint deconvolution of sample {}: {} columns ({} weebill species, {} SingleM-only "
                "candidates), {} SingleM rows".format(sample, num_columns, len(weebill_col), len(absence_col), num_singlem))

            # Identifiability floor: a taxon with no weebill support must be uniquely
            # resolved by at least min_markers markers, otherwise its coverage is
            # fixed to zero. This suppresses false positives that ride on a single
            # uniquely-assigned marker amid windows shared with a weebill-supported
            # neighbour. Weebill-detected species (including weebill-only injections) are
            # exempt, since weebill itself provides the evidence.
            #
            # Novel columns are held to the same floor. Nothing else constrains them --
            # they have no weebill observation to answer to and no absence row -- so a novel
            # column is the cheapest place in the model for coverage that the species
            # columns cannot explain, and one that no read resolved to will still collect
            # whatever is left over. Requiring reads that resolve to the clade and no
            # deeper is what earns it a coverage.
            weebill_columns = set(int(c) for c in weebill_col)
            bounds = [(0.0, None)] * num_columns
            num_fixed = 0
            if min_markers > 0:
                for j, column in enumerate(columns):
                    if j not in weebill_columns and unique_marker_count[j] < min_markers:
                        bounds[j] = (0.0, 0.0)
                        num_fixed += 1
            if num_fixed > 0:
                logging.info("Fixed {} weebill-unsupported columns to zero (< {} unique markers)".format(
                    num_fixed, min_markers))
            # A column whose coverage was moved up the tree has no rows left; keep it at zero.
            for j in moved_columns:
                bounds[j] = (0.0, 0.0)

            # Pinning: species-level assignments come from weebill alone. Each weebill-supported
            # species is fixed at e/alpha and every DB species weebill did not report is fixed
            # at zero, leaving only the novel (clade) columns free. The SingleM rows are
            # deliberately kept: with the species terms held by equality bounds, each row
            # becomes an observation of its novel columns against whatever coverage the
            # pinned species cannot explain, so higher ranks stay on SingleM's evidence.
            #
            # The padding ridge and the coherence ceiling are lifted off the pinned columns.
            # Both exist to argue a species down toward what its own markers support, and
            # under a pin there is nothing left to argue with -- the padding ridge in
            # particular is what under-calls a species at 0.2x, where most of its markers go
            # unsequenced and it is charged for every one of them.
            pinned_columns = set()
            if pin_weebill_species and len(weebill_col) > 0:
                if current_alpha <= 0:
                    raise Exception("Cannot pin weebill species with alpha={}".format(current_alpha))
                fit_alpha = False  # degenerate: the fit sits at e/alpha for any alpha
                pinned_values = weebill_eff / current_alpha
                for i, c in enumerate(weebill_col):
                    value = float(pinned_values[i])
                    bounds[c] = (value, value)
                    padding_weight[c] = 0.0
                    centres[c] = np.inf
                    pinned_columns.add(int(c))
                for c in absence_col:
                    bounds[int(c)] = (0.0, 0.0)
                logging.info("Pinned {} weebill species to their own coverage ({:.2f}x total) and "
                    "fixed {} unreported DB species to zero".format(
                        len(weebill_col), float(np.sum(pinned_values)), len(absence_col)))

            # Novel budget. Each domain's community coverage is estimated from the markers
            # alone (see Condenser._domain_coverage_estimates); what weebill's species in that
            # domain do not account for is the most its novel columns can honestly claim.
            # Applied as a one-sided ceiling on the domain's novel total, never as an
            # allocation to be spent: on cami2 weebill detects only 647x where the markers see
            # 1173x, and handing that 526x shortfall to novel columns would book a detection
            # failure as novelty. As a ceiling it simply does not bind there, while on
            # communities that are wholly known -- where weebill's species already meet or
            # exceed the marker total -- the budget is zero and the novel columns, which
            # currently fabricate 60-70x of lineages that are not present, are shut off.
            novel_budget_groups = []
            if domain_coverage_estimates:
                novel_by_domain = {}
                for j, column in enumerate(columns):
                    if column.kind != 'novel':
                        continue
                    domain = column.key.split(';')[0].replace('d__', '')
                    novel_by_domain.setdefault(domain, []).append(j)
                weebill_by_domain = {}
                for i, c in enumerate(weebill_col):
                    domain = columns[int(c)].key.split(';')[0].replace('d__', '')
                    weebill_by_domain[domain] = weebill_by_domain.get(domain, 0.0) + \
                        float(weebill_eff[i]) / current_alpha
                for domain, cols in sorted(novel_by_domain.items()):
                    estimate = domain_coverage_estimates.get(domain)
                    if estimate is None:
                        continue
                    budget = max(0.0, float(estimate) - weebill_by_domain.get(domain, 0.0))
                    novel_budget_groups.append((np.array(cols, dtype=int), budget))
                    logging.info("Novel budget for {}: {:.2f}x (markers {:.2f}x - weebill species "
                        "{:.2f}x) over {} novel columns".format(
                            domain, budget, float(estimate), weebill_by_domain.get(domain, 0.0), len(cols)))

            a = np.zeros(num_columns)
            for c in pinned_columns:
                a[c] = bounds[c][0]
            singlem_weights = np.ones(num_singlem)

            def optimise(current_a, current_alpha, singlem_weights):
                """Optimise once for the currently permitted candidate columns."""
                a = current_a
                def objective(x):
                    f = 0.0
                    g = np.zeros(num_columns)
                    if num_singlem > 0:
                        residual = b_singlem - M.dot(x)
                        weighted_residual = singlem_weights * residual
                        f += float(np.dot(weighted_residual, residual))
                        g += -2.0 * Mt.dot(weighted_residual)
                    if len(weebill_col) > 0 and current_alpha > 0:
                        # The residual is taken in SingleM's units, (e/alpha - a), not
                        # weebill's, (e - alpha*a). The two differ by a factor of alpha^2 in the
                        # objective, which is to say weebill_weight -- how far the model is
                        # willing to be moved off its markers by weebill -- would otherwise be
                        # scaled by the very calibration constant it is meant to be
                        # independent of. That coupling is what makes a mis-estimated alpha
                        # so much worse than a wrong scale: it also quietly changes how much
                        # weebill is trusted, and in the direction that hurts, since alpha is
                        # underestimated precisely at the low coverages where SingleM's
                        # markers are least informative and weebill should be deferred to most.
                        # In these units weebill's leverage against the marker block is
                        # weebill_weight versus the domain's marker count, whatever alpha is.
                        a_weebill = x[weebill_col]
                        residual_weebill = weebill_eff / current_alpha - a_weebill
                        f += float(np.dot(weebill_w, residual_weebill * residual_weebill))
                        np.add.at(g, weebill_col, -2.0 * weebill_w * residual_weebill)
                    if len(absence_col) > 0:
                        a_absent = x[absence_col]
                        f += absence_weight * float(np.dot(a_absent, a_absent))
                        np.add.at(g, absence_col, 2.0 * absence_weight * a_absent)
                    # Marker-count normalisation (zero-padding of unobserved markers).
                    f += float(np.dot(padding_weight, x * x))
                    g += 2.0 * padding_weight * x
                    # Marker coherence: a taxon's coverage may not exceed what its own
                    # markers agree on. Coverage is near-uniform across a genome's
                    # single-copy markers, so a column whose markers mostly read 3x is a
                    # 3x organism even if two of them read 1100x -- those two are being
                    # fed by something else that shares the window. Least squares is a
                    # mean, so without this the two spikes carry the column away, and the
                    # row weighting cannot see it: judged against the whole sample, 1100x
                    # is merely abundant, and it is only against the column's *own* other
                    # markers that it is absurd. One-sided, because a column sitting below
                    # its markers' centre is the weebill and absence terms doing their job.
                    excess = np.maximum(x - centres, 0.0)
                    f += coherence_weight * float(np.dot(excess, excess))
                    g += 2.0 * coherence_weight * excess
                    # Novel budget: one-sided, on the domain's novel total rather than on any
                    # single column, because the budget is a statement about how much novelty
                    # the domain can contain and not about which clade holds it.
                    for cols, budget in novel_budget_groups:
                        over = float(np.sum(x[cols])) - budget
                        if over > 0.0:
                            f += novel_budget_weight * over * over
                            g[cols] += 2.0 * novel_budget_weight * over
                    f += l1_penalty * float(np.sum(x))
                    g += l1_penalty
                    return f, g

                for outer in range(max_outer_iterations):
                    result = minimize(objective, a, jac=True, method='L-BFGS-B', bounds=bounds)
                    new_a = np.maximum(result.x, 0.0)

                    # Alpha update: the median of the per-species coverage ratios, not a
                    # least-squares projection. Least squares weights each species by its
                    # coverage squared, so the single most abundant species sets alpha
                    # almost alone -- and if that species is over-fit (ambiguous coverage
                    # in a clade has to land somewhere), alpha falls to accommodate it,
                    # which loosens the weebill constraint on every other species and lets
                    # the over-fit grow. The median of ratios is scale-invariant and
                    # cannot be moved by one species, so alpha stays a calibration
                    # between weebill's and SingleM's coverage units rather than becoming a
                    # free parameter that absorbs the model's mistakes.
                    new_alpha = current_alpha
                    if fit_alpha and len(weebill_col) > 0:
                        a_weebill = new_a[weebill_col]
                        usable = a_weebill > alpha_min_coverage
                        if np.any(usable):
                            new_alpha = float(np.median(weebill_eff[usable] / a_weebill[usable]))
                        if not np.isfinite(new_alpha) or new_alpha <= 0:
                            new_alpha = current_alpha

                    # IRLS reweighting of SingleM rows (bisquare on relative residuals).
                    if num_singlem > 0:
                        singlem_weights = self._bisquare_weights(
                            b_singlem - M.dot(new_a), b_singlem,
                            coverage_floor=robust_coverage_floor, min_weight=robust_min_weight)

                    converged = (np.max(np.abs(new_a - a)) < tolerance and abs(new_alpha - current_alpha) < tolerance)
                    a, current_alpha = new_a, new_alpha
                    if converged:
                        logging.debug("Joint deconvolution converged after {} iterations".format(outer + 1))
                        break
                return a, current_alpha, singlem_weights

            # Solve, then move the coverage of each SingleM-only column that falls below
            # min_singlem_coverage up the tree, as the standard condense does, and solve
            # again. Weebill-supported species are exempt: genome-wide evidence can support
            # them below SingleM's general taxon coverage threshold.
            a, current_alpha, singlem_weights = optimise(a, current_alpha, singlem_weights)
            low_columns = []
            if min_singlem_coverage is not None and min_singlem_coverage > 0:
                low_columns = [j for j in range(num_columns)
                               if j not in weebill_columns and bounds[j] != (0.0, 0.0)
                               and a[j] < min_singlem_coverage]
            if len(low_columns) == 0:
                break
            singlem_rows, rollup_per_marker, num_discarded = self._move_low_columns_up(
                low_columns, moved_columns, columns, singlem_rows, observed_markers,
                unique_markers, unique_marker_coverage, rollup_per_marker)
            logging.info("Moved {} SingleM-only candidates below {:.2f} coverage up the tree ({} at domain "
                "level discarded); re-optimising".format(
                    len(low_columns), min_singlem_coverage, num_discarded))

        logging.info("Joint deconvolution of sample {}: alpha={:.4f}, total coverage={:.2f}".format(
            sample, current_alpha, float(np.sum(a))))

        # Use the lower numerical/output floor only for weebill-supported species.
        # SingleM-only calls at any rank must satisfy the normal taxon threshold. A
        # pinned species is exempt from both: the profile is meant to reproduce weebill's
        # species assignments, and dropping the faintest of them would not.
        for j in range(num_columns):
            if j in pinned_columns:
                continue
            threshold = prune_below if j in weebill_columns else min_singlem_coverage
            if threshold is not None and a[j] < threshold:
                a[j] = 0.0

        # Stash the solution for diagnostics / testing.
        self.fitted_alpha = current_alpha
        self.columns = columns
        self.solution = a
        self.coverage_by_key = {column.key: cov for column, cov in zip(columns, a)}

        return self._build_profile(sample, columns, a)

    def _build_columns_and_singlem_rows(self, sample_otus, weebill_hits, min_markers=3):
        '''Return (columns, singlem_rows). columns is a list of _Column; each
        singlem row is (sorted_list_of_column_indices, coverage).

        A window resolving only to a clade (DIAMOND/genus hit, LCA-spanning query
        hit) loads onto that clade's novel leaf AND every candidate species within
        the clade, so the deconvolution can attribute a genus-resolved read to a
        known species that other evidence supports rather than double-counting it
        as novel.'''
        columns = []
        species_key_to_index = {}
        novel_key_to_index = {}

        def species_column(taxonomy):
            key = _canonical_species_key(taxonomy)
            if key not in species_key_to_index:
                species_key_to_index[key] = len(columns)
                columns.append(_Column('species', taxonomy, key))
            return species_key_to_index[key]

        def novel_column(taxonomy):
            key = _canonical_species_key(taxonomy)
            if key not in novel_key_to_index:
                novel_key_to_index[key] = len(columns)
                columns.append(_Column('novel', taxonomy, key))
            return novel_key_to_index[key]

        # markers observed per column: counted only from direct hits at the
        # column's own level (species-level for species columns, clade-level for
        # novel columns), so a species seen only via genus-level reads counts as
        # observed on zero of its own markers.
        observed_markers = {}  # column index -> set of markers
        unique_markers = {}    # column index -> set of markers resolving solely to it
        unique_marker_coverage = {}  # column index -> {marker: coverage} for those markers

        def observe(column_index, marker):
            observed_markers.setdefault(column_index, set()).add(marker)

        # Pass 1: create every column and record each OTU's resolved targets.
        otu_targets = []  # (marker, species_column_indices, clade_keys, coverage)
        for otu in sample_otus:
            best_hits = otu.equal_best_hit_taxonomies()
            if best_hits is None or len(best_hits) == 0:
                continue
            species_cols = set()
            clade_keys = set()
            for taxonomy in best_hits:
                if _is_species_string(taxonomy):
                    idx = species_column(taxonomy)
                    species_cols.add(idx)
                    observe(idx, otu.marker)
                else:
                    idx = novel_column(taxonomy)
                    observe(idx, otu.marker)
                    clade_keys.add(_canonical_species_key(taxonomy))
            # A window whose best hits tie across several species is not evidence
            # that one of those species is present: it resolves the read only to
            # their common ancestor. A novel organism in that clade produces
            # exactly this signature -- a tie spanning every DB species in the
            # clade -- and without a column for it the read must be attributed to
            # one of the known species (or, if none is admissible, dropped), so
            # novelty in a clade whose species are all in the DB is unrepresentable.
            # Load such windows onto the clade's novel column too, alongside the
            # tied species, and let the other evidence choose between them.
            # The novel column is added to this window's candidates directly rather
            # than as a clade key: a clade key expands to every species nested in
            # the clade, but a species-level tie already names the species the read
            # is compatible with, and the untied ones are positive evidence against.
            tie_column = None
            if len(species_cols) > 1 and len(clade_keys) == 0:
                lca = self._lowest_common_ancestor(best_hits)
                if lca is not None:
                    tie_column = novel_column(lca)
                    observe(tie_column, otu.marker)

            if len(species_cols) > 0 or len(clade_keys) > 0:
                otu_targets.append((otu.marker, species_cols, clade_keys, tie_column, otu.coverage))
            # A marker that resolves to a single taxon (one species, or one clade)
            # is unique evidence for it; ambiguous (shared) markers are not. Its
            # coverage is recorded too: these are the only observations that speak
            # about this taxon alone, so they are what the coherence ceiling is built
            # from.
            #
            # A species-level tie counts as unique evidence for the clade it ties
            # within. "Unique" must mean "nothing deeper than this taxon explains the
            # read", not "no other column appears in the row" -- and a window tied
            # across a genus's DB species is exactly the former: it resolves the read
            # to the genus and no further, which is what a clade-level hit is. The two
            # are the same observation reported differently, and which one SingleM emits
            # is an accident of how well the clade is sampled in the database. Withheld,
            # a novel organism whose windows always tie -- the common case in a genus
            # whose species are all in the DB, which is precisely where novelty is
            # hardest to see -- earns zero markers, is fixed to zero by the
            # identifiability floor before the optimiser runs, and its coverage vanishes
            # from the profile entirely rather than being misassigned.
            sole = None
            if len(species_cols) == 1 and len(clade_keys) == 0:
                sole = next(iter(species_cols))
            elif len(clade_keys) == 1 and len(species_cols) == 0:
                sole = novel_key_to_index[next(iter(clade_keys))]
            elif tie_column is not None:
                sole = tie_column
            if sole is not None:
                unique_markers.setdefault(sole, set()).add(otu.marker)
                coverages = unique_marker_coverage.setdefault(sole, {})
                coverages[otu.marker] = coverages.get(otu.marker, 0.0) + otu.coverage

        # Ensure every weebill-reported species has a column, even weebill-only ones. Sorted,
        # because column order must not depend on dict iteration order: the least-squares
        # problem has degenerate directions (a shared row cannot say which of its columns
        # owns the coverage), so a permutation of the columns moves where the optimiser
        # lands within them, and runs would not reproduce.
        for key in sorted(weebill_hits):
            hit = weebill_hits[key]
            if _is_species_string(hit.taxonomy):
                species_column(hit.taxonomy)

        # Map each clade key to the species columns nested within it.
        clade_to_species = {}
        for column_index, column in enumerate(columns):
            if column.kind != 'species':
                continue
            ranks = column.key.split(';')
            for depth in range(1, len(ranks)):
                clade_to_species.setdefault(';'.join(ranks[:depth]), []).append(column_index)

        # Pass 2: expand clade targets to novel leaf + nested species, and sum
        # the coverage of windows on the same marker resolving to the same
        # candidate set. Multiple windows of one marker (a genome's primary
        # window plus low-coverage error/fragment variants) are one measurement
        # of that marker's depth, not independent observations that would drag
        # the least-squares estimate down.
        aggregated = {}  # (marker, frozenset(cols)) -> summed coverage
        # Every window carrying a novel column is instead aggregated by (marker, clade),
        # unioning their candidate species. A clade may hold several novel organisms at
        # once, and each produces its own window on every marker -- a tie-set, a
        # clade-level hit, or a fragment. Left as separate rows they all assert the same
        # novel column, and least squares fits that column to the *mean* of the strains'
        # coverages when what the clade holds is their sum: a marker where twelve novel
        # strains each show 85x reads as twelve rows of 85x, so the column settles near
        # 85 instead of 1013, and the low fragment rows (1.6x) drag it down further,
        # since they too claim to measure the same thing. Merging restores additivity --
        # one row per marker, measuring the clade's whole novel coverage there, which is
        # exactly the per-marker total the trimmed-mean condense works from. A species
        # tied on this marker stays a candidate: if its window is one of those merged,
        # its coverage is part of the total the row observed.
        #
        # Markers on which each novel column's clade was actually resolved: some window
        # on that marker was tied across the clade, or hit it directly.
        clade_resolved_markers = {}
        for marker, species_cols, clade_keys, tie_column, coverage in otu_targets:
            if tie_column is not None:
                clade_resolved_markers.setdefault(tie_column, set()).add(marker)
            for clade_key in clade_keys:
                clade_resolved_markers.setdefault(novel_key_to_index[clade_key], set()).add(marker)

        clade_rows = {}  # (marker, novel column) -> [summed coverage, candidate columns]
        for marker, species_cols, clade_keys, tie_column, coverage in otu_targets:
            hidden = None
            novel_cols = set()
            if tie_column is not None:
                novel_cols.add(tie_column)
            else:
                hidden = self._hidden_novel_column(
                    species_cols, clade_keys, columns, novel_key_to_index,
                    marker, clade_resolved_markers)
                if hidden is not None:
                    novel_cols.add(hidden)
            for clade_key in clade_keys:
                novel_cols.add(novel_key_to_index[clade_key])

            if len(novel_cols) == 0:
                if len(species_cols) == 0:
                    continue
                key = (marker, frozenset(species_cols))
                aggregated[key] = aggregated.get(key, 0.0) + coverage
                continue

            cols = set(novel_cols)
            if hidden is not None:
                # This window is the species' own, and the coverage it observed is the
                # species' plus whatever novel organism shares its window here.
                cols |= species_cols
            else:
                # An ambiguous window: a tie across species, or a hit resolving only to
                # the clade. Its candidates are the clade's species -- except any whose
                # own window was directly observed on this marker. One organism has one
                # window per marker, so a species already seen in its own right on this
                # marker is not also in this marker's ambiguous coverage; its reads are
                # spent. Leaving it a candidate lets the model pay for the ambiguous
                # coverage twice over with the same species, which starves the novel
                # column of precisely the reads that make it novel.
                candidates = set(species_cols)
                for clade_key in clade_keys:
                    candidates.update(clade_to_species.get(clade_key, []))
                cols |= set(c for c in candidates if marker not in unique_markers.get(c, ()))
            # Merge on the deepest clade the window reached: that is the one whose
            # novel coverage this marker is measuring.
            deepest = max(novel_cols, key=lambda c: (len(columns[c].key.split(';')), c))
            if hidden is None:
                # A weebill-confirmed species of this clade that has no window at all on
                # this marker is also a candidate, even when the tie does not name it.
                # Its markers are single-copy and universal, and weebill says the organism
                # is there, so its window on this marker exists and its reads are in one
                # of this marker's rows -- and if it is not in a row of its own, this
                # ambiguous row is where they are. A strain diverged from the database
                # representative at one window will match a handful of its congeners
                # rather than itself, which produces a tie among congeners that excludes
                # the very species that was sequenced: in toy_sim, V. tobetsuensis (27.6x,
                # and confirmed by weebill) is missing from several Veillonella ties on
                # markers where it has no window. Without this, no species in the row can
                # explain those reads and the clade's novel column is the only bidder for
                # them -- so ordinary strain variation in an abundant, known species is
                # booked as a novel congener.
                #
                # The species must be established elsewhere in the sample -- seen on its
                # own on at least min_markers other markers -- for its absence here to
                # mean divergence. A species SingleM barely sees at all is not diverged,
                # it is rare: at 0.1x coverage most of its markers go unsequenced, and
                # their absence says nothing about any window. Admitting such a species
                # to an ambiguous row makes it a sink that is cheaper than the novel
                # column, since the novel column pays the padding ridge for every marker
                # it was not seen on while a rare species pays only weebill's much lighter
                # objection. In known50, S. sp900091845 (truly 0.1x, and reported by
                # weebill at 0.19x) collected 23x of the Streptomyces tie coverage this way.
                for c in clade_to_species.get(columns[deepest].key, []):
                    if (columns[c].key in weebill_hits
                            and marker not in observed_markers.get(c, ())
                            and len(unique_markers.get(c, ())) >= min_markers):
                        cols.add(c)
            entry = clade_rows.setdefault((marker, deepest), [0.0, set()])
            entry[0] += coverage
            entry[1].update(cols)

        # Each row carries its marker: a column's coverage is only credible if its
        # markers agree with each other, which cannot be checked without knowing
        # which marker each observation came from.
        singlem_rows = [(sorted(cols), coverage, marker) for (marker, cols), coverage in aggregated.items()]
        singlem_rows.extend(
            (sorted(cols), coverage, marker) for (marker, _), (coverage, cols) in clade_rows.items())

        # A phylogenetically novel organism scatters its markers across many
        # genus-level novel columns of one marker each, none clearing the floor;
        # settle them onto the deepest ancestor clade whose subtree does.
        singlem_rows, rollup_per_marker = self._rollup_novel_columns(
            columns, singlem_rows, novel_key_to_index,
            observed_markers, unique_markers, unique_marker_coverage, min_markers)

        return (columns, singlem_rows, observed_markers, unique_markers,
                unique_marker_coverage, rollup_per_marker)

    def _rollup_novel_columns(self, columns, singlem_rows, novel_key_to_index,
                              observed_markers, unique_markers, unique_marker_coverage,
                              min_markers):
        '''Settle scattered novel columns onto the deepest ancestor clade whose subtree
        gathers at least min_markers distinct unique markers, and remap the SingleM rows
        onto those placements. Returns (singlem_rows, rollup_per_marker); mutates columns
        and the marker dicts in place. rollup_per_marker maps each placement that
        aggregated more than one source column to its list of per-marker total coverages,
        from which solve() builds a coherence ceiling (see below).

        A phylogenetically novel organism with no database representative produces no
        novel column of its own. Each of its single-copy markers matches a different
        database relative and resolves only to that relative's genus, so its signal
        scatters into many genus-level novel columns of one marker each. None clears the
        identifiability floor (default three unique markers), so every one is fixed to
        zero and the organism vanishes from the profile -- even though, taken together,
        its markers are overwhelming evidence of novelty at some higher rank (its phylum,
        or the domain). Standard condense sees this correctly, booking the reads to
        d__Bacteria; the deconvolution must not do worse.

        A marker resolving to a novel genus is equally evidence of novelty in every clade
        above it, up to the domain. We therefore let each novel signal settle at the
        deepest ancestor clade whose whole subtree musters min_markers distinct unique
        markers, merging the scattered genus columns into that ancestor so it clears the
        floor and is priced by the padding of its full marker complement. A genus that
        already clears the floor on its own -- an abundant novel Streptomyces, say --
        settles at itself and keeps its markers; it does not roll up. With min_markers of
        zero every node settles at its own key, so this is a no-op.

        Coherence of a rolled-up placement. A rolled-up ancestor is also where an abundant
        organism's misassignments collect: reads that mis-hit a foreign marker and tie
        broadly across the ancestor's subtree. Those are a couple of enormous rows amid
        noise -- in known50, two archaeal markers carry 793x and 379x against a background
        of ~3x (Streptomyces/Dickeya reads landing on archaeal-specific markers and tying
        across the archaeal tree) -- and once the genus columns they tied across are
        emptied into the ancestor, the ancestor is their sole bidder and, ungoverned,
        fits their mean: a 32x archaeal novelty where the truth is zero. So each rolled-up
        placement is given a coherence ceiling (in solve()) equal to the zero-padded,
        trimmed mean of its per-marker coverage over its domain's full marker complement
        -- exactly the summary the standard condense computes for a taxon. The distinction
        that saves it is the one the standard algorithm already relies on: a genuinely
        novel lineage is seen on nearly its whole marker complement (the novel bacterial
        half here is on ~34 of the bacterial markers, so its padded trimmed mean is ~10x),
        whereas a misassignment sink is seen on a handful (the archaeal sinks on 3-6 of
        ~30, so padding with zeros and trimming the two spikes leaves a mean near zero).
        A column settled on its own is exempt, as every novel column was before: it is one
        thing SingleM resolved directly, not an aggregate, so the mixture argument in
        _column_marker_centres still applies.'''
        if min_markers <= 0:
            return singlem_rows, {}
        novel_cols = [i for i, c in enumerate(columns) if c.kind == 'novel']
        if len(novel_cols) == 0:
            return singlem_rows, {}

        # The forest of novel columns and every ancestor prefix of one. A node's parent
        # is the prefix one rank shorter; the domain (depth-1 prefix) is a root, so the
        # forest never merges across domains.
        own_col = {columns[i].key: i for i in novel_cols}
        nodes = set()
        for i in novel_cols:
            ranks = columns[i].key.split(';')
            for depth in range(1, len(ranks) + 1):
                nodes.add(';'.join(ranks[:depth]))
        children = {n: [] for n in nodes}
        for n in nodes:
            ranks = n.split(';')
            if len(ranks) > 1:
                children[';'.join(ranks[:-1])].append(n)

        # Bottom-up: each node unions the still-rising markers of its unsettled children
        # with its own and settles -- becoming the placement for its whole pending
        # subtree -- as soon as the union reaches min_markers. Deepest-first ordering
        # makes each column settle at the deepest ancestor that qualifies; a settled node
        # is consumed and does not propagate its markers further up.
        pending = {}   # node -> (unique set, observed set, [column indices]) still rising
        settled = {}   # node -> (unique set, observed set, [column indices]) placed here
        for node in sorted(nodes, key=lambda n: len(n.split(';')), reverse=True):
            unique, observed, cols = set(), set(), []
            for child in children[node]:
                if child in pending:
                    child_unique, child_observed, child_cols = pending[child]
                    unique |= child_unique
                    observed |= child_observed
                    cols += child_cols
            col = own_col.get(node)
            if col is not None:
                unique |= unique_markers.get(col, set())
                observed |= observed_markers.get(col, set())
                cols.append(col)
            if len(unique) >= min_markers:
                settled[node] = (unique, observed, cols)
            else:
                pending[node] = (unique, observed, cols)

        # Materialise each settled node as a novel column (creating an ancestor where
        # none existed) carrying the whole subtree's evidence: its unique markers clear
        # the floor and its observed markers set the padding of its marker complement.
        remap = {}
        multi_source = set()
        for node, (unique, observed, cols) in settled.items():
            placement = own_col.get(node)
            if placement is None:
                placement = len(columns)
                columns.append(_Column('novel', node, node))
                novel_key_to_index[node] = placement
            unique_markers[placement] = set(unique)
            observed_markers[placement] = set(observed)
            coverage = {}
            for c in cols:
                for marker, value in unique_marker_coverage.get(c, {}).items():
                    coverage[marker] = coverage.get(marker, 0.0) + value
            unique_marker_coverage[placement] = coverage
            if len(cols) > 1:
                multi_source.add(placement)
            for c in cols:
                remap[c] = placement

        # A column rolled into an ancestor is emptied so the floor fixes it to zero; a
        # column settled at itself keeps its markers unchanged.
        for c in novel_cols:
            placement = remap.get(c)
            if placement is not None and placement != c:
                unique_markers.pop(c, None)
                observed_markers.pop(c, None)
                unique_marker_coverage.pop(c, None)

        # Remap the novel columns each SingleM row carries onto their placements, then
        # re-merge rows that become identical, summing coverage so each marker's
        # clade-level coverage stays additive.
        merged = {}
        for cols, coverage, marker in singlem_rows:
            new_cols = frozenset(remap.get(c, c) for c in cols)
            key = (marker, new_cols)
            merged[key] = merged.get(key, 0.0) + coverage
        rows = [(sorted(cols), coverage, marker) for (marker, cols), coverage in merged.items()]

        # Per-marker total coverage of each rolled-up placement (summing every row that
        # loads it, grouped by marker). solve() turns these into a coherence ceiling with
        # the same zero-padded trimmed mean the standard condense uses to summarise a
        # taxon, so a placement seen on few of its domain's markers -- a misassignment
        # sink -- is held near zero, while one seen on nearly its whole complement keeps
        # its coverage.
        rollup_per_marker = {}
        for placement in multi_source:
            per_marker = {}
            for cols, coverage, marker in rows:
                if placement in cols:
                    per_marker[marker] = per_marker.get(marker, 0.0) + coverage
            if per_marker:
                rollup_per_marker[placement] = list(per_marker.values())
        return rows, rollup_per_marker

    def _settle_orphan_rows(self, sample, columns, singlem_rows, weebill_hits, moved_columns,
                            observed_markers, unique_markers, unique_marker_coverage,
                            rollup_per_marker, min_markers, pin_weebill_species):
        '''Move each orphan row -- a SingleM row whose every column will be fixed to zero
        -- up the tree onto a novel column that can take its coverage. Returns
        (singlem_rows, rollup_per_marker); mutates columns and the marker dicts in place.

        Columns are fixed to zero by the identifiability floor (a column not supported
        by weebill with fewer than min_markers unique markers), by pinning (every
        database species weebill did not report), and by an earlier move up the tree.
        A row all of whose columns are fixed has nothing to explain it, so its reads
        are lost from the profile altogether -- the reads of a rare species seen on one
        or two markers, or of a species weebill misses, which are still evidence of
        their genus, family and so on up to the domain. The standard condense keeps
        them, since a taxon's reads count towards each of its ancestors' trimmed means.

        Each orphan row is anchored at the deepest clade containing all its columns
        (the parent genus, for a row of one species). Rows then settle bottom-up, as
        in _rollup_novel_columns: at the first clade, anchor first, whose novel column
        is already free, or whose rows gather min_markers distinct markers so that
        it clears the floor. A clade whose novel column was moved for being below the
        minimum taxon coverage is passed over. Rows still unsettled at the domain are
        lost, as before.

        A column that receives orphan rows aggregates several sources, so it is given
        the coherence ceiling of a rolled-up placement. Orphan rows include the
        enormous rows that misassigned reads produce on a few foreign markers, and the
        ceiling's zero-padded trimmed mean keeps those from becoming novelty.'''
        weebill_species = set(j for j, column in enumerate(columns)
                              if column.kind == 'species' and column.key in weebill_hits)
        pinning = pin_weebill_species and len(weebill_species) > 0
        fixed = set(moved_columns)
        for j, column in enumerate(columns):
            if j in weebill_species:
                continue
            if min_markers > 0 and len(unique_markers.get(j, ())) < min_markers:
                fixed.add(j)
            elif pinning and column.kind == 'species':
                fixed.add(j)

        orphans = [r for r, (cols, _, _) in enumerate(singlem_rows) if all(c in fixed for c in cols)]
        if len(orphans) == 0:
            return singlem_rows, rollup_per_marker

        def anchor_of(cols):
            lineages = [columns[c].key.split(';') for c in cols]
            shared = []
            for ranks in zip(*lineages):
                if len(set(ranks)) != 1:
                    break
                shared.append(ranks[0])
            if len(shared) > 0 and shared[-1].startswith('s__'):
                shared = shared[:-1]  # a species is not a clade; start at its genus
            return ';'.join(shared) if len(shared) > 0 else None

        rows_at = {}
        lost_coverage = 0.0
        for r in orphans:
            anchor = anchor_of(singlem_rows[r][0])
            if anchor is None:
                lost_coverage += singlem_rows[r][1]  # spans domains: nowhere to settle
                continue
            rows_at.setdefault(anchor, []).append(r)

        nodes = set()
        for anchor in rows_at:
            ranks = anchor.split(';')
            for depth in range(1, len(ranks) + 1):
                nodes.add(';'.join(ranks[:depth]))
        novel_index = {column.key: i for i, column in enumerate(columns) if column.kind == 'novel'}

        pending = {}  # node -> orphan row indices still rising
        target_of_row = {}
        for node in sorted(nodes, key=lambda n: (-len(n.split(';')), n)):
            rows_here = list(rows_at.get(node, []))
            for child in [n for n in pending if n.rsplit(';', 1)[0] == node and ';' in n]:
                rows_here += pending.pop(child)
            if len(rows_here) == 0:
                continue
            col = novel_index.get(node)
            if col is not None and col in moved_columns:
                pending[node] = rows_here
                continue
            if col is not None and col not in fixed:
                settle = True
            else:
                markers = set(singlem_rows[r][2] for r in rows_here)
                if col is not None:
                    markers |= unique_markers.get(col, set())
                settle = len(markers) >= min_markers
            if not settle:
                pending[node] = rows_here
                continue
            if col is None:
                col = len(columns)
                columns.append(_Column('novel', node, node))
                novel_index[node] = col
            for r in rows_here:
                _, coverage, marker = singlem_rows[r]
                target_of_row[r] = col
                unique_markers.setdefault(col, set()).add(marker)
                observed_markers.setdefault(col, set()).add(marker)
                marker_coverage = unique_marker_coverage.setdefault(col, {})
                marker_coverage[marker] = marker_coverage.get(marker, 0.0) + coverage
        for rows in pending.values():
            lost_coverage += sum(singlem_rows[r][1] for r in rows)
        settled_coverage = sum(singlem_rows[r][1] for r in target_of_row)
        logging.info("Sample {}: settled {} rows ({:.2f}x) whose columns are all fixed to zero onto "
            "ancestor clades; {} rows ({:.2f}x) found no clade to settle on".format(
                sample, len(target_of_row), settled_coverage,
                len(orphans) - len(target_of_row), lost_coverage))

        # Orphan rows that found no clade are dropped; nothing can explain them.
        merged = {}
        orphan_set = set(orphans)
        for r, (cols, coverage, marker) in enumerate(singlem_rows):
            if r in orphan_set:
                if r not in target_of_row:
                    continue
                cols = [target_of_row[r]]
            key = (marker, frozenset(cols))
            merged[key] = merged.get(key, 0.0) + coverage
        rows = [(sorted(cols), coverage, marker) for (marker, cols), coverage in merged.items()]

        placements = set(rollup_per_marker) | set(target_of_row.values())
        new_rollup_per_marker = {}
        for placement in placements:
            per_marker = {}
            for cols, coverage, marker in rows:
                if placement in cols:
                    per_marker[marker] = per_marker.get(marker, 0.0) + coverage
            if per_marker:
                new_rollup_per_marker[placement] = list(per_marker.values())
        return rows, new_rollup_per_marker

    def _move_low_columns_up(self, low_columns, moved_columns, columns, singlem_rows,
                             observed_markers, unique_markers, unique_marker_coverage,
                             rollup_per_marker):
        '''Move the SingleM evidence of each column in low_columns, whose coverage fell
        below the minimum taxon coverage, up to the novel column of its nearest
        ancestor clade, as the standard condense moves the coverage of a low-coverage
        taxon to its nearest ancestor rather than losing it. Returns (singlem_rows,
        rollup_per_marker, num_discarded); mutates columns, moved_columns and the
        marker dicts in place.

        Fixing a low column to zero instead loses its reads from the profile entirely
        unless another column in the same rows can take them, and the reads of a
        low-coverage genus often have no other candidate. On a shallowly sequenced
        sample many taxa are near the threshold, so this underestimates the total
        community coverage.

        The target is the nearest ancestor whose novel column is not itself among the
        low columns, created if absent. It inherits the moved column's rows and
        unique and observed markers, so it clears the identifiability floor that the
        moved column cleared. A column at domain level has no ancestor below Root and
        its rows are discarded, as in the standard condense.'''
        low = set(low_columns)
        novel_index = {column.key: i for i, column in enumerate(columns) if column.kind == 'novel'}

        def target_of(j):
            ranks = columns[j].key.split(';')
            for depth in range(len(ranks) - 1, 0, -1):
                ancestor = ';'.join(ranks[:depth])
                existing = novel_index.get(ancestor)
                if existing is None:
                    existing = len(columns)
                    columns.append(_Column('novel', ancestor, ancestor))
                    novel_index[ancestor] = existing
                    return existing
                # An ancestor that is low now, or was moved in an earlier round, is
                # passed over: its own coverage is going (or went) further up.
                if existing not in low and existing not in moved_columns:
                    return existing
            return None  # a domain-level column: nothing below Root to move to

        remap = {}
        num_discarded = 0
        # Shallowest first, so the target of every column exists before deeper columns
        # look for theirs. Sorting by index as well keeps column creation order, and so
        # the solution, reproducible.
        for j in sorted(low, key=lambda c: (len(columns[c].key.split(';')), c)):
            target = target_of(j)
            remap[j] = target
            moved_columns.add(j)
            if target is None:
                num_discarded += 1
            else:
                unique_markers.setdefault(target, set()).update(unique_markers.get(j, ()))
                observed_markers.setdefault(target, set()).update(observed_markers.get(j, ()))
                coverage = unique_marker_coverage.setdefault(target, {})
                for marker, value in unique_marker_coverage.get(j, {}).items():
                    coverage[marker] = coverage.get(marker, 0.0) + value
            unique_markers.pop(j, None)
            observed_markers.pop(j, None)
            unique_marker_coverage.pop(j, None)

        # Remap the rows, merging those that become identical as _rollup_novel_columns
        # does, so each marker's clade-level coverage stays additive. A row left with
        # no column (its only columns were discarded at domain level) is dropped.
        merged = {}
        for cols, coverage, marker in singlem_rows:
            new_cols = frozenset(remap.get(c, c) for c in cols) - {None}
            if len(new_cols) == 0:
                continue
            key = (marker, new_cols)
            merged[key] = merged.get(key, 0.0) + coverage
        rows = [(sorted(cols), coverage, marker) for (marker, cols), coverage in merged.items()]

        # A rolled-up placement that was moved hands its coherence ceiling on to its
        # target, recomputed over the rows the target now carries.
        placements = set()
        for placement in rollup_per_marker:
            while placement in remap:
                placement = remap[placement]
                if placement is None:
                    break
            if placement is not None:
                placements.add(placement)
        new_rollup_per_marker = {}
        for placement in placements:
            per_marker = {}
            for cols, coverage, marker in rows:
                if placement in cols:
                    per_marker[marker] = per_marker.get(marker, 0.0) + coverage
            if per_marker:
                new_rollup_per_marker[placement] = list(per_marker.values())
        return rows, new_rollup_per_marker, num_discarded

    def _column_marker_centres(self, columns, unique_marker_coverage, num_columns, min_markers):
        '''For each species column, the median coverage of the markers that resolve to
        it and nothing else -- the ceiling the coherence term holds it to. np.inf (no
        ceiling) for a column with fewer than min_markers such markers.

        Only unambiguous markers count. The obvious statistic -- apportion every row
        across its columns by their fitted shares and take each column's median -- is
        worthless here, because the apportionment is derived from the fit and so
        reproduces whatever the fit already believes: a column fitted at 408x is
        handed 37% of every shared row and duly "confirms" 408x. A shared row cannot
        testify about which of its columns the coverage belongs to; that is the whole
        reason it is shared. Only the markers where a taxon stands alone say what its
        coverage is, and being independent of the fit, they cannot be argued with.

        Novel columns get no ceiling, because the statistic does not mean anything for
        them. A species is one organism, so its markers agree and their median is its
        coverage. A novel column is the sum of however many novel organisms sit in the
        clade, and on any given marker only some of them resolve to the clade -- the
        rest are tied with species, or hidden inside a species row. Its unambiguous
        markers are therefore a mixture, not a measurement: for the Streptomyces of
        known50 they run 1094, 1003, 909, then 21, 19, 3.3, 1.6, and the median of 18
        is not a ceiling but a floor on how wrong a ceiling would be. Capping the novel
        column there would penalise it far harder than the species it competes with,
        and so drive the clade's coverage onto exactly the species we are trying to
        stop it landing on. The novel column is instead pinned by the rows, and by the
        marker floor that decides whether it may exist at all.'''
        centres = np.full(num_columns, np.inf)
        for c, markers in unique_marker_coverage.items():
            if columns[c].kind == 'species' and len(markers) >= min_markers:
                centres[c] = float(np.median(list(markers.values())))
        return centres

    def _hidden_novel_column(self, species_cols, clade_keys, columns, novel_key_to_index,
                             marker, clade_resolved_markers, min_ranks=6):
        '''The novel column a clade's novel organism must be hiding in on this row, or
        None.

        A window whose best hit is one species unambiguously is not proof that the
        species is what was sequenced. A novel member of the same genus has its own
        window at this marker, and if that window happens to coincide with the DB
        species' window -- these are short, and congeners often share them -- its reads
        land in the species' row with nothing to distinguish them. The species column is
        then the only thing in the row that can explain the coverage, so the novel
        organism's reads are booked to the species however much other evidence protests.

        The condition is per marker: on a marker where some window *did* resolve to the
        clade, we know where the novel organism's reads went (that row), and adding its
        column here as well would double-count it within the marker -- a novel organism
        contributes to exactly one row per marker, the one its window fell in. It is on
        the markers where the clade was *not* resolved that the organism is invisible
        and must be hiding inside a species row. Adding it there costs nothing when the
        clade holds no novel organism, because the novel column is then fixed to zero by
        the marker floor, which counts only clade-resolved markers.'''
        if len(clade_keys) > 0 or len(species_cols) == 0:
            return None  # already carries a novel column for its clade
        lineages = [columns[c].key.split(';') for c in species_cols]
        genus = []
        for ranks in zip(*lineages):
            if len(set(ranks)) != 1 or len(genus) == min_ranks:
                break
            genus.append(ranks[0])
        if len(genus) < min_ranks:
            return None  # the row's species do not share a genus
        column_index = novel_key_to_index.get(';'.join(genus))
        if column_index is None:
            return None  # no novel column for this clade at all
        if marker in clade_resolved_markers.get(column_index, ()):
            return None  # the clade resolved on this marker; its reads are elsewhere
        return column_index

    def _lowest_common_ancestor(self, taxonomies, min_ranks=6):
        '''The canonical key of the deepest clade containing every taxonomy given, or
        None if they share no rank, if the shared lineage is the whole thing, or if
        the clade is shallower than min_ranks (6 = genus, counting from domain).

        The rank floor is what keeps a novel column from becoming a sink for
        unresolvable coverage. Species tied within one genus look exactly like a
        novel member of that genus, but a tie spanning several genera is not evidence
        of a novel organism in the family -- it is a read that says little about
        anything, and a novel-at-family column would happily absorb whatever the
        deeper columns could not explain. Reads that genuinely resolve only to a high
        rank still reach these clades by the clade-hit path, which requires SingleM to
        have assigned them there.'''
        lineages = [_canonical_species_key(t).split(';') for t in taxonomies]
        shared = []
        for ranks in zip(*lineages):
            if len(set(ranks)) != 1:
                break
            shared.append(ranks[0])
        if len(shared) < min_ranks or len(shared) == min(len(lineage) for lineage in lineages):
            return None
        return ';'.join(shared)

    def _bisquare_weights(self, residuals, observed, c=4.685, coverage_floor=1.0, min_weight=1e-3):
        '''Bisquare IRLS weights, judged on each row's residual as a fraction of the
        coverage that row observed rather than on the raw residual.

        Marker coverage noise scales with coverage: a 10x residual on a 30x taxon is
        ordinary, while the same residual on a 2x taxon is not. A robust scale taken
        from raw residuals is set by the many low-coverage rows, so every row of the
        most abundant taxon in the sample exceeds it and is rejected as an outlier --
        and since bisquare rejection is absorbing (zero weight means zero gradient,
        so the fit never rises back toward the row), the dominant taxon collapses to
        near zero. Scaling the residual first makes the rejection rule size-blind: a
        row is an outlier only if the fit explains an unusual *fraction* of it.

        The scale divisor is the observed coverage, not the fitted one, so that it
        does not depend on the current iterate. Dividing by the fit re-creates the
        absorbing state by another route: a row whose column is currently fitted near
        zero has an enormous relative residual however ordinary it is, so it is
        rejected, so the column can never rise. Dividing by the observation instead
        means a row is judged the same way no matter where the fit currently sits,
        and since the first pass is unweighted, rejection is only ever decided
        against an already-fitted solution.

        The loss itself stays in absolute coverage units, matching the weebill and
        padding terms; only which rows are trusted is decided on the relative scale.
        min_weight keeps a rejected row's gradient alive so a fit can climb back.'''
        denominator = np.maximum(observed, coverage_floor)
        relative = residuals / denominator
        scale = 1.4826 * np.median(np.abs(relative))
        if not np.isfinite(scale) or scale <= 0:
            return np.ones_like(residuals)
        u = relative / (c * scale)
        weights = (1.0 - u * u) ** 2
        weights[np.abs(u) >= 1.0] = 0.0
        return np.maximum(weights, min_weight)

    def _build_profile(self, sample, columns, a, epsilon=1e-6):
        root = WordNode(None, 'Root')
        for column, coverage in zip(columns, a):
            if coverage <= epsilon:
                continue
            root.add_words(_gtdb_string_to_wordnode_array(column.taxonomy), float(coverage))
        return CondensedCommunityProfile(sample, root)


class _Column:
    __slots__ = ('kind', 'taxonomy', 'key')

    def __init__(self, kind, taxonomy, key):
        self.kind = kind          # 'species' or 'novel'
        self.taxonomy = taxonomy  # original taxonomy string (for tree building)
        self.key = key            # canonical species/clade key
