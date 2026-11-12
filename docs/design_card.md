# Design card: matrixtrail (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.370 | 0.417 |
| diamond-ultra | 0.747 | 1.000 |
| mmseqs | 0.407 | 0.583 |
| mmseqs-s75 | 0.500 | 0.750 |
| last | 0.538 | 0.583 |
| diamond-fast | 0.753 | 1.000 |
| blastp | 0.407 | 0.583 |

diamond-ultra and diamond-fast explain the largest share of this tool's components alone (1.000).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.458.

The reference tools score 0.000 to 0.312 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| index | An inverted table of exact reduced spaced query words supplies query positions when database words probe matching keys; no neighbourhood words are generated. | No method fits literally: word_tables is the appropriate family, but query_word_table explicitly includes neighbourhood words, which are absent. Database-word and double-indexing methods require database seed tables that are absent. The query table is involved in candidate eligibility through its occurrence-frequency gate, so it is not excluded merely as a result-preserving acceleration. |
| seeding | Seed eligibility rejects words with unknown selected residues or insufficient reduced-symbol diversity, using distinct-symbol and total-occupancy counts at the selected positions. | No family/method fits this content-dependent seed eligibility rule. It neither samples positions by a window minimum or fixed step nor masks sequence regions by an entropy-like score or tandem-repeat model. The word's total symbol occupancy is not a consecutive-run length. |
| prefilter | Words with excessive occurrence frequency across the query index are skipped before their posting lists can produce candidate events. | No family/method fits occurrence-frequency suppression of candidate-producing words. Frequency_adaptive_seed changes word length, whereas this mechanism discards fixed-span words; it does not rank sequence candidates by their match counts. The suppression mechanism, not its numeric cutoff, is the unmapped choice. |
| prefilter | After a target-wide minimum-event gate, same-query events form greedy clusters of nearby diagonals; event multiplicity or seed quality admits a cluster, its highest-quality seed supplies a diagonal, and the pair retains the best ungapped diagonal with shape diversity breaking ties. | No method fits within diagonal_hit_criteria: two_hit_same_diagonal requires equal diagonals, whereas these clusters allow nearby diagonals and a single sufficiently strong seed. Diagonal_region_scoring requires combining consistent non-overlapping gap-free runs, which does not occur; diagonal_segment_chaining requires a chaining dynamic program. This is one cluster-admission and diagonal-selection mechanism, separate from the mapped ungapped scoring recurrence. |
| scoring_system | The final ranking score adds bounded fractional contributions from the selected ungapped score and cluster shape diversity to the integer gapped alignment score. | No family/method fits this deterministic combination of alignment score and seed support for final ranking. It changes neither the substitution matrix nor gap costs and is not profile, composition-correction or learned scoring. Its role is final scoring rather than candidate ranking before alignment. |
| statistics | Accepted raw alignment scores receive a fixed-constant bitscore transform of the adjusted ranking score and a reported evalue equal to two raised to the negative bitscore, without a search-space factor or an evalue-based acceptance test. | No method fits literally. The extraction shows embedded constants but does not establish stored parameters fitted for a named matrix/gap pair, as tabulated_gapped_parameters requires, or any parameter computation, null fit or prediction. Score_threshold_without_significance explicitly describes scoring without an E-value or p-value, whereas this program reports an evalue-like transform. The absence of length factors also rules out effective_length_correction. The numeric raw-score cutoff itself is excluded from mapping. |

Slots in which the mapping found no component: index, statistics.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 224 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
