# Design card: codonweft (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.694 | 0.694 |
| pyrodigal-meta | 0.777 | 0.806 |
| pyrodigal | 0.702 | 0.889 |
| fraggenescan | 0.438 | 0.389 |
| prodigal | 0.644 | 0.833 |
| phanotate | 0.370 | 0.417 |
| glimmer3 | 0.589 | 0.528 |
| balrog | 0.417 | 0.500 |

pyrodigal explains the largest share of this tool's components alone (0.889).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.361.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_generation | Within each segment, candidate starts are ranked by score and retained subject to both a cap and separation from already retained starts. | No family/method fits score-ranked, separation-constrained pruning of alternative candidate starts before gene-set selection. This changes the candidate set rather than merely accelerating a scan; the numerical cap and distance are not separate components. |
| model_training | Initial coding parameters use saved phase-specific odds and codon weights, while the initial fit gathers input background statistics but skips selected-gene counts. | No family/method fits prior-seeded initialization with unverified historical provenance: pretrained_parameters requires offline fitting on reference genomes, which the extraction does not establish, while heuristic_seed_model requires heuristic parameters derived from input GC. A never-called fitting helper cannot establish how the actual saved priors were obtained. |
| model_training | Loaded codon weights are exponentially tilted to a target GC using fixed amino-acid groups, converted to phase conditionals, and mixed with background-weighted saved odds to form coding priors. | No family/method fits this runtime construction of GC-adapted priors. The nearest gc_parameterised_models method requires functions fitted offline on reference genomes, rather than a runtime exponential tilt solving a target-composition constraint. It also continues beyond the first prediction, so it is not solely a heuristic seed method. Its separate roles in model selection and coding architecture are mapped above. |
| translation_initiation | Fixed exact and approximate Shine-Dalgarno-like motif matches receive fixed bonuses, reduced by a spacer-distance penalty, and the best nonnegative score is added to the start score. | No family/method fits literally: motif_bins_with_spacer requires log-likelihood weights learned from the input, whereas these motif and spacing scores are fixed heuristics. The shine_dalgarno_bins variant resembles the motif vocabulary but cannot override its method definition; unlisted would not repair this method-level mismatch. No learned matrix or multi-class signal model is reported. |
| gene_selection | On small inputs, weak selected calls are penalized when strong genes across an expanded local window predominantly support the opposite strand, after which chain selection is rerun. | No family/method fits a regional aggregate strand-support penalty. adjacent_gene_spacing_terms concerns neighboring-pair spacing or overlap, whereas this mechanism sums support from multiple genes across a window; greedy_overlap_resolution requires resolving overlaps rather than modifying scores and rerunning global selection. The codebook has no matching postprocessing node. |
| genetic_code_and_errors | After accepting a TAG-sense mask, the caller also admits penalized standard-mask candidates that terminate at TAG within the same bin. | No family/method fits simultaneous penalized TAG-stop and TAG-sense alternatives after a single mask choice. block_wise_recoding_detection would require identifying differently recoded regions, which this mechanism does not do; score_selected_table covers the preceding mask decision but not these coexisting termination interpretations. |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 158 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
