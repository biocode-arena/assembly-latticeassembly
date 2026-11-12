# Design card: latticeassembly (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.206 | 0.400 |
| metaflye | 0.211 | 0.400 |
| metaspades | 0.235 | 0.400 |
| myloasm | 0.257 | 0.600 |
| megahit | 0.545 | 0.600 |

myloasm and megahit explain the largest share of this tool's components alone (0.600).

## Outside the library

RUS is 0.400: the slot-weighted share of this tool's components whose method no reference tool uses.

The reference tools score 0.125 to 0.533 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.400, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| graph_model | `graph_model/de_bruijn_graph/single_k_de_bruijn/unlisted` | published_in_field | Velvet (Zerbino and Birney 2008) builds its graph for one k-mer length, and Ray Meta (Boisvert et al. 2012) is run with one k-mer size (31 in the benchmark of Nurk et al. 2017). | assembler.cpp:86-95; assembler.cpp:92-94; runner.py:67-69 |
| coverage_model | `coverage_model/read_set_balancing/kmer_abundance_read_subsampling/unlisted` | published_in_field | Digital normalization (Brown et al. 2012) discards redundant reads to even out coverage, khmer (Crusoe et al. 2015) implements it as normalize-by-median with a per-read coverage estimate from k-mer counts, it was combined with partitioning to assemble soil metagenomes (Howe et al. 2014), and hifiasm-meta (Feng et al. 2022) keeps a read when low percentiles of its k-mer counts are below set thresholds. | assembler.cpp:203-211; assembler.cpp:205-209; assembler.cpp:209-211; assembler.cpp:211-213; assembler.cpp:201-211 |

## Not measured

No unmapped items.

Slots in which the mapping found no component: sequence_overlap_detection, strain_and_variant_handling, consensus_and_polishing, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 121 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
