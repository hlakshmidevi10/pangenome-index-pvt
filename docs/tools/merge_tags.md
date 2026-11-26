# merge_tags

Merges per-chromosome raw tag arrays into one whole-genome compressed tag array.

## Usage

```bash
./bin/merge_tags <whole_genome.gbz> <whole_genome.ri> <tags_dir> [-t THREADS] [-o OUTPUT]
```

- `-t THREADS`: worker threads (default 64)
- `-o OUTPUT`: output file (default `whole_genome_tag_array_compressed.tags`)

## Inputs
- Whole-genome graph (`.gbz`)
- Whole-genome r-index (`.ri`, from `build_rindex`)
- Directory of raw per-chromosome `.tags` files from `build_tags`. Only `*.tags` files are read.

## Requirements
- Each per-chromosome GBZ must use the whole-genome graph's node IDs, and store its paths in the same
  relative order as the whole-genome GBZ. With a different order, tags land in the wrong place wherever
  sequences end identically, and no count check catches it.
- A file may hold several connected components (a chromosome graph often does), but one component must
  not be split across files.

## Checks
Before merging, it reads every file once and stops if a component appears in two files, a sequence has no
file, or a file's tag count differs from the summed length of its sequences. During the merge, running out of
tags or having tags left over is fatal.

## Output
- Whole-genome compressed tag array (same format as `convert_tags` output), for `build_lightweight_tags`.

See full prep steps:
- [Whole-Genome Pipeline](../pipelines/whole-genome-pipeline.md)
