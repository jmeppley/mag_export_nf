# mag_export_nf

A Nextflow workflow that, for each of one or more tables:

1. pulls MAG fasta file names from one column (de-duplicated, first-seen order),
2. copies those fastas from a MAG directory into the table's destination folder, and
3. optionally predicts genes (pyrodigal) and annotates them (eggNOG-mapper).

A MAG listed in several tables is annotated only once; its results are copied into
every table that asked for annotation.

## Setup (once per server)

```bash
git clone <this repo> ~/work/mag_export_nf    # or copy the folder
cd ~/work/mag_export_nf
mamba env create -f environment.yml           # nextflow + java
mamba activate nextflow                       # sets JAVA_HOME for nextflow
```

The tool environments (python, pyrodigal, eggnog-mapper) in `envs/` are built
automatically by Nextflow the first time you run with `-profile mamba` (or
`-profile conda`). They are cached in `~/.cache/mag_export_nf/conda`.

### eggNOG database (only needed if any table has `annotate: true`)

The DB is about 50 GB. Either point `eggnog_db` at an existing eggNOG-mapper data dir
(it must contain `eggnog.db` and `eggnog_proteins.dmnd`), or let the workflow
download it on the first run:

```bash
nextflow run main.nf -profile mamba -params-file params.yaml \
    --eggnog_db /path/to/eggnog_db --download_eggnog_db true
```

The download step is skipped on later runs once the files exist in `eggnog_db`.

## Configure

Copy `params.example.yaml` to `params.yaml` and edit it:

```yaml
mag_dir: /mnt/delong/scratch2/for_John
eggnog_db: /path/to/eggnog_db
on_missing: warn          # warn | fail
tables:
  - table: 795_decreasing_prev.tsv
    header: false
    column: 1             # 1-based index when there is no header
    dest: results/decreasing_795
    annotate: true
  - table: combined_maaslin3_results.marine_MAGs.taxon_annotated.2.tsv
    header: true
    column: feature       # column name when there is a header
    dest: results/maaslin3_all
    annotate: false
```

Per-table keys: `table`, `column`, `dest` (required), plus `header` (default false),
`annotate` (default false) and `sep` (default tab). Relative paths are resolved from
the folder you launch in.

Global params (defaults in `nextflow.config`):

| param | default | meaning |
|---|---|---|
| `mag_dir` | — | folder of MAG fasta files (required) |
| `mag_ext` | `''` | suffix to add to names that lack it, e.g. `.fa` |
| `on_missing` | `warn` | `warn`: log and continue; `fail`: stop the run |
| `eggnog_db` | — | eggNOG-mapper data dir |
| `download_eggnog_db` | `false` | download the DB into `eggnog_db` if absent |
| `pyrodigal_mode` | `single` | `single` (falls back to `meta` for small MAGs) or `meta` |
| `eggnog_batch_size` | `50` | MAGs per eggNOG-mapper run |
| `emapper_cpus` | `16` | CPUs per eggNOG-mapper run |
| `emapper_args` | `''` | extra `emapper.py` options |

## Run

```bash
mamba activate nextflow
nextflow run ~/work/mag_export_nf/main.nf -profile mamba -params-file params.yaml -resume
```

Use `screen`/`tmux` for long runs. Nextflow runs tasks in parallel on the local
machine and may use all its CPUs. To share the server, cap it with a small config:

```bash
echo 'executor.cpus = 32' > local.config
nextflow run ~/work/mag_export_nf/main.nf -profile mamba -params-file params.yaml -c local.config -resume
```

## Outputs (per table `dest`)

```
dest/
├── mags.txt                 # MAG names found in mag_dir
├── missing_mags.txt         # names in the table but not in mag_dir
├── mags/                    # copied fasta files
├── annotations.tsv          # only if annotate: true; all MAGs' gene tables in one file
└── annotation/              # only if annotate: true
    └── <mag>/
        ├── <mag>.faa        # proteins with eggNOG-derived header tags
        ├── <mag>.ffn        # gene nucleotide sequences
        ├── <mag>.gff        # gene coordinates
        ├── <mag>.emapper.annotations
        └── <mag>.annotations.tsv   # one row per gene; see below
```

`<mag>.annotations.tsv` has one row per predicted gene (genes without an eggNOG hit
have empty annotation columns; eggNOG-mapper's `-` is written as empty):

| column | source |
|---|---|
| `gene_id` | `{contig_id}_{gene_no}`, same as the protein IDs in `<mag>.faa` |
| `start`, `end`, `strand` | GFF |
| `OG` | first entry of `eggNOG_OGs` (COG/arCOG/KOG or 5-character eggNOG family) |
| `domain` | Bacteria / Archaea / Eukaryota / Viruses entry of `eggNOG_OGs` |
| `max_annot_lvl` | taxon name of emapper's `max_annot_lvl` (taxid prefix removed) |
| `COG_category`, `eggNOG_OGs`, `Description`, `Preferred_name`, `PFAMs` | emapper, unchanged |

`dest/annotations.tsv` concatenates these tables for every MAG in that table's
`dest`, with an extra leading `mag` column holding the MAG's fasta file name
(e.g. `GCA_036338635.fa`, as listed in the input table). MAGs are sorted by name.

Protein FASTA headers retain the original Pyrodigal header and append up to three
informative tags: `function=` from `Description`, `name=` from `Preferred_name`,
and `eggnog=` from the leftmost entry in `eggNOG_OGs`. Empty, `-`, and generic
values such as `hypothetical protein` are omitted.

### Stopping and resuming

You can stop a run (Ctrl-C) and restart it with the same command plus `-resume`.
Finished tasks are reused; only tasks that were interrupted run again. You can lower
`executor.cpus` or `--emapper_cpus` when resuming without losing finished work:
CPU counts are passed to the tools through an environment variable, so they are not
part of a task's cache key, and MAGs are assigned to eggNOG-mapper batches by sorted
name, so each batch has the same MAGs on every run. Keep `eggnog_batch_size` the
same, though: changing it regroups the MAGs and reruns eggNOG-mapper.

Intermediate files are in `work/`; delete it after a successful run.

## Test

```bash
# copy step only, synthetic data
nextflow run main.nf -profile test,mamba
# full wiring including annotation, without running the tools
nextflow run main.nf -params-file tests/params.test.yaml -stub \
    --eggnog_db tests/stub_db --download_eggnog_db true --emapper_cpus 2
```
