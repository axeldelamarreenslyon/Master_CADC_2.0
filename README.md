[README.md](https://github.com/user-attachments/files/36158307/README.md)
# CAD-C nanopore processing pipeline

This pipeline processes CAD-C data from Oxford Nanopore sequencing. It splits each long read into its individual nucleosome-sized fragments at the ligated linker. It keeps the read ID, so you always know which nucleosomes were ligated together. The fragments are then mapped to the yeast genome, and the pipeline builds:

- **Direct-neighbour contact maps** (`.hic` and `.mcool`): consecutive fragments on the same read, joined by one linker
- **All-contacts-per-read maps** (`.hic` and `.mcool`): every fragment pair within a read
- **A sister-nucleosome ligation track** (bigWig): overlapping fragments on the same read, a readout of ligation between sister chromatids
- **Tables for quantification**: direct-neighbour mononucleosome pairs, insert-size distribution and the number of fragments per read

The whole pipeline is in `newprocess_git.txt`. It is a list of shell commands to run in order from the project folder, not a script with arguments.

---

## Requirements

### Software

| Tool | Used for |
|---|---|
| [LAST](https://gitlab.com/mcfrith/last) (`lastdb`, `lastal`) | Finding linker and adapter oligos in reads. If the default install fails: `conda install -c "bioconda/label/cf201901" last` |
| GNU `parallel` (incl. `parsort`) | Running `lastal` in parallel; parallel sorting |
| `perl` | `SCRIPTS/maf_bcsplit_IW.pl` (parses LAST MAF output) |
| `mawk` and `awk` | Most of the table work |
| GNU coreutils (`gsplit`) | Splitting the GTF into 5 parts (on macOS: `brew install coreutils`) |
| [seqkit](https://bioinf.shenwei.me/seqkit/) | Cutting fragments out of reads |
| [minimap2](https://github.com/lh3/minimap2) | Alignment (`map-ont` preset) |
| [samtools](http://www.htslib.org/) | BAM filtering and sorting |
| [bedtools](https://bedtools.readthedocs.io/) | `bamtobed`, `makewindows`, `overlap`, `genomecov` |
| [ripgrep](https://github.com/BurntSushi/ripgrep) (`rg`) | Removing 2micron and chrM |
| `bedGraphToBigWig` (UCSC) | bigWig tracks |
| [cooler](https://github.com/open2c/cooler) | `.cool` and `.mcool` maps |
| Java + [Juicer tools](https://github.com/aidenlab/juicer) (`juicer_tools.jar`) | `.hic` maps |
| Python 3 | `Readinfobed--pairs--CADC.py`, `nuc_neighbour_interactions.py` |

### Input files and folder layout

```
project/
├── fastq/                       # raw reads: *.fastq.gz
├── Oligo_index/
│   └── DNABarcode.txt           # oligo FASTA (see below)
├── SCRIPTS/
│   └── maf_bcsplit_IW.pl
├── sacCer3.fa                   # reference genome
├── sacCer2.chrsize3.txt         # chromosome sizes (also read from the juicer references folder)
├── Readinfobed--pairs--CADC.py
└── nuc_neighbour_interactions.py   (+ centromere and Mcd1 peak BED files)
```

`Oligo_index/DNABarcode.txt` contains:

```
>cad_C1
GTCGCCTACCTACGCGCGTAGGTAGGCGAC
>Nano_Y
CCTGTACTTCGTTCAGTTACGTATTGCT
```

`cad_C1` is the 30-nt CAD-C linker. It is its own reverse complement, so it is found on the `+` strand whichever way it was read. `Nano_Y` is the nanopore adapter.

### Hard-coded paths to edit

- `/Users/axeldelamarre/juicer/references/sacCer2.chrsize3.txt` (bins for cooler)
- `/Users/axeldelamarre/juicer/CPU/common/juicer_tools.jar`
- `-t 20` (minimap2) and `-@16` (samtools) thread counts

---

## Pipeline steps

### 1. Pool reads and find oligos

```bash
lastdb Oligo_index/DNABarcode.txt Oligo_index/DNABarcode.txt
cat fastq/*.fastq.gz > fastq/allreads.fastq.gz && gunzip fastq/allreads.fastq.gz
cat fastq/*.fastq | parallel --pipe --recstart '\n@' -N10000 lastal -Q 1 Oligo_index/DNABarcode.txt > out
perl SCRIPTS/maf_bcsplit_IW.pl out | grep + > maf_out_plus.txt
```

All FASTQ files are pooled into `fastq/allreads.fastq`. `lastal` aligns the oligos to the reads in chunks of 10,000 reads. The Perl script converts the MAF output into a comma-separated table, and only `+` strand hits are kept.

### 2. Define fragments between linkers

```
maf_out_plus.txt → maf_linkers.txt → sortedMAF_linkers.txt → maf_nucs.txt
```

1. Hits are sorted by read ID and linker position, keeping `readID, linker_start, linker_end, read_length`.
2. A dummy "linker" is added at the end of each read (position = read length), so the last fragment of each read is kept.
3. For consecutive hits on the same read, the fragment runs from the end of one hit to the start of the next.
4. Only fragments of **13–1,000 nt** are kept → `maf_nucs.txt` (`readID, start, end, length`).

### 3. Summary tables

| File | Content |
|---|---|
| `insert_freq.txt` | Frequency table of fragment (insert) sizes |
| `read_ID_countsq.txt` | Number of reads carrying 1, 2, 3… fragments |

### 4. Extract fragment sequences

`maf_nucs.txt` is converted into a GTF (`GTF_maf_nucs.txt`). It is split into 5 parts because the full file is too big for seqkit in one go. `seqkit subseq --gtf` then cuts each fragment out of `allreads.fastq`. The results are concatenated into `Maf_nucs.fastq`. Each fragment is named `readID_start-end:+`, which keeps its read of origin and its position in the read.

### 5. Align and filter

```bash
minimap2 -x map-ont -a --secondary=no -t 20 sacCer3.fa Maf_nucs.fastq \
  | samtools view -F 2048 -b | samtools sort -@16 > alignment.bam
bedtools bamtobed -i alignment.bam | mawk '$5 > 40' | ... > alignment_q40.bed
```

- Secondary and supplementary alignments are removed.
- Only alignments with **MAPQ > 40** are kept.
- The fragment name is split back into read ID and in-read coordinates.

### 6. Remove hairpin / read-through artefacts

This step produces `alignment_clean.bed`. For reads with **≥ 3 fragments**, the fragments are compared from both ends inward (1 with *n*, 2 with *n*−1, …). The read is treated as a palindrome, i.e. the same molecule read forward and then back on the complementary strand, if every pair:

- is on the same chromosome,
- is on **opposite** strands, and
- has its start **or** end within **±10 bp** of its partner.

For such reads, only the first half of the fragments (⌈*n*/2⌉) is kept. All other reads are kept whole.

### 7. Per-fragment table: `read_info.txt`

One line per mapped fragment, sorted by read and by position in the read:

| Col | Field |
|---|---|
| 1 | chromosome |
| 2 | genomic start |
| 3 | genomic end |
| 4 | fragment length (bp) |
| 5 | fragment midpoint |
| 6 | read ID (hyphens replaced with `_`) |
| 7 | start in read |
| 8 | end in read |
| 9 | strand |

### 8. Pair consecutive fragments

- `paired.bed`: each fragment joined to the next fragment on the same read (18 columns: fragment 1 = cols 1–9, fragment 2 = cols 10–18).
- **Linker filter** → `paired.linkfilt.bed`: the gap between the two fragments in the read (`$16 − $8`) must be **29–31 nt**. That is the size of one linker, so the two fragments were truly ligated to each other.
- **Mononucleosome pairs** → `pairwise.mono.bed`: intra-chromosomal direct neighbours where both fragments are 140–200 bp, with the distance between their midpoints added as col 19. This file is used for the quantifications (step 12).

### 9. Midpoint adjustment

For fragments **≥ 260 bp** (longer than one nucleosome), the midpoint is moved to 83 bp from one end: `start + 83` on `+`, `end − 83` on `−`. This puts the contact on one nucleosome rather than in the middle of a di-nucleosome. The adjusted file, `paired.adjusted.bed`, is used to build the direct-neighbour maps.

### 10. Contact maps

**Direct neighbours (from `paired.adjusted.bed`)**

| Output | How |
|---|---|
| `<folder>.DN.hic` | Juicer short format → `juicer_tools pre`, sacCer3, resolutions 10 bp – 1 Mb |
| `directneighboor.adjusted.cool` / `.mcool` | `cooler cload pairs` at 5 bp bins, `zoomify` |
| `directneighboor.adjusted.10.cool` / `.mcool` | Same at 10 bp bins |

**All contacts per read (from `read_info.txt`)**

`Readinfobed--pairs--CADC.py` writes `read_info.txt.juicer`. After cleaning and sorting, this gives:

| Output | How |
|---|---|
| `<folder>.PCPL.hic` | `juicer_tools pre`, same resolutions |
| `extr.cool` / `.mcool` | `cooler cload pairs` at 5 bp, `zoomify` |

`<folder>` is the name of the current directory (`$(basename $(pwd))`).

### 11. Sister-nucleosome ligation score

Ligation between a nucleosome and its copy on the sister chromatid gives two fragments on the same read that overlap in the genome.

1. Intra-chromosomal direct-neighbour pairs from `paired.linkfilt.bed` → `pariwise.bed`; 2micron and chrM removed → `pairwise.cln.bed`.
2. `bedtools overlap` adds the overlap between the two fragments as col 7; pairs overlapping by > 3 bp are kept → `allolp.bed`.
3. Lengths and ratio are added → `olp.pct.bed`:

   | Col | Field |
   |---|---|
   | 1–3 | fragment 1 (chr, start, end) |
   | 4–6 | fragment 2 (chr, start, end) |
   | 7 | overlap (bp) |
   | 8 | length of fragment 1 |
   | 9 | length of fragment 2 |
   | 10 | mean length |
   | 11 | mean length / overlap |

4. Filter → `olp.pct.filt.bed`:
   - ratio not ≈ 1 (`≤ 0.98` or `≥ 1.02`), which removes pairs of near-identical fragments
   - overlap > 15 bp
   - both fragments 100–1,000 bp
5. The overlapping region itself (largest start to smallest end) → `real-olp4.bed`.
6. Coverage track → `real-olp4.bedgraph` / `real-olp4.bigwig`.
7. CPM track → `real-olp4.cpm.bedgraph` / `real-olp4.cpm.bigwig`, normalised to the number of lines in `read_info.txt` (mapped fragments) per million.

### 12. N to N+1 vs N to N-trans quantification

Run `nuc_neighbour_interactions.py` following its own instructions. It needs BED files; the centromere and Mcd1 stringent peak-call files are provided.

---

## Main output files

| File | Content |
|---|---|
| `read_info.txt` | All mapped, filtered fragments with their read of origin |
| `paired.linkfilt.bed` | Direct-neighbour pairs separated by one linker |
| `pairwise.mono.bed` | Direct-neighbour mononucleosome pairs, with midpoint distance |
| `<folder>.DN.hic`, `directneighboor.adjusted*.mcool` | Direct-neighbour contact maps |
| `<folder>.PCPL.hic`, `extr.mcool` | All-contacts-per-read maps |
| `real-olp4.bigwig`, `real-olp4.cpm.bigwig` | Sister-nucleosome ligation tracks |
| `insert_freq.txt`, `read_ID_countsq.txt` | QC tables |

---

## Disk space

Two steps delete intermediate files, but only if the next output is larger than a set size. This is a crude check that the step before worked:

| After | If larger than | Deletes |
|---|---|---|
| `maf_nucs.txt` | 5 GB | linker tables, `maf_out_plus.txt` |
| `read_info.txt` | 1 GB | `alignment_dedup.split.s.bed`, `alignment_clean.bed` |

With a smaller dataset nothing is deleted. Other large intermediates are always kept and can be removed by hand once the run is done: `out`, `fastq/allreads.fastq`, `Maf_out*.fastq`, `Maf_nucs.fastq`, `trim_Maf_nucs.fastq`, `xa*` and `alignment.bam` (keep the BAM if you want to go back to the alignments).

---

## Running on Linux

The pipeline was written on macOS. On Linux:

- `stat -f%z FILE` → `stat -c%s FILE`
- `gsplit` → `split`
- Change the `/Users/...` paths

---

## Notes

- **Re-running in the same folder:** `maf_linkers1.txt` is written with `>>`, so delete it first or its lines will be duplicated. `gunzip` also stops if `fastq/allreads.fastq` already exists.
- **Last read in the file:** the command that adds the read-end line has no `END` block, so the very last read never gets one and loses its final fragment. This affects one read only.
- **Midpoint adjustment direction:** the same strand rule is applied to both fragments of a pair. On the read, the linker is at the 3′ end of fragment 1 and the 5′ end of fragment 2. For fragment 1, the adjusted midpoint is therefore on the nucleosome away from the ligation junction, and for fragment 2 on the one next to it.
- **Genome naming:** reads are aligned to sacCer3 and the `.hic` files are built as `sacCer3`, but the chromosome-size file is named `sacCer2.chrsize3.txt`. Its chromosome lengths must match sacCer3.
- **`trim_Maf_nucs.fastq`** is not used: minimap2 runs on `Maf_nucs.fastq`, whose read names carry the in-read coordinates needed later.
