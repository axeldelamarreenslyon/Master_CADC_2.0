# CAD-C nanopore processing pipeline

This pipeline processes CAD-C data from Oxford Nanopore sequencing. It splits each long read into its individual nucleosome-sized fragments at the ligated linker. It keeps the read ID, so you always know which nucleosomes were ligated together. The fragments are then mapped to the yeast genome, and the pipeline builds:

- **Direct-neighbour contact maps** (`.hic` and `.mcool`): consecutive fragments on the same read, joined by one linker
- **All-contacts-per-read maps** (`.hic` and `.mcool`): every fragment pair within a read
- **A sister-nucleosome ligation track** (bigWig): overlapping fragments on the same read, a readout of ligation between sister chromatids
- **Tables for quantification**: direct-neighbour mononucleosome pairs, insert-size distribution and the number of fragments per read

The commands below are run in order from the project folder.
Once all the steps are setup, one can simply run 
```bash
source process.txt
```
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

## Pipeline

### 1. Pool reads and find oligos

Build the LAST index of the oligos:

```bash
lastdb Oligo_index/DNABarcode.txt Oligo_index/DNABarcode.txt
```

Pool all reads into `fastq/allreads.fastq`:

```bash
cat fastq/*.fastq.gz > fastq/allreads.fastq.gz
gunzip fastq/allreads.fastq.gz
```

Align the oligos to the reads with `lastal`, in chunks of 10,000 reads. `maf_bcsplit_IW.pl` parses the MAF output into a comma-separated table, and only `+` strand hits are kept:

```bash
cat fastq/*.fastq | parallel --pipe  --recstart '\n@' -N10000  lastal -Q 1 Oligo_index/DNABarcode.txt  > out

perl SCRIPTS/maf_bcsplit_IW.pl out | grep + > maf_out_plus.txt
```

### 2. Define fragments between linkers

Sort by read ID, then by linker position (column 4). Keep read ID, linker start, linker end and read length:

```bash
sort  -t',' -k1,1 -k4,4n  maf_out_plus.txt | awk -F, -v OFS='\t' '{print $1,$4,$5,$7}'> maf_linkers.txt
```

Add one extra line per read so that the read end is captured (there is no linker at the end of a read). When the read ID changes, the previous read's ID and end position are printed:

```bash
mawk 'id != $1 {print id,pv2,pv2,pv2} {id=$1; pv2=$4}' maf_linkers.txt | sed 's/ /\t/g'  >> maf_linkers1.txt

cat maf_linkers.txt maf_linkers1.txt > maf_linkers2.txt

sort -k1,1 -k2,2n  maf_linkers2.txt > sortedMAF_linkers.txt
```

For consecutive lines from the same read, the fragment runs from the end of the upper linker to the start of the lower one. Fragments of **13–1,000 nt** are kept:

```bash
mawk 'id==$1 {print id,pv,$2,$2-pv} {id=$1; pv=$3}' sortedMAF_linkers.txt | mawk '$4 > 12 && $4 < 1001' | sed 's/ /\t/g' > maf_nucs.txt

[ $(stat -f%z maf_nucs.txt) -gt 5000000000 ] && rm sortedMAF_linkers.txt maf_linkers2.txt maf_linkers1.txt maf_linkers.txt maf_out_plus.txt
```

`maf_nucs.txt` columns: read ID, fragment start, fragment end, fragment length.

### 3. Summary tables

Frequency table of insert sizes (between linkers):

```bash
mawk -F '\t' '{freq[$4]++} END{for (i in freq) print i, freq[i]}' maf_nucs.txt | sort -k1,1n > insert_freq.txt
```

Make a GTF table for seqkit:

```bash
mawk -v OFS='\t' '{print $1,"cad_C","nuc",$2,$3,$6=".",$7="+",$8=".",$9="."}' maf_nucs.txt > GTF_maf_nucs.txt
```

Frequency table of the number of inserts (nucleosomes) per read:

```bash
cut -f1 <  GTF_maf_nucs.txt | uniq -c | awk -F ' ' '{freq[$1]++} END{for (i in freq) print i, freq[i]}'| sort -t'\t' -k1,1n -k2,1n  > read_ID_countsq.txt
```

### 4. Extract fragment sequences

The GTF is split into 5 parts because it is too big for seqkit in one go:

```bash
gsplit -n 5 GTF_maf_nucs.txt

seqkit subseq --gtf xaa fastq/allreads.fastq > Maf_outa.fastq
seqkit subseq --gtf xab fastq/allreads.fastq > Maf_outb.fastq
seqkit subseq --gtf xac fastq/allreads.fastq > Maf_outc.fastq
seqkit subseq --gtf xad fastq/allreads.fastq > Maf_outd.fastq
seqkit subseq --gtf xae fastq/allreads.fastq > Maf_oute.fastq

cat Maf_out*.fastq > Maf_nucs.fastq

mawk 'NR%4==1{sub(/_.*/,"")} {print}' Maf_nucs.fastq > trim_Maf_nucs.fastq
```

Each fragment in `Maf_nucs.fastq` is named `readID_start-end:+`, which keeps its read of origin and its position in the read.

### 5. Align and filter

Align with minimap2, removing secondary and supplementary alignments:

```bash
minimap2 -x map-ont -a --secondary=no -t 20 sacCer3.fa Maf_nucs.fastq | samtools view -F 2048 -b | samtools sort -@16 > alignment.bam
```

Convert to BED, keep **MAPQ > 40**, and split the fragment name back into read ID and in-read coordinates:

```bash
bedtools bamtobed -i alignment.bam | mawk '$5 > 40' | sed 's/_\([0-9]*-[0-9]*:[-+]\)/ \1/' | parsort -k4,4 -k1,1 -k2,2n > alignment_q40.bed
```

### 6. Remove hairpin / read-through artefacts

For reads with **≥ 3 fragments**, the fragments are compared from both ends inward (1 with *n*, 2 with *n*−1, …). The read is treated as a palindrome, i.e. the same molecule read forward and then back on the complementary strand, if every pair is on the same chromosome, on **opposite** strands, and has its start **or** end within **±10 bp** of its partner. For such reads, only the first half of the fragments (⌈*n*/2⌉) is kept. All other reads are kept whole.

```bash
sort -k4,4 -k5,5n alignment_q40.bed | \
mawk '{
    if ($4 != curread && NR > 1) {
        n = cnt
        half = int(n/2)
        is_hp = (n >= 3)
        for (i=1; i<=half && is_hp; i++) {
            j = n-i+1
            start_ok = (start[i] >= start[j]-10 && start[i] <= start[j]+10)
            end_ok   = (end[i]   >= end[j]-10   && end[i]   <= end[j]+10)
            if (chr[i]!=chr[j] || strand[i]==strand[j] || !(start_ok || end_ok)) is_hp=0
        }
        limit = is_hp ? int((n+1)/2) : n
        for (i=1; i<=limit; i++) print buf[i]
        for (i=1; i<=n; i++) delete buf[i]
        cnt=0
    }
    curread=$4; cnt++
    buf[cnt]=$0; chr[cnt]=$1; start[cnt]=$2; end[cnt]=$3; strand[cnt]=$7
}
END {
    n=cnt; half=int(n/2); is_hp=(n>=3)
    for (i=1; i<=half && is_hp; i++) {
        j=n-i+1
        start_ok = (start[i] >= start[j]-10 && start[i] <= start[j]+10)
        end_ok   = (end[i]   >= end[j]-10   && end[i]   <= end[j]+10)
        if (chr[i]!=chr[j] || strand[i]==strand[j] || !(start_ok || end_ok)) is_hp=0
    }
    limit = is_hp ? int((n+1)/2) : n
    for (i=1; i<=limit; i++) print buf[i]
}' > alignment_clean.bed
```

### 7. Per-fragment table: `read_info.txt`

Split the read name into UUID, query start, query end and strand:

```bash
mawk -F'\t' 'BEGIN{OFS="\t"} {
  split($4, b, " ")        # b[1]=UUID , b[2]="655-793:+"
  split(b[2], c, /[-:]/)   # c[1]=655 , c[2]=793 , c[3]=+ or -
  # chr, start, end, read(UUID), query_start, query_end, strand
  print $1, $2, $3, b[1], c[1], c[2], $6
}' alignment_clean.bed | parsort -t$'\t' -k4,4 -k5,5n > alignment_dedup.split.s.bed
```

Calculate length and midpoint:

```bash
mawk '{gsub(/-/, "_", $4); print $1 "\t" $2 "\t" $3 "\t" $3-$2 "\t" $2+int(($3-$2)/2) "\t" $4 "\t" $5 "\t" $6 "\t" $7}' alignment_dedup.split.s.bed > read_info.txt

[ $(stat -f%z read_info.txt) -gt 1000000000 ] && rm alignment_dedup.split.s.bed paired.linkfilt.bed alignment_dedup.filt.bed alignment_clean.bed
```

`read_info.txt` has one line per mapped fragment, sorted by read and by position in the read:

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

Make pairs of consecutive fragments on one nanopore read (18 columns: fragment 1 = cols 1–9, fragment 2 = cols 10–18):

```bash
mawk -F'\t' '
NR == 1 {
    prev = $0
    prev_key = $6
    next
}
{
    if ($6 == prev_key) {
        print prev "\t" $0
    }
    prev = $0
    prev_key = $6
}
' read_info.txt > paired.bed
```

**Linker filter:** the gap between the two fragments in the read (`$16 − $8`) must be **29–31 nt**, the size of one linker. This makes sure the two fragments are consecutive on the long read:

```bash
mawk '($16 - $8 >= 29) && ($16 - $8 <= 31)' paired.bed > paired.linkfilt.bed

# mawk '($16 - $8 < 29) || ($16 - $8 > 31)' paired.bed > paired.BAD.linkfilt.bed
```

Select direct neighbours on the same chromosome where both fragments are mononucleosome-sized (140–200 bp), adding the distance between their midpoints as col 19. This file is used for the quantifications (step 12):

```bash
mawk '($1==$10 && $4>=140 && $4<=200 && $13>=140 && $13<=200) {print $0 "\t" $14-$5}' paired.linkfilt.bed > pairwise.mono.bed
```

### 9. Midpoint adjustment

For fragments **≥ 260 bp** (longer than one nucleosome), the midpoint is moved to 83 bp from one end: `start + 83` on `+`, `end − 83` on `−`. The adjusted file is used to produce the maps and refine the interaction matrices.

```bash
awk 'BEGIN {OFS="\t"} {
    if ($4 < 260) {
        # Keep $5 as is
    } else {
        if ($9 == "+") {
            $5 = $2 + 83
        } else {
            $5 = $3 - 83
        }
    }
    print
}' paired.linkfilt.bed > paired.adjust1st.bed 

awk 'BEGIN {OFS="\t"} {
    if ($13 < 260) {
        # Keep $14 as is
    } else {
        if ($18 == "+") {
            $14 = $11 + 83
        } else {
            $14 = $12 - 83
        }
    }
    print
}' paired.adjust1st.bed  > paired.adjusted.bed 
```

### 10. Contact maps

`<folder>` in the output names is the name of the current directory (`$(basename $(pwd))`).

#### Direct neighbours

`.hic` map, in Juicer short format:

```bash
mawk '{print $4, $1, $5, 1, $13, $10, $14, 2}' paired.adjusted.bed > paired.adjusted.bed.juicer 
mawk '$2 > $6 {print $5,$6,$7,$8,$1,$2,$3,$4,$9} $2<=$6 {print}' paired.adjusted.bed.juicer | parsort -k2,2d -k6,6d > paired.adjusted.bed.s.juicer
```

`.mcool` maps at 5 bp and 10 bp bins:

```bash
mawk '{print $1 "\t" $5 "\t" $10 "\t" $14}' paired.adjusted.bed > pairs.adjusted
bedtools makewindows -g /Users/axeldelamarre/juicer/references/sacCer2.chrsize3.txt -w 5 > bins.5.txt
cooler cload pairs -c1 1 -p1 2 -c2 3 -p2 4 bins.5.txt pairs.adjusted directneighboor.adjusted.cool
cooler zoomify -r 5N directneighboor.adjusted.cool

bedtools makewindows -g /Users/axeldelamarre/juicer/references/sacCer2.chrsize3.txt -w 10 > bins.10.txt
cooler cload pairs -c1 1 -p1 2 -c2 3 -p2 4 bins.10.txt pairs.adjusted directneighboor.adjusted.10.cool
cooler zoomify -r 10N directneighboor.adjusted.10.cool
```

Build `<folder>.DN.hic`:

```bash
java -Xmx16g -jar /Users/axeldelamarre/juicer/CPU/common/juicer_tools.jar pre paired.adjusted.bed.s.juicer $(basename $(pwd)).DN.hic sacCer3 -r 10,25,33,50,75,100,150,200,300,400,500,1000,2500,5000,7500,10000,15000,20000,30000,50000,100000,250000,500000,1000000
```

#### All contacts per read

`Readinfobed--pairs--CADC.py` writes `read_info.txt.juicer` from `read_info.txt`. It is cleaned, sorted and turned into `<folder>.PCPL.hic`:

```bash
python Readinfobed--pairs--CADC.py

sed "s/'//g" read_info.txt.juicer | awk '{$1=$1; print}' > read_info.txt.sed.juicer 

awk '$2 > $6 {print $5,$6,$7,$8,$1,$2,$3,$4,$9} $2<=$6 {print}' read_info.txt.sed.juicer | parsort -k2,2d -k6,6d > read_info.s.juicer

java -Xmx16g -jar /Users/axeldelamarre/juicer/CPU/common/juicer_tools.jar pre read_info.s.juicer $(basename $(pwd)).PCPL.hic sacCer3 -r 10,25,33,50,75,100,150,200,300,400,500,1000,2500,5000,7500,10000,15000,20000,30000,50000,100000,250000,500000,1000000
```

`.mcool` map at 5 bp bins:

```bash
awk -F' ' '{print $2 "\t" $3 "\t" $6 "\t" $7 "\t"}'  read_info.txt.sed.juicer > pairs 

bedtools makewindows -g /Users/axeldelamarre/juicer/references/sacCer2.chrsize3.txt -w 5 > bins.5.txt

cooler cload pairs -c1 1 -p1 2 -c2 3 -p2 4 bins.5.txt pairs extr.cool 

cooler zoomify -r 5N extr.cool
```

### 11. Sister-nucleosome ligation score

Identifies the long reads that contain overlapping nucleosomes, which reveals ligation between sister chromatids.

Keep intra-chromosomal direct-neighbour pairs, remove 2micron and chrM, and compute the overlap between the two fragments (added as col 7):

```bash
mawk '($1==$10) {print $1 "\t" $2 "\t" $3 "\t" $10 "\t" $11 "\t" $12}' paired.linkfilt.bed > pariwise.bed

rg -v -e '2micron' -e 'chrM' pariwise.bed > pairwise.cln.bed

bedtools overlap -i pairwise.cln.bed -cols 2,3,5,6 >  pairwise.olp.bed
```

Select all overlaps:

```bash
mawk '$1 == $4 && $7 > 3' pairwise.olp.bed > allolp.bed
```

Calculate the overlap ratio. The first 7 columns are printed as they are, then 4 calculated columns are added:

| Col | Field |
|---|---|
| 1–3 | fragment 1 (chr, start, end) |
| 4–6 | fragment 2 (chr, start, end) |
| 7 | overlap (bp) |
| 8 | `$3-$2` = length of fragment 1 |
| 9 | `$6-$5` = length of fragment 2 |
| 10 | mean length (rounded down) |
| 11 | mean length / overlap |

```bash
mawk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "\t" $3-$2 "\t" $6-$5 "\t" int((($3-$2)+($6-$5))/2) "\t"  int((($3-$2)+($6-$5))/2)/$7 }' allolp.bed > olp.pct.bed
```

Counterselect against overlap = mean size. Rows are kept when:

- `$11 <= 0.98 || $11 >= 1.02`: ratio not ≈ 1, which excludes near-identical fragments
- `$7 > 15`: overlap > 15 bp
- `$8` between 100 and 1,000 bp: first fragment
- `$9` between 100 and 1,000 bp: second fragment

```bash
mawk '(($11 <= 0.98 || $11 >= 1.02) && $7 > 15 && $8 >= 100 && $8 <= 1000 && $9 >= 100 && $9 <= 1000)' olp.pct.bed > olp.pct.filt.bed
```

Extract the actual overlap: its start is the larger of the two start positions, and its end the smaller of the two end positions. For example, if fragment 1 starts at 100 and fragment 2 at 150, the overlap starts at 150; if fragment 1 ends at 500 and fragment 2 at 400, it ends at 400.

```bash
awk '{start = ($2 > $5 ? $2 : $5); end = ($3 < $6 ? $3 : $6); print $1 "\t" start "\t" end}' olp.pct.filt.bed > real-olp4.bed
```

Make the coverage profile:

```bash
parsort -k 1,1 real-olp4.bed > real-olp4.s.bed
mawk '($2>1)' real-olp4.s.bed > real-olp4.sf.bed
bedtools genomecov -i real-olp4.sf.bed -g sacCer2.chrsize3.txt -bg > real-olp4.bedgraph
bedgraphtobigwig real-olp4.bedgraph sacCer2.chrsize3.txt real-olp4.bigwig
```

CPM-normalised profile, normalised to the number of lines in `read_info.txt` (mapped fragments) per million:

```bash
mawk -v n="$(wc -l < read_info.txt)" '{print $1 "\t" $2 "\t" $3 "\t" $4/(n/1000000)}' real-olp4.bedgraph > real-olp4.cpm.bedgraph

bedgraphtobigwig real-olp4.cpm.bedgraph sacCer2.chrsize3.txt real-olp4.cpm.bigwig
```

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

## Running on Linux

The pipeline was written on macOS. On Linux:

- `stat -f%z FILE` → `stat -c%s FILE`
- `gsplit` → `split`
- Change the `/Users/...` paths

