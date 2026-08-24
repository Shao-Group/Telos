# Telos example data

This directory contains an 8.1 MB PacBio long-read example generated from 2 Mb
regions on chr1 and chr11 of ENCFF694DIE. It is only for checking prediction with
the pretrained PacBio models.

After installing Telos and extracting the pretrained PacBio model bundle:

```bash
telos predict \
  --bam examples/data/reads.bam \
  --gtf examples/data/assembly.gtf \
  --model-dir /path/to/telos-models-pacbio-v2.0.0/models \
  --config /path/to/telos-models-pacbio-v2.0.0/config.yaml \
  --outdir out/pretrained-pacbio \
  --backend both
```

Replace `/path/to` with the location where you extracted the pretrained PacBio
model bundle. The command scores all 108 transcripts using both model backends.

Against the bundled gffcompare labels, this fixture produced 71.3% transcript
accuracy with RF and 73.2% with XGBoost. 

## How the data were generated

The fixture was built with standard command-line tools, without custom extraction code.
Given a coordinate-sorted ENCFF694DIE BAM and the GENCODE v49 basic GTF:

```bash
SOURCE_BAM=sample_data/pacbio/ENCFF694DIE/align/aln.sorted.bam
REFERENCE_GTF=sample_data/annotation/gencode.v49.primary_assembly.basic.annotation.gtf
OUT=examples/data
mkdir -p "$OUT"

samtools view -bh "$SOURCE_BAM" \
  chr1:160500000-162500000 \
  chr11:94500000-96500000 |
  samtools sort -o "$OUT/reads.bam" -
samtools index "$OUT/reads.bam"

stringtie "$OUT/reads.bam" -L -p 4 -o "$OUT/assembly.gtf"

awk 'BEGIN { FS=OFS="\t" }
     /^#/ { next }
     ($1 == "chr1" && $4 <= 162500000 && $5 >= 160500000) ||
     ($1 == "chr11" && $4 <= 96500000 && $5 >= 94500000)' \
  "$REFERENCE_GTF" > "$OUT/reference.gtf"

gffcompare \
  -r "$OUT/reference.gtf" \
  -o "$OUT/gffcmp" \
  "$OUT/assembly.gtf"
mv "$OUT/gffcmp.assembly.gtf.tmap" "$OUT/assembly.tmap"
```

The resulting files are:

- `reads.bam` and `reads.bam.bai`
- `assembly.gtf`, produced by StringTie 3.0.3
- `reference.gtf`, containing GENCODE records overlapping the two regions
- `assembly.tmap`, produced by gffcompare 0.12.6


