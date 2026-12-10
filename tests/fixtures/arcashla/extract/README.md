# MHC pair-overlap regression fixture

Synthetic 12-base reads; no external or human sequence data. `reads.sam` is the
source for the coordinate-sorted `mixed.bam` and its BAI. `unmapped_1/2.fastq`
are the sources for the supplied gzipped STAR-style unmapped FASTQs.
`expected.json` lists the original R1/R2 sequences and qualities after reversing
reverse-strand BAM alignments back to FASTQ orientation.

| QNAME                        | Purpose                                                                                                                                     |
| ---------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| `fully`                      | Both mates mapped; reverse R2 tests sequence and quality orientation. Additional secondary/supplementary records carry different sequences. |
| `discordant`                 | Both mates mapped without `PROPER_PAIR`; must survive.                                                                                      |
| `duplicate`                  | Both mates carry `DUP`; shares the original sequences and qualities of `fully` but is a distinct read pair that must survive.               |
| `partial_r1`                 | R1 mapped, R2 unmapped and placed at R1's coordinate; present in both BAM and supplied FASTQs (`10` status).                                |
| `partial_r2`                 | R2 mapped, R1 unmapped and unplaced; present in both sources (`01` status).                                                                 |
| `outside`                    | One mapped mate in the default region and the other at 34 Mb; tests mate retrieval.                                                         |
| `secondary`, `supplementary` | Non-primary-only records; must not contribute to the extracted BAM or FASTQs.                                                               |
| `off_region`                 | Both mates outside the region; must not contribute.                                                                                         |
| `unmapped`                   | Both mates unmapped (`00` status); recovered only from the supplied FASTQs.                                                                 |

The narrow region `chr6:30000300-30000420` selects only the two partially mapped
pairs. Filtering these out of BAM-to-FASTQ conversion leaves valid empty gzip
streams, which must still combine successfully with the supplied FASTQs.
The extracted BAM must retain both alignments of both partially mapped pairs
for its featureCounts consumer.

Regenerate from this directory using the extraction module's pinned image:

```bash
docker run --rm --user "$(id -u):$(id -g)" \
    -v "$PWD:/data" -w /data \
    community.wave.seqera.io/library/htslib_samtools:1.24--d697cfb9dce007cd \
    bash -euo pipefail -c '
        samtools sort --no-PG -o mixed.bam reads.sam
        samtools index mixed.bam
    '
gzip -n -c unmapped_1.fastq > unmapped_1.fastq.gz
gzip -n -c unmapped_2.fastq > unmapped_2.fastq.gz
```

Gzip metadata/compression can vary between writers; the tests assert decompressed
records rather than compressed checksums.
