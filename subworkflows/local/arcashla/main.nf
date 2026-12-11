include { ARCASHLA_EXTRACT } from '../../../modules/local/arcashla/extract'
include { ARCASHLA_VALIDATE_FASTQ } from '../../../modules/local/arcashla/validate'
include { ARCASHLA_GENOTYPE } from '../../../modules/local/arcashla/genotype'
include { ARCASHLA_COMBINE } from '../../../modules/local/arcashla/combine'

workflow ARCASHLA {

    take:
    ch_rna_samplesheet
    ch_arcashla_reference // channel: value(path) - prepared arcasHLA reference directory (--arcashla_reference_dir); a value channel so every sample reuses it

    main:

    ARCASHLA_EXTRACT(ch_rna_samplesheet)

    ch_extracted_reads = ARCASHLA_EXTRACT.out.reads
        .map { meta, read1, read2 -> [ meta, [ read1, read2 ] ] }

    ARCASHLA_VALIDATE_FASTQ(ch_extracted_reads)

    ARCASHLA_GENOTYPE(ARCASHLA_VALIDATE_FASTQ.out.reads, ch_arcashla_reference)

    // .out.genotype channel emits one item per sample:
    // a metadata map and a JSON file path, such as: [ [id: 'sample1'], sample1_json ]
    ch_genotype_json = ARCASHLA_GENOTYPE.out.genotype
        .map { meta, genotype_json -> [ meta.id, genotype_json ] } // Keep only the sample ID and file
        .collect(flat: false) // Wait until all genotype results have arrived, then emits one list:
        .map { rows ->
            // Stabilize both process inputs before hashing, keeping each
            // sample paired with its JSON regardless of completion order.
            def sorted_rows = rows.sort { a, b -> a[0] <=> b[0] } // The sorting expression compares the sample IDs using `<=>` Groovy operator
            [ // Extract the IDs and files into separate, aligned lists:
                sorted_rows.collect { row -> row[0] }, // list of sample IDs
                sorted_rows.collect { row -> row[1] }  // list fo corresponding JSONs
            ]
        }

    ARCASHLA_COMBINE(ch_genotype_json)

    ch_versions = ARCASHLA_EXTRACT.out.versions
        .mix(ARCASHLA_VALIDATE_FASTQ.out.versions)
        .mix(ARCASHLA_GENOTYPE.out.versions)
        .mix(ARCASHLA_COMBINE.out.versions)

    emit:
    reads             = ARCASHLA_VALIDATE_FASTQ.out.reads
    validation_logs   = ARCASHLA_VALIDATE_FASTQ.out.logs
    genotypes         = ARCASHLA_GENOTYPE.out.genotype
    genotype_logs     = ARCASHLA_GENOTYPE.out.log
    combined_genotype = ARCASHLA_COMBINE.out.csv
    combined_manifest = ARCASHLA_COMBINE.out.manifest
    hla_region_bam    = ARCASHLA_EXTRACT.out.bam // channel: [ val(meta), path("*.mhc.namesort.bam") ], meta.id == rna_id - HLA-region-restricted, primary-alignment-only, name-sorted BAM (pre-FASTQ-conversion intermediate), not the reads/FASTQ output above
    versions          = ch_versions
}
