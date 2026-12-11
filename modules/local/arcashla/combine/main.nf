def arcashlaShellQuote(value) {
    "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

def arcashlaManifestCommands(sample_ids, genotype_jsons) {
    def ids = sample_ids instanceof List ? sample_ids : [sample_ids]
    def jsons = genotype_jsons instanceof List ? genotype_jsons : [genotype_jsons]
    // Keep interpolation on one line: embedded newlines defeat Nextflow's
    // script indentation stripping. Write only when the task actually runs.
    ids.indices.collect { i ->
        "printf '%s\\t%s\\n' ${arcashlaShellQuote(ids[i])} ${arcashlaShellQuote(jsons[i].name)} >> arcashla_manifest.tsv"
    }.join('; ')
}

process ARCASHLA_COMBINE {
    tag "arcasHLA_combined"
    label 'process_single'

    // Shared python3 + R environment, not module-local: see
    // containers/datatools/README.md.
    conda "${projectDir}/containers/datatools/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        "${projectDir}/containers/datatools/datatools.sif" :
        'quay.io/hlarnaseq/datatools:1.1' }"

    publishDir "${params.outdir}/arcashla",
        mode: params.publish_dir_mode,
        saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    input:
    tuple val(sample_ids), path(genotype_jsons)

    output:
    path "arcasHLA_combined.csv", emit: csv
    path "arcashla_manifest.tsv", emit: manifest
    path "versions.yml", emit: versions

    script:
    def manifest = arcashlaManifestCommands(sample_ids, genotype_jsons)
    """
    # See HLA_CONSENSUS for why this guard exists: with no
    # conda/docker/singularity/apptainer profile the task falls back to the
    # host PATH, and an actionable message beats a bare "command not found".
    command -v Rscript >/dev/null 2>&1 || {
        echo "ERROR: Rscript is not available. Run the pipeline with -profile conda, docker, singularity, or apptainer so this module gets the environment declared in containers/datatools/environment.yml." >&2
        exit 127
    }

    : > arcashla_manifest.tsv
    ${manifest}

    combine_arcashla_genotypes.R arcashla_manifest.tsv arcasHLA_combined.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'cat(as.character(getRversion()))')
        jsonlite: \$(Rscript -e 'cat(as.character(packageVersion("jsonlite")))')
        dplyr: \$(Rscript -e 'cat(as.character(packageVersion("dplyr")))')
        tibble: \$(Rscript -e 'cat(as.character(packageVersion("tibble")))')
        stringr: \$(Rscript -e 'cat(as.character(packageVersion("stringr")))')
        purrr: \$(Rscript -e 'cat(as.character(packageVersion("purrr")))')
    END_VERSIONS
    """

    stub:
    def stub_sample_ids = sample_ids instanceof List ? sample_ids : [sample_ids]
    def manifest = arcashlaManifestCommands(sample_ids, genotype_jsons)
    def stub_rows = stub_sample_ids.collect { sample_id ->
        "printf '%s\\n' ${arcashlaShellQuote("HLA-A,01:01,02:01,${sample_id}")} >> arcasHLA_combined.csv"
    }.join('; ')
    """
    : > arcashla_manifest.tsv
    ${manifest}

    printf '%s\\n' 'HLA_gene,allele1_rna,allele2_rna,rna_sample_id' > arcasHLA_combined.csv
    ${stub_rows}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: "unknown"
        jsonlite: "unknown"
        dplyr: "unknown"
        tibble: "unknown"
        stringr: "unknown"
        purrr: "unknown"
    END_VERSIONS
    """
}
