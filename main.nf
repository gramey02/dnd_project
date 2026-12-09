#!/usr/bin/env nextflow

// workflow to run D&D target identification pipeline

// workflow block
workflow {

    // check that the exon file parameter is set
    if (!params.exon_file) {
        error "Missing required parameter: --exon_file (or use a profile that sets it, e.g. -profile wynton)"
    }

    // split genes into batches
    batch_files = SPLIT_EXONS(file(params.exon_file, checkIfExists: true)).flatten()
    chrom_batchfile = batch_files.map{batch_file -> [batch_file.name.tokenize("_")[1], batch_file]}
    chrom_batchfile.view()

}

// process blocks
process SPLIT_EXONS {
    label 'python'
    label 'process_single'

    input:
    path exon_file

    output:
    path "batch_*.csv"

    script:
    """
    split_exons.py --exon_file ${exon_file} --batch_size ${params.gene_batch_size}
    """

}