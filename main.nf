#!/usr/bin/env nextflow

// workflow to run D&D target identification pipeline

// workflow block
workflow {

    // check that the exon file parameter is set
    if (!params.exon_file) {
        error "Missing required parameter: --exon_file (or use a profile that sets it, e.g. -profile wynton)"
    }
    // check that the biotypes parameter is set
    if (!params.transcript_biotypes) {
        error "Missing required parameter: --transcript_biotypes (comma-separated list, e.g. protein_coding,nonsense_mediated_decay)"
    }

    // split genes into batches
    batch_files = SPLIT_EXONS(file(params.exon_file, checkIfExists: true)).flatten()
    chrom_batchfile = batch_files.map{batch_file -> [batch_file.name.tokenize("_")[1], batch_file]}
    chrom_batchfile_af = chrom_batchfile.map{chrom, batch_file -> [chrom, batch_file, file("${params.af_dir}/TGP_${chrom}_afs.txt", checkIfExists: true)]}
    
    // find indel (exon disruption) variants, one task per batch
    INDELS_FIND(chrom_batchfile_af)
    // one item per gene: [gene, strategy, tsv]
    indel_gene_files = INDELS_FIND.out.gene_files.flatten().map{tsv->[tsv.name.replace('.indels.tsv',''), 'indels', tsv]}
    indel_gene_files.view()
    // combine every batch's summary into one file
    INDELS_FIND.out.summary.collectFile(name: 'indels_summary.tsv', keepHeader: true, skip: 1, sort: true, storeDir: params.outdir)
    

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

process INDELS_FIND {
    label 'python'
    label 'process_low'

    input:
    tuple val(chrom), path(exon_batch), path(af_file)

    output:
    path "*.indels.tsv", emit: gene_files
    path "indels_summary.tsv", emit: summary

    script:
    """
    find_indel_variants.py --exon_file ${exon_batch} --af_file ${af_file} --chrom ${chrom} --af_limit ${params.af_limit} --biotypes "${params.transcript_biotypes}"
    """
}