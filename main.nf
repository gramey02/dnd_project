#!/usr/bin/env nextflow

// workflow to run D&D target identification pipeline

// workflow block
workflow {

    // check which edit strategies are running
    println "edit_strats = ${params.edit_strats} (${params.edit_strats.getClass().simpleName})"

    // format edit strategies correctly for boolean checks
    edit_strats = params.edit_strats.toString().split(',').collect { it.trim() }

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
    
    // start an empty channel to hold the per-gene variants (will merge across strategies later)
    strategy_files = channel.empty()

    // find indel (exon disruption) variants, one task per batch
    if ('indels' in edit_strats){
        INDELS_FIND(chrom_batchfile_af)
        INDELS_FIND.out.summary.collectFile(name: 'indels_summary.tsv', keepHeader: true,
                                        skip: 1, sort: true, storeDir: params.outdir)
        // optional NMD filtering, also one task per batch
        indel_files = channel.empty()
        if (params.run_nmd) {
            INDELS_NMD(INDELS_FIND.out.batch_results)
            indel_files = INDELS_NMD.out.gene_files
            // generate summary NMD file
            INDELS_NMD.out.summary.collectFile(name: 'indels_nmd_summary.tsv', keepHeader: true,
                                        skip: 1, sort: true, storeDir: params.outdir)
        } else {
            indel_files = INDELS_FIND.out.batch_results.map { chrom, exon_batch, tsvs -> tsvs }
        }

        // one item per gene: [gene, strategy, tsv], whichever branch produced the files
        indel_gene_files = indel_files
            .flatten()
            .map { tsv -> [tsv.name.replaceAll(/\.indels(_nmd)?\.tsv$/, ''), 'indels', tsv] }
        strategy_files = strategy_files.mix(indel_gene_files)
    }
    
    // find CRISPRoff (epigenetic silencing) variants
    if ('CRISPRoff' in edit_strats){
        // check that the proper cpg and reference genome files are supplied if CRISPRoff is a strategy being executed
        if (!params.cpg_file)         error "CRISPRoff needs --cpg_file defined."
        if (!params.ref_genome_fasta) error "CRISPRoff needs --ref_genome_fasta defined."
        
        // run find crisproff variants
        CRISPROFF_FIND(chrom_batchfile_af, 
        file(params.cpg_file, checkIfExists: true), 
        file(params.ref_genome_fasta, checkIfExists: true), 
        file("${params.ref_genome_fasta}.fai", checkIfExists: true))

        // one item per gene: [gene, strategy, tsv]
        crisproff_files = CRISPROFF_FIND.out.gene_files.flatten().map { tsv -> [tsv.name.replace('.crisproff.tsv', ''), 'crisproff', tsv] }

        // collect files into one summary file
        CRISPROFF_FIND.out.summary.collectFile(name: 'crisproff_summary.tsv', keepHeader: true,
                                        skip: 1, sort: true, storeDir: params.outdir)
        strategy_files = strategy_files.mix(crisproff_files)
    
    }

    // find base edit variants
    if ('base_edits' in edit_strats){
        // run find base edit variants
        BASE_EDITS_FIND(chrom_batchfile_af)
        // one item per gene: [gene, strategy, tsv]
        base_edit_files = BASE_EDITS_FIND.out.gene_files.flatten().map { tsv -> [tsv.name.replace('.base_edits.tsv', ''), 'base_edits', tsv] }
        // collect summary files
        BASE_EDITS_FIND.out.base_editor_metadata.collectFile(name: 'base_edits_variants.tsv', keepHeader: true, skip: 1, sort: true, storeDir: params.outdir)
        BASE_EDITS_FIND.out.per_gene_summary.collectFile(name: 'base_edits_summary.tsv', keepHeader: true, skip:1, sort: true, storeDir: params.outdir)

        strategy_files = strategy_files.mix(base_edit_files)
    }

    // combine output channels from all edit strategies that ran
    strategy_files.view()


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
    tuple val(chrom), path(exon_batch), path("*.indels.tsv"), emit: batch_results
    path "indels_summary.tsv", emit: summary

    script:
    """
    find_indel_variants.py --exon_file ${exon_batch} --af_file ${af_file} --chrom ${chrom} --af_limit ${params.af_limit} --biotypes "${params.transcript_biotypes}"
    """
}

process INDELS_NMD {
    label 'python'
    label 'process_low'

    input:
    tuple val(chrom), path(exon_batch), path(gene_tsvs)

    output:
    path "*.indels_nmd.tsv", emit: gene_files
    path "indels_nmd_summary.tsv", emit: summary

    script:
    def keep_inconsistent = params.keep_inconsistent ? '--keep_inconsistent' : ''
    """
    annotate_nmd.py --exon_file ${exon_batch} --variant_files ${gene_tsvs} --chrom ${chrom} --penultimate_rule ${params.penultimate_rule} --cds_rule ${params.cds_rule} \\
        --exon_length_rule ${params.exon_length_rule} \\
        --biotypes "${params.transcript_biotypes}" \\
        ${keep_inconsistent}
    """
}

process CRISPROFF_FIND {
    label 'python'
    label 'process_low'

    input:
    tuple val(chrom), path(exon_batch), path(af_file)
    path cpg_islands
    path ref_fasta
    path ref_fai

    output:
    path "*.crisproff.tsv",       emit: gene_files
    path "crisproff_summary.tsv", emit: summary

    script:
    """
    find_crisproff_variants.py --exon_file ${exon_batch} --af_file ${af_file} \\
        --chrom ${chrom} --af_limit ${params.af_limit} \\
        --cpg_file ${cpg_islands} --ref_genome_fasta ${ref_fasta} \\
        --promoter_ud ${params.promoter_ud} --promoter_dd ${params.promoter_dd} \\
        --intersection ${params.intersection} --gc_threshold ${params.gc_threshold} \\
        --use_islands ${params.use_islands} --biotypes "${params.transcript_biotypes}"
    """
}

process BASE_EDITS_FIND {
    label 'python'
    label 'process_low'

    input:
    tuple val(chrom), path(exon_batch), path(af_file)

    output:
    path "*.base_edits.tsv", emit: gene_files
    path "base_edits_variants.tsv", emit: base_editor_metadata
    path "base_edits_summary.tsv", emit: per_gene_summary

    script:
    """
    find_base_edit_variants.py --exon_file ${exon_batch} --af_file ${af_file} \\
        --chrom ${chrom} --af_limit ${params.af_limit} --biotypes "${params.transcript_biotypes}" \\
        --acceptor_snp_region "${params.acceptor_snp_region}" --donor_snp_region "${params.donor_snp_region}" --base_editor "${params.base_editor}"
    """
}

process EXCISIONS_FIND {
    label 'python'
    label 'process_single'

    
}