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

    // find excision variants
    if ('excision' in edit_strats){

        // The GTF is only needed when we trim windows around neighboring genes.
        if (params.filter_out_nearby_genes && !params.gene_body_file) {
            error "Excision with filter_out_nearby_genes = true needs --gene_body_file defined."
        }
        if (params.filter_out_nearby_genes) {
            // parse the annotation once; storeDir keeps it across runs
            EXCISION_GENE_BODIES(file(params.gene_body_file, checkIfExists: true))
            gene_bodies = EXCISION_GENE_BODIES.out.gene_bodies
        } else {
            // no trimming: hand the window step an empty placeholder so one
            // process block covers both cases
            gene_bodies = file("${projectDir}/assets/NO_FILE", checkIfExists: true)
        }

        // one task per batch: compute each gene's excision window
        EXCISION_WINDOWS(chrom_batchfile, gene_bodies, file(params.exon_file, checkIfExists: true))
        excision_windows = EXCISION_WINDOWS.out.windows
        excision_windows.map { chrom, exon_batch, tsv -> tsv }.collectFile(name: 'excision_windows.tsv', keepHeader: true, skip: 1, sort: true, storeDir: params.outdir)
        // attach each batch's AF file to its own window file
        excision_windows_af = excision_windows.map { chrom, exon_batch, windows -> [chrom, windows, file("${params.af_dir}/TGP_${chrom}_afs.txt", checkIfExists: true)] }
        // now find the variants in each of these windows
        EXCISION_FIND(excision_windows_af)
        EXCISION_FIND.out.summary.collectFile(name: 'excision_variants_summary.tsv', keepHeader: true, skip:1, sort: true, storeDir: params.outdir)
        // one item per gene: [gene, strategy, tsv]
        excision_files = EXCISION_FIND.out.gene_files.flatten().map { tsv -> [tsv.name.replace('.window_vars.tsv', ''), 'excision', tsv] }

        // TODO: temporary. Once EXCISION_PAIRS exists, the strategy entry must
        // come from its output -- these variants have not yet been filtered to
        // pairs that encompass an exon, so they are not excision's answer.

        strategy_files = strategy_files.mix(excision_files)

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

process EXCISION_GENE_BODIES {
    label 'python'
    label 'process_low'
    storeDir(params.gene_bodies_dir)

    input:
    path gtf_file

    output:
    path "gene_bodies.tsv", emit: gene_bodies

    script:
    """
    extract_gene_bodies.py --gtf_file ${gtf_file}
    """
}

process EXCISION_WINDOWS {
    label 'python'
    label 'process_low'

    input:
    tuple val(chrom), path(exon_batch)
    path gene_bodies
    path all_genes

    output:
    tuple val(chrom), path(exon_batch), path("excision_windows.tsv"), emit: windows

    script:
    def restrict = params.filter_out_nearby_genes ? "--gene_body_file ${gene_bodies}" : ''
    """
    find_excision_windows.py --exon_file ${exon_batch} \\
        --all_genes_file ${all_genes} \\
        --upstream_excision_dist ${params.upstream_excision_dist} \\
        --downstream_excision_dist ${params.downstream_excision_dist} \\
        --output excision_windows.tsv \\
        ${restrict}
    """
}

process EXCISION_FIND {
    label 'python'
    label 'process_low'

    input:
    tuple val(chrom), path(window_file), path(af_file)

    output:
    path "*.window_vars.tsv", emit: gene_files
    path "excision_variants_summary.tsv", emit: summary

    script:
    def top_n = params.top_n_common_snps ? "--top_n_common_snps ${params.top_n_common_snps}" : ''
    """
    find_excision_variants.py --window_file ${window_file} --af_file ${af_file} \\
        --chrom ${chrom} --af_limit ${params.af_limit} ${top_n}
    """

}