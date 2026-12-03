#!/usr/bin/env nextflow

// Adapted from https://github.com/ranwez/MACSE_V2_PIPELINES/tree/master/MACSE_BARCODE
// for Nextflow DSL2.

// --- Parameters ---------------------------------------------------------------

params.refAlign    = null
params.seqToAlign  = null
params.geneticCode = null
params.outPrefix   = null
params.chunkSize   = 2000
params.resultdir   = "${projectDir}/RESULTS_ENRICH_${params.outPrefix}"

// --- Processes ----------------------------------------------------------------

process trimSequences {
    tag "${seqF.baseName}"

    input:
        path seqF
        path refAlignFile

    output:
        path "${seqF.baseName}_trim_stat.csv",   emit: trimStat
        path "${seqF.baseName}_NT_trimed.fasta", emit: trimSeq

    script:
    """
    macse -prog trimSequences \\
        -align ${refAlignFile} -gc_def ${params.geneticCode} \\
        -seq ${refAlignFile} -seq_lr ${seqF} \\
        -fs_lr 10 -stop_lr 10 -gap_ext_term 0.1 -gap_op_term 0.7 \\
        -out_NT_trimmed ${seqF.baseName}_NT_trimed.fasta \\
        -out_NT_annotated ${seqF.baseName}_NT_masked.fasta \\
        -out_trim_stat ${seqF.baseName}_trim_stat.csv

    touch ${seqF.baseName}_trim_stat.csv ${seqF.baseName}_NT_trimed.fasta
    """
}

process enrichNoIns {
    tag "${seqFTrimmed.baseName}"

    input:
        path seqFTrimmed
        path refAlignFile

    output:
        path "${seqFTrimmed.baseName}_NT.aln",    emit: enrichAln_NT
        path "${seqFTrimmed.baseName}_AA.aln",    emit: enrichAln_AA
        path "${seqFTrimmed.baseName}_stats.csv", emit: enrichStat
        path "${seqFTrimmed.baseName}_expAA.aln", emit: enrichAln_AAexp
        path "${seqFTrimmed.baseName}_expNT.aln", emit: enrichAln_NTexp

    script:
    """
    if [ -s ${seqFTrimmed} ]; then
        macse -prog enrichAlignment \\
            -align ${refAlignFile} -gc_def ${params.geneticCode} \\
            -seq ${refAlignFile} -seq_lr ${seqFTrimmed} \\
            -fs_lr 10 -stop_lr 10 -gap_ext_term 0.1 -gap_op_term 0.7 \\
            -fixed_alignment_ON -new_seq_alterable_ON \\
            -maxFS_inSeq 2 -maxINS_inSeq 0 -maxSTOP_inSeq 0 \\
            -output_only_added_seq_ON \\
            -out_NT ${seqFTrimmed.baseName}_NT.aln \\
            -out_AA ${seqFTrimmed.baseName}_AA.aln \\
            -out_tested_seq_info ${seqFTrimmed.baseName}_stats.csv
    fi

    if [ -s ${seqFTrimmed.baseName}_NT.aln ]; then
        macse -prog exportAlignment \\
            -align ${seqFTrimmed.baseName}_NT.aln -gc_def ${params.geneticCode} \\
            -codonForInternalFS NNN -charForRemainingFS - \\
            -out_NT ${seqFTrimmed.baseName}_expNT.aln \\
            -out_AA ${seqFTrimmed.baseName}_expAA.aln \\
            -keep_gap_only_sites_ON
        sed -i -e '/^[^>]/s/!/X/g' ${seqFTrimmed.baseName}_expAA.aln
    fi

    # every declared output must exist, even for a chunk that added nothing
    touch ${seqFTrimmed.baseName}_NT.aln ${seqFTrimmed.baseName}_AA.aln \\
          ${seqFTrimmed.baseName}_stats.csv \\
          ${seqFTrimmed.baseName}_expNT.aln ${seqFTrimmed.baseName}_expAA.aln
    """
}

// Concatenate
process mergeAln {
    publishDir params.resultdir, mode: 'copy'
    tag "${outName}"

    input:
        tuple val(outName), path(files, stageAs: 'in/*')

    output:
        path "${outName}"

    script:
    """
    find in/ -type l -o -type f | sort | xargs cat > ${outName}
    """
}

process mergeCsv {
    publishDir params.resultdir, mode: 'copy'
    tag "${outName}"

    input:
        tuple val(outName), path(files, stageAs: 'in/*')

    output:
        path "${outName}"

    script:
    """
    first=\$(find in/ \\( -type l -o -type f \\) -size +0 | sort | head -1)
    if [ -n "\$first" ]; then head -1 "\$first" > ${outName}; else : > ${outName}; fi
    find in/ \\( -type l -o -type f \\) -size +0 | sort | while read -r f; do
        tail -n +2 "\$f" >> ${outName}
    done
    """
}

// --- Workflow -----------------------------------------------------------------

workflow {
    def missing = ['refAlign', 'seqToAlign', 'geneticCode', 'outPrefix'].findAll { name -> !params[name] }
    if (missing) {
        log.info """
        usage: nextflow run P_enrichAlignment_dsl2.nf \\
                   --refAlign ref_alignment_NT.fasta \\
                   --seqToAlign barcoding_seqs_NT.fasta \\
                   --geneticCode genetic_code_number \\
                   --outPrefix PREFIX \\
                   [--chunkSize 2000]

        Pipeline steps:
          1. Trim input sequences against the reference alignment
          2. Enrich the reference alignment with trimmed sequences (no insertions)
          3. Merge all chunk alignments and statistics files
        """.stripIndent()
        error("Missing parameter(s): ${missing.collect { name -> '--' + name }.join(', ')}")
    }

    log.info """
        MACSE P_enrichAlignment pipeline running ...
        =============================================
        refAlign    : ${params.refAlign}
        seqToAlign  : ${params.seqToAlign}
        outPrefix   : ${params.outPrefix}
        geneticCode : ${params.geneticCode}
        chunkSize   : ${params.chunkSize}
        resultdir   : ${params.resultdir}
    """.stripIndent()

    file(params.resultdir).mkdirs()

    def fasta_split = channel
        .fromPath(params.seqToAlign, checkIfExists: true)
        .splitFasta(by: (params.chunkSize as String).toInteger(), file: true)

    def refAlign = file(params.refAlign, checkIfExists: true)

    trimSequences(fasta_split, refAlign)
    enrichNoIns(trimSequences.out.trimSeq, refAlign)

    def p = params.outPrefix
    def alns = enrichNoIns.out.enrichAln_NT.collect().map    { files -> [ "${p}_alignAll_NT.aln", files ] }
        .mix( enrichNoIns.out.enrichAln_AA.collect().map    { files -> [ "${p}_alignAll_AA.aln", files ] } )
        .mix( enrichNoIns.out.enrichAln_NTexp.collect().map { files -> [ "${p}_alignAll_NT_exp_noFS.aln", files ] } )
        .mix( enrichNoIns.out.enrichAln_AAexp.collect().map { files -> [ "${p}_alignAll_AA_exp_noFS.aln", files ] } )
    mergeAln(alns)

    def csvs = enrichNoIns.out.enrichStat.collect().map { files -> [ "${p}_enrich_info.csv", files ] }
        .mix( trimSequences.out.trimStat.collect().map { files -> [ "${p}_preTrimingStat.csv", files ] } )
    mergeCsv(csvs)
}
