#!/usr/bin/env nextflow

##### Script adapted from https://github.com/ranwez/MACSE_V2_PIPELINES/tree/master/MACSE_BARCODE to work with nextflow 2 #####

nextflow.enable.dsl=2

// ─── Parameters ───────────────────────────────────────────────────────────────

params.refAlign   = null
params.seqToAlign = null
params.geneticCode = null
params.outPrefix  = null
params.resultdir  = "${baseDir}/RESULTS_ENRICH_${params.outPrefix}"

// ─── Help / parameter validation ──────────────────────────────────────────────

def help = false

if (!params.refAlign) {
    log.warn "Please specify the reference alignment using --refAlign"
    help = true
}
if (!params.seqToAlign) {
    log.warn "Please specify the barcoding sequences to be aligned using --seqToAlign"
    help = true
}
if (!params.geneticCode) {
    log.warn "Please specify the genetic code number using --geneticCode"
    help = true
}
if (!params.outPrefix) {
    log.warn "Please specify the output prefix using --outPrefix"
    help = true
}

if (help) {
    log.info """
    usage: nextflow P_enrichAlignment.nf \\
               --refAlign ref_alignment_NT.fasta \\
               --seqToAlign barcoding_seqs_NT.fasta \\
               --geneticCode genetic_code_number \\
               --outPrefix PREFIX \\
    Example 1: nextflow P_enrichAlignment.nf --refAlign Mammalia_COI_final_align_NT.aln \\
                   --seqToAlign Mammalia_BOLD_121180seq_COI.fasta \\
                   --outPrefix Mammals_COI --geneticCode 2

    Example 2: nextflow P_enrichAlignment.nf --refAlign Homo_sapiens_NC_012920_COI_ref.fasta \\
                   --seqToAlign Mammalia_BOLD_121180seq_COI.fasta \\
                   --outPrefix Mammals_COI --geneticCode 2

    For more details see: https://bioweb.supagro.inra.fr/
    or: https://github.com/ranwez/MACSE_V2_PIPELINES/tree/master/MACSE_BARCODE

    Pipeline steps:
      1. Trim input sequences against the reference alignment
      2. Enrich the reference alignment with trimmed sequences (no insertions)
      3. Merge all split alignment chunks and statistics files
    """.stripIndent()
    exit 1
}

log.info """
    MACSE P_enrichAlignment pipeline running ...
    =============================================
    refAlign    : ${params.refAlign}
    seqToAlign  : ${params.seqToAlign}
    outPrefix   : ${params.outPrefix}
    geneticCode : ${params.geneticCode}
    resultdir   : ${params.resultdir}
""".stripIndent()

// ─── Create output directory ───────────────────────────────────────────────────

def resultdir = file(params.resultdir)
resultdir.mkdirs()

// ─── Processes ────────────────────────────────────────────────────────────────

process trimSequences {
    input:
        path seqF
        path refAlignFile

    output:
        path "${seqF.baseName}_trim_stat.csv",    emit: trimStat
        path "${seqF.baseName}_NT_trimed.fasta",  emit: trimSeq

    script:
    """
    macse -prog trimSequences \\
        -align ${refAlignFile} -gc_def ${params.geneticCode} \\
        -seq ${refAlignFile} -seq_lr ${seqF} \\
        -fs_lr 10 -stop_lr 10 -gap_ext_term 0.1 -gap_op_term 0.7 \\
        -out_NT_trimmed ${seqF.baseName}_NT_trimed.fasta \\
        -out_NT_annotated ${seqF.baseName}_NT_masked.fasta \\
        -out_trim_stat ${seqF.baseName}_trim_stat.csv
    """
}

process enrichNoIns {
    input:
        path seqFTrimmed
        path refAlignFile

    output:
        path "${seqFTrimmed.baseName}_NT.aln",      emit: enrichAln_NT
        path "${seqFTrimmed.baseName}_AA.aln",      emit: enrichAln_AA
        path "${seqFTrimmed.baseName}_stats.csv",   emit: enrichStat
        path "${seqFTrimmed.baseName}_expAA.aln",   emit: enrichAln_AAexp
        path "${seqFTrimmed.baseName}_expNT.aln",   emit: enrichAln_NTexp

    script:
    """
    macse -prog enrichAlignment \\
        -align ${refAlignFile} -gc_def ${params.geneticCode} \\
        -seq ${refAlignFile} -seq_lr ${seqFTrimmed} \\
        -fs_lr 10 -stop_lr 10 -gap_ext_term 0.1 -gap_op_term 0.7 \\
        -fixed_alignment_ON -new_seq_alterable_ON \\
        -maxFS_inSeq 2 -maxINS_inSeq 0 -maxSTOP_inSeq 1 \\
        -output_only_added_seq_ON \\
        -out_NT ${seqFTrimmed.baseName}_NT.aln \\
        -out_AA ${seqFTrimmed.baseName}_AA.aln \\
        -out_tested_seq_info ${seqFTrimmed.baseName}_stats.csv

    if [ ! -s ${seqFTrimmed.baseName}_NT.aln ]; then
        touch ${seqFTrimmed.baseName}_expNT.aln
        touch ${seqFTrimmed.baseName}_expAA.aln
    else
        macse -prog exportAlignment \\
            -align ${seqFTrimmed.baseName}_NT.aln -gc_def ${params.geneticCode} \\
            -codonForInternalFS NNN -charForRemainingFS - \\
            -out_NT ${seqFTrimmed.baseName}_expNT.aln \\
            -out_AA ${seqFTrimmed.baseName}_expAA.aln \\
            -keep_gap_only_sites_ON
        sed -i -e '/^[^>]/s/!/X/g' ${seqFTrimmed.baseName}_expAA.aln
    fi
    """
}

process mergeNoInsAln {
    publishDir params.resultdir, mode: 'copy'

    input:
        path nt_alns
        path aa_alns
        path nt_exp_alns
        path aa_exp_alns

    output:
        path "${params.outPrefix}_alignAll_NT.aln"
        path "${params.outPrefix}_alignAll_AA.aln"
        path "${params.outPrefix}_alignAll_NT_exp_noFS.aln"
        path "${params.outPrefix}_alignAll_AA_exp_noFS.aln"

    script:
    """
    cat ${nt_alns}     > ${params.outPrefix}_alignAll_NT.aln
    cat ${aa_alns}     > ${params.outPrefix}_alignAll_AA.aln
    cat ${nt_exp_alns} > ${params.outPrefix}_alignAll_NT_exp_noFS.aln
    cat ${aa_exp_alns} > ${params.outPrefix}_alignAll_AA_exp_noFS.aln
    """
}

process mergeNoInsStat {
    publishDir params.resultdir, mode: 'copy'

    input:
        path stat_files

    output:
        path "${params.outPrefix}_enrich_info.csv"

    script:
    """
    # Write header from first file, then data lines (skip header) from all files
    head -1 \$(ls ${stat_files} | head -1) > ${params.outPrefix}_enrich_info.csv
    for f in ${stat_files}; do
        tail -n +2 \$f >> ${params.outPrefix}_enrich_info.csv
    done
    """
}

process mergeTrimStat {
    publishDir params.resultdir, mode: 'copy'

    input:
        path trim_stat_files

    output:
        path "${params.outPrefix}_preTrimingStat.csv"

    script:
    """
    head -1 \$(ls ${trim_stat_files} | head -1) > ${params.outPrefix}_preTrimingStat.csv
    for f in ${trim_stat_files}; do
        tail -n +2 \$f >> ${params.outPrefix}_preTrimingStat.csv
    done
    """
}

// ─── Workflow ─────────────────────────────────────────────────────────────────

workflow {
    // Split input FASTA into chunks of 100 sequences
    fasta_split = Channel
        .fromPath(params.seqToAlign)
        .splitFasta(by: 100, file: true)

    refAlign_ch = Channel.fromPath(params.refAlign)

    // Step 1: trim each chunk
    trimSequences(fasta_split, refAlign_ch.first())

    // Step 2: enrich alignment for each trimmed chunk
    enrichNoIns(trimSequences.out.trimSeq, refAlign_ch.first())

    // Step 3: merge all chunks
    mergeNoInsAln(
        enrichNoIns.out.enrichAln_NT.collect(),
        enrichNoIns.out.enrichAln_AA.collect(),
        enrichNoIns.out.enrichAln_NTexp.collect(),
        enrichNoIns.out.enrichAln_AAexp.collect()
    )

    mergeNoInsStat(
        enrichNoIns.out.enrichStat.collect()
    )

    mergeTrimStat(
        trimSequences.out.trimStat.collect()
    )
}
