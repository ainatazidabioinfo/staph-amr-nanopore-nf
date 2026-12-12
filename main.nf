#!/usr/bin/env nextflow
// Phase 4 – première étape : mesurer la profondeur de séquençage de chaque isolat
// et appliquer la règle de contrôle qualité fixée en phase 3 (exclusion sous 20x).

// Étape 1 : statistiques des lectures (nombre de bases séquencées) avec SeqKit
process SEQKIT_STATS {
    tag "$sample"                                   // affiche le nom de l'isolat dans le suivi
    container 'quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0'  
    publishDir "${params.outdir}/seqkit", mode: 'copy'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}.stats_all.tsv"), path("${sample}.stats_Q10.tsv")
    script:
    """
    seqkit stats --tabular --all ${reads} > ${sample}.stats_all.tsv
    seqkit seq -Q ${params.min_qual} ${reads} | seqkit stats --tabular --all > ${sample}.stats_Q10.tsv
    """
}

// Étape 2 : profondeur = bases séquencées / taille du génome, puis statut QC
process DEPTH_QC {
    tag "$sample"
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(sample), path(stats_all), path(stats_Q10)

    output:
    path("${sample}.depth.tsv")

    script:
    """
    awk -v s=${sample} -v g=${params.genome_size} -v m=${params.min_depth} -F'\\t' '
      FNR==1                 { for (i=1; i<=NF; i++) if (\$i == "sum_len") c = i; next }
      FILENAME ~ /stats_all/ { all = \$c }
      FILENAME ~ /stats_Q10/ { q10 = \$c }
      END {
        d = all / g; dq = q10 / g
        statut = (d >= m) ? "conforme" : "exclu"
        printf "%s\\t%d\\t%.1f\\t%d\\t%.1f\\t%s\\n", s, all, d, q10, dq, statut
      }
    ' ${stats_all} ${stats_Q10} > ${sample}.depth.tsv
    """
}

process FLYE {
    tag "$sample"
    container 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0'
    publishDir "${params.outdir}/flye", mode: 'copy'
    cpus 4
    memory '14 GB'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}_flye")

    script:
    """
    flye ${params.flye_mode} ${reads} --out-dir ${sample}_flye --threads ${task.cpus} \\
         --genome-size ${params.genome_size} --asm-coverage ${params.asm_coverage}
    """
}

workflow {
    // Lire la feuille d'échantillons : une ligne par isolat (nom, chemin du FASTQ)
    reads_ch = Channel.fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, file(row.fastq)) }

    SEQKIT_STATS(reads_ch)
    FLYE(reads_ch)
    DEPTH_QC(SEQKIT_STATS.out)

    // Rassembler tous les isolats dans un seul tableau
    DEPTH_QC.out.collectFile(
        name: 'profondeur.tsv',
        storeDir: params.outdir,
        seed: "isolat\tbases\tprofondeur_x\tbases_Q10\tprofondeur_Q10_x\tstatut\n"
    )
}
