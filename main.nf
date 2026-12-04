#!/usr/bin/env nextflow
// Phase 4 – première étape : mesurer la profondeur de séquençage de chaque isolat
// et appliquer la règle de contrôle qualité fixée en phase 3 (exclusion sous 20x).

// Étape 1 : statistiques des lectures (nombre de bases séquencées) avec SeqKit
process SEQKIT_STATS {
    tag "$sample"                                   // affiche le nom de l'isolat dans le suivi
    container 'quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0'   // vérifier ce tag sur quay.io
    publishDir "${params.outdir}/seqkit", mode: 'copy'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}.stats.tsv")

    script:
    """
    seqkit stats --tabular --all ${reads} > ${sample}.stats.tsv
    """
}

// Étape 2 : profondeur = bases séquencées / taille du génome, puis statut QC
process DEPTH_QC {
    tag "$sample"
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(sample), path(stats)

    output:
    path("${sample}.depth.tsv")

    script:
    """
    awk -v s=${sample} -v g=${params.genome_size} -v m=${params.min_depth} -F'\\t' '
      NR==1 { for (i=1; i<=NF; i++) if (\$i == "sum_len") c = i; next }
      { d = \$c / g; statut = (d >= m) ? "conforme" : "exclu";
        printf "%s\\t%d\\t%.1f\\t%s\\n", s, \$c, d, statut }
    ' ${stats} > ${sample}.depth.tsv
    """
}

workflow {
    // Lire la feuille d'échantillons : une ligne par isolat (nom, chemin du FASTQ)
    reads_ch = Channel.fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, file(row.fastq)) }

    SEQKIT_STATS(reads_ch)
    DEPTH_QC(SEQKIT_STATS.out)

    // Rassembler tous les isolats dans un seul tableau
    DEPTH_QC.out.collectFile(
        name: 'profondeur.tsv',
        storeDir: params.outdir,
        seed: "isolat\tbases\tprofondeur_x\tstatut\n"
    )
}
