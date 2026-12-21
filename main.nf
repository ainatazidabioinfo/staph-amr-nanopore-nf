#!/usr/bin/env nextflow
// Pipeline de prediction de la resistance aux antibiotiques chez S. aureus
// a partir de lectures longues Oxford Nanopore.
//
// Le pipeline s'execute en DEUX PASSES, car les conteneurs d'assemblage et
// d'analyse ne tiennent pas ensemble sur le disque d'un Codespace :
//
//   1. nextflow run main.nf -resume                    (assemblage)
//      Entree  : assets/samplesheet.csv et les FASTQ
//      Sortie  : results/medaka/*_medaka.fasta
//
//   2. nextflow run main.nf -resume --etape analyse    (analyse)
//      Entree  : results/medaka/*_medaka.fasta (3 Mo par isolat)
//      Sortie  : results/checkm2.tsv, especes.tsv, mlst.tsv, resistances.tsv,
//                bilan_qc.tsv
//
// La seconde passe ne lit ni les FASTQ ni la feuille d'echantillons : elle part des
// fichiers publies par isolat. Les lectures d'un lot peuvent donc etre supprimees des
// son assemblage termine, a condition de retirer aussi ses lignes de la feuille
// d'echantillons. Les tableaux restent complets d'un lot a l'autre.
//
// Les deux passes vivent dans un seul workflow, separees par un simple `if` :
// un workflow nomme prefixerait le nom des process (ASSEMBLAGE:FLYE), ce qui
// changerait l'empreinte des taches et invaliderait tout le cache.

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
    tuple val(sample), path("${sample}.depth.tsv"), env('STATUT')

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
    STATUT=\$(cut -f6 ${sample}.depth.tsv)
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
    tuple val(sample), path("${sample}_flye"), env('MAX_LEN')

    script:
    """
    flye ${params.flye_mode} ${reads} --out-dir ${sample}_flye --threads ${task.cpus} \\
         --genome-size ${params.genome_size} --asm-coverage ${params.asm_coverage}
    MAX_LEN=\$(awk -F'\\t' 'NR>1 && \$2>m {m=\$2} END {print m}' ${sample}_flye/assembly_info.txt)
    """
}

process PLASSEMBLER {
    tag "$sample"
    container 'staphb/plassembler:1.8.5'
    publishDir "${params.outdir}/plassembler", mode: 'copy'
    cpus 4
    memory '14 GB'

    input:
    tuple val(sample), path(reads), path(flye_dir)

    output:
    tuple val(sample), path("${sample}_plassembler")

    script:
    """
    plassembler long -l ${reads} --flye_directory ${flye_dir} \\
        -d /plassembler_db -c ${params.chromosome_min} \\
        -o ${sample}_plassembler -t ${task.cpus}
    """
}

process MEDAKA {
    tag "$sample"
    container 'quay.io/biocontainers/medaka:2.3.0--py312h3050eb1_0'
    publishDir "${params.outdir}/medaka", mode: 'copy'
    cpus 4
    memory '8 GB'

    input:
    tuple val(sample), path(reads), path(flye_dir)

    output:
    tuple val(sample), path("${sample}_medaka.fasta")

    script:
    """
    medaka_consensus -i ${reads} -d ${flye_dir}/assembly.fasta -o medaka_out \\
        -t ${task.cpus} -m ${params.medaka_model}
    cp medaka_out/consensus.fasta ${sample}_medaka.fasta
    """
}

process CHECKM2 {
    tag "$sample"
    container 'quay.io/biocontainers/checkm2:1.1.0--pyhdfd78af_3'
    publishDir "${params.outdir}/checkm2", mode: 'copy'
    cpus 4
    memory '8 GB'

    input:
    tuple val(sample), path(assembly)
    path db

    output:
    path("${sample}.checkm2.tsv")

    script:
    """
    checkm2 predict --input ${assembly} --output-directory ${sample}_checkm2 \\
        --database_path ${db} --threads ${task.cpus}
    tail -n +2 ${sample}_checkm2/quality_report.tsv | awk -v s=${sample} -F'\\t' \\
        '{ printf "%s\\t%s\\t%s\\t%s\\t%.1f\\t%s\\n", s, \$2, \$3, \$6, \$8, \$11 }' > ${sample}.checkm2.tsv
    """
}

process FASTANI {
    tag "$sample"
    container 'quay.io/biocontainers/fastani:1.34--hb66fcc3_7'
    publishDir "${params.outdir}/fastani", mode: 'copy'
    cpus 2
    memory '4 GB'

    input:
    tuple val(sample), path(assembly)
    path reference

    output:
    tuple val(sample), path("${sample}.fastani.tsv"), env('ESPECE')

    script:
    """
    fastANI -q ${assembly} -r ${reference} -o brut.tsv -t ${task.cpus}
    awk -v s=${sample} -F'\\t' \\
      'NR==1 { frac = \$4 / \$5 * 100
               statut = (\$3 >= ${params.min_ani}) ? "S. aureus" : "espece a verifier"
               printf "%s\\t%.2f\\t%.1f\\t%s\\n", s, \$3, frac, statut }
       END   { if (NR==0) printf "%s\\tNA\\tNA\\tespece a verifier (aucun alignement)\\n", s }' brut.tsv > ${sample}.fastani.tsv
    ESPECE=\$(cut -f4 ${sample}.fastani.tsv)
    """
}

process MLST {
    tag "$sample"
    container 'quay.io/biocontainers/mlst:2.35.0--hdfd78af_1'
    publishDir "${params.outdir}/mlst", mode: 'copy'
    cpus 2
    memory '4 GB'

    input:
    tuple val(sample), path(assembly)

    output:
    path("${sample}.mlst.tsv")

    script:
    """
    mlst --scheme ${params.mlst_scheme} --quiet ${assembly} > brut.tsv
    awk -v s=${sample} -F'\\t' \\
      '{ profil = ""
         for (i = 4; i <= NF; i++) profil = profil (i > 4 ? "," : "") \$i
         printf "%s\\t%s\\t%s\\t%s\\n", s, \$2, \$3, profil }' brut.tsv > ${sample}.mlst.tsv
    """
}

process RESFINDER {
    tag "$sample"
    container 'staphb/resfinder:4.7.2'
    publishDir "${params.outdir}/resfinder", mode: 'copy'
    cpus 2
    memory '4 GB'

    input:
    tuple val(sample), path(assembly)

    output:
    path("${sample}.resfinder.tsv")

    script:
    """
    python3 -m resfinder -ifa ${assembly} -o ${sample}_resfinder \\
        -s "${params.resfinder_species}" -acq -c \\
        -l ${params.min_cov} -t ${params.min_id} \\
        -db_res /resfinder_db -db_point /pointfinder_db
    SP=\$(echo "${params.resfinder_species}" | tr ' ' '_')
    [ -f ${sample}_resfinder/PointFinder_results.txt ] || : > ${sample}_resfinder/PointFinder_results.txt
    awk -v s=${sample} -F'\\t' '
      FILENAME ~ /PointFinder_results/ {
        if (\$1 == "Mutation") next
        n = split(\$4, atbs, ",")
        for (i = 1; i <= n; i++) {
          a = tolower(atbs[i]); gsub(/^ +| +\$/, "", a)
          if (a in mut) mut[a] = mut[a] ", " \$1
        else mut[a] = \$1
        }
        next
      }
      /^#/ { next }
      \$3 != "Resistant" && \$3 != "No resistance" { next }
      {
        appui = \$5
        if (appui == "" && \$3 == "Resistant" && \$1 in mut) appui = mut[\$1] " (mutation ponctuelle)"
        printf "%s\\t%s\\t%s\\t%s\\t%s\\n", s, \$1, \$2, \$3, appui
      }
    ' ${sample}_resfinder/PointFinder_results.txt ${sample}_resfinder/pheno_table_\${SP}.txt > ${sample}.resfinder.tsv
    """
}

process BILAN {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path profondeur
    path assemblage
    path checkm2
    path especes

    output:
    path("bilan_qc.tsv")

    script:
    """
    awk -F'\\t' '
      FNR==1 { next }
      FILENAME ~ /profondeur/ { prof[\$1]=\$3; profq[\$1]=\$5; sp[\$1]=\$6
                                if (!(\$1 in vu)) { vu[\$1]=1; ordre[++n]=\$1 } }
      FILENAME ~ /assemblage/ { ctg[\$1]=\$2; sc[\$1]=\$3 }
      FILENAME ~ /checkm2/    { comp[\$1]=\$2; cont[\$1]=\$3; lg[\$1]=\$5 }
      FILENAME ~ /especes/    { ani[\$1]=\$2; se[\$1]=\$4 }
      END {
        for (i=1; i<=n; i++) {
          s = ordre[i]
          statut = "conforme"
          if (sp[s] != "conforme")       statut = "exclu : profondeur insuffisante"
          else if (sc[s] != "complet")   statut = "mis a l ecart : chromosome fragmente"
          else if (se[s] != "S. aureus") statut = "mis a l ecart : espece a verifier"
          printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n", s, prof[s], profq[s],
                 (ctg[s]==""?"NA":ctg[s]), (sc[s]==""?"NA":sc[s]),
                 (comp[s]==""?"NA":comp[s]), (cont[s]==""?"NA":cont[s]), (lg[s]==""?"NA":lg[s]),
                 (ani[s]==""?"NA":ani[s]), statut
        }
      }
    ' ${profondeur} ${assemblage} ${checkm2} ${especes} | sort > corps.tsv
    printf "isolat\\tprofondeur_x\\tprofondeur_Q10_x\\tplus_grand_contig\\tstatut_chromosome\\tcompletude\\tcontamination\\tlongueur_moy_genes\\tani\\tstatut_final\\n" > bilan_qc.tsv
    cat corps.tsv >> bilan_qc.tsv
    """
}


workflow {

    if (params.etape == 'assemblage') {



        // Lire la feuille d'echantillons : une ligne par isolat (nom, chemin du FASTQ)
        def reads_ch = Channel.fromPath(params.samplesheet)
            .splitCsv(header: true)
            .map { row -> tuple(row.sample, file(row.fastq)) }

        // 1. Profondeur et qualite des lectures
        SEQKIT_STATS(reads_ch)
        DEPTH_QC(SEQKIT_STATS.out)

        // Recapitulatif du lot en cours. Les tableaux definitifs, portant sur TOUS les
        // isolats assembles a ce jour, sont reconstruits par la passe 2 a partir des
        // fichiers publies par isolat (results/qc/ et results/flye/).
        DEPTH_QC.out.map { sample, tsv, statut -> tsv }
            .collectFile(
                name: 'profondeur_lot.tsv',
                storeDir: "${params.outdir}/pipeline_info",
                seed: "isolat\tbases\tprofondeur_x\tbases_Q10\tprofondeur_Q10_x\tstatut\n"
            )

        // QC : seuls les isolats conformes en profondeur sont assembles (FAQ de Flye)
        def profondeur_qc = DEPTH_QC.out.branch { sample, tsv, statut ->
            conforme: statut == 'conforme'
            exclu:    true
        }
        profondeur_qc.exclu.view { sample, tsv, statut ->
            "${sample} : profondeur < ${params.min_depth}x, exclu, non assemble"
        }

        // 2. Assemblage des isolats conformes
        def assembler_ch = reads_ch
            .join(profondeur_qc.conforme.map { sample, tsv, statut -> tuple(sample, statut) })
            .map { sample, reads, statut -> tuple(sample, reads) }
        FLYE(assembler_ch)

        // QC : le plus grand contig doit atteindre la taille minimale du chromosome (NCBI).
        // Le statut est calcule une seule fois, puis sert au tableau, au message et a l'aiguillage.
        def flye_statut = FLYE.out.map { sample, dir, max_len ->
            tuple(sample, dir, max_len, max_len.toLong() >= params.chromosome_min ? "complet" : "fragmente")
        }

        flye_statut.map { sample, dir, max_len, st -> "${sample}\t${max_len}\t${st}\n" }
            .collectFile(
                name: 'assemblage_lot.tsv',
                storeDir: "${params.outdir}/pipeline_info",
                seed: "isolat\tplus_grand_contig\tstatut_chromosome\n"
            )

        def flye_qc = flye_statut.branch { sample, dir, max_len, st ->
            complet:   st == "complet"
            fragmente: true
        }

        flye_qc.fragmente.view { sample, dir, max_len, st ->
            "${sample} : plus grand contig ${max_len} pb < ${params.chromosome_min} pb, chromosome fragmente, mis a l'ecart"
        }

        // 3. Plasmides et polissage des isolats au chromosome complet
        def complet_ch = reads_ch.join(flye_qc.complet.map { sample, dir, max_len, st -> tuple(sample, dir) })
        PLASSEMBLER(complet_ch)
        MEDAKA(complet_ch)

    }
    else if (params.etape == 'analyse') {



        // Les assemblages publies par la passe 1 remplacent les FASTQ comme entree
        def dossier = file("${params.outdir}/medaka")
        if (!dossier.exists())
            error "Aucun assemblage dans ${params.outdir}/medaka. Lancez d'abord : nextflow run main.nf -resume"

        // Les deux tableaux de la passe 1 sont reconstruits a partir des fichiers publies
        // par isolat, et non d'un fichier unique : ils restent donc complets meme quand les
        // isolats ont ete assembles en plusieurs lots, et meme si les FASTQ ont ete effaces.
        def profondeur_tsv = Channel.fromPath("${params.outdir}/qc/*.depth.tsv")
            .collectFile(
                name: 'profondeur.tsv',
                storeDir: params.outdir,
                seed: "isolat\tbases\tprofondeur_x\tbases_Q10\tprofondeur_Q10_x\tstatut\n"
            )

        def assemblage_tsv = Channel.fromPath("${params.outdir}/flye/*_flye/assembly_info.txt")
            .map { info ->
                def ech    = info.parent.name.replace('_flye', '')
                def maxlen = info.readLines().drop(1).collect { it.split('\t')[1] as long }.max()
                def st     = maxlen >= params.chromosome_min ? 'complet' : 'fragmente'
                "${ech}\t${maxlen}\t${st}\n"
            }
            .collectFile(
                name: 'assemblage.tsv',
                storeDir: params.outdir,
                seed: "isolat\tplus_grand_contig\tstatut_chromosome\n"
            )

        def analyse_ch = Channel.fromPath("${params.outdir}/medaka/*_medaka.fasta")
            .map { f -> tuple(f.name.replace('_medaka.fasta', ''), f) }

        // 4. Controle qualite de l'assemblage poli (informatif : n'exclut aucun isolat)
        CHECKM2(analyse_ch, file(params.checkm2_db))

        def checkm2_tsv = CHECKM2.out.collectFile(
            name: 'checkm2.tsv',
            storeDir: params.outdir,
            seed: "isolat\tcompletude\tcontamination\tdensite_codante\tlongueur_moy_genes\tnb_genes\n"
        )

        FASTANI(analyse_ch, file(params.ref_genome))

        def especes_tsv = FASTANI.out.map { sample, tsv, esp -> tsv }
            .collectFile(
                name: 'especes.tsv',
                storeDir: params.outdir,
                seed: "isolat\tani\tfraction_alignee\tstatut\n"
            )

        // QC : le typage et la detection des resistances ne portent que sur les isolats
        // dont l'espece est confirmee (un schema MLST applique a une autre espece peut
        // attribuer un ST trompeur)
        def espece_qc = FASTANI.out.branch { sample, tsv, esp ->
            aureus: esp == 'S. aureus'
            autre:  true
        }
        espece_qc.autre.view { sample, tsv, esp ->
            "${sample} : ${esp}, typage et detection des resistances non lances"
        }

        def aureus_ch = analyse_ch
            .join(espece_qc.aureus.map { sample, tsv, esp -> tuple(sample, esp) })
            .map { sample, fasta, esp -> tuple(sample, fasta) }

        // 4a. Typage
        MLST(aureus_ch)

        MLST.out.collectFile(
            name: 'mlst.tsv',
            storeDir: params.outdir,
            seed: "isolat\tschema\tST\tprofil_allelique\n"
        )

        // 4b. Detection des resistances
        RESFINDER(aureus_ch)

        RESFINDER.out.collectFile(
            name: 'resistances.tsv',
            storeDir: params.outdir,
            seed: "isolat\tantibiotique\tclasse\tphenotype_predit\tsupport_genetique\n"
        )

        // 5. Tableau de bilan : une ligne par isolat, avec sa raison.
        // Les deux premiers tableaux viennent de la passe 1, deja sur le disque.
        BILAN(profondeur_tsv, assemblage_tsv, checkm2_tsv, especes_tsv)

    }
    else {
        error "Parametre --etape invalide : '${params.etape}'. Valeurs possibles : assemblage, analyse."
    }
}
