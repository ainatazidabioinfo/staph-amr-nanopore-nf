# staph-amr-nanopore-nf

# Prédiction génomique de la résistance aux antibiotiques chez *Staphylococcus aureus* à partir de séquençage Oxford Nanopore

**Rapport d'étape v1.2 : conception, préparation des données et assemblage**

| | |
| --- | --- |
| **Auteure** | Aïnata Zida, ingénieure bio-informaticienne |
| **Version** | v1.2, décembre 2026 |
| **Statut** | Conception et préparation des données terminées ; implémentation Nextflow en cours (profondeur, assemblage et polissage fonctionnels et validés sur une souche de référence) |
| **Nature du projet** | Projet personnel, sur données publiques |

### Vue d'ensemble de l'étude

```mermaid
flowchart TD
    A["18 isolats de S. aureus<br/>Nanopore R10.4.1, série Lab2"] --> B["Profondeur et qualité des lectures<br/>SeqKit"]
    B -->|"< 20x"| X1["Exclu"]
    B -->|"≥ 20x"| C["Assemblage<br/>Flye"]
    C -->|"chromosome fragmenté<br/>(plus grand contig < 2,2 Mb)"| X2["Mis à l'écart"]
    C -->|"chromosome ≥ 2,2 Mb"| D["Plasmides<br/>Plassembler"]
    C -->|"chromosome ≥ 2,2 Mb"| E["Polissage<br/>Medaka"]
    E --> V["Validation sur souches de référence<br/>dnadiff vs génomes publiés"]
    E --> F["QC de l'assemblage et espèce<br/>CheckM2, FastANI"]
    D --> G
    F --> G["Typage et résistances<br/>mlst, ResFinder"]
    G --> H["Concordance génotype / phénotype<br/>R, 4 antibiotiques"]
    P["Antibiogrammes<br/>EUCAST 2023"] --> H

    classDef prevu stroke-dasharray: 5 5
    classDef ecarte fill:#f5f5f5,stroke:#999,color:#666
    class F,G,H,P prevu
    class X1,X2 ecarte
```

*Traits pleins : étapes implémentées. Pointillés : étapes prévues. En gris : isolats écartés, avec leur raison.*

---

## Résumé

Ce projet vise à identifier les déterminants génétiques de la résistance aux antibiotiques chez *Staphylococcus aureus* à partir de lectures longues Oxford Nanopore, et à évaluer leur concordance avec des antibiogrammes de laboratoire.

Ce rapport couvre les trois phases de conception et la première partie de l'implémentation :

- **Cadrage scientifique** : formulation de l'objectif et des critères de sélection des données, à partir de l'analyse critique de la littérature.
- **Sélection et curation des données** : un jeu public de 18 isolats séquencés en Nanopore R10.4.1 a été retenu. L'audit de ses métadonnées a révélé des incohérences dans 7 des antibiotiques documentés. **4 antibiotiques fiables** ont été conservés.
- **Conception du pipeline** : des règles de contrôle qualité chiffrées et sourcées, et un choix d'outils justifié par des benchmarks publiés et par les contraintes matérielles.
- **Implémentation (phase 4, en cours)** : mesure de la profondeur, assemblage (Flye), récupération des plasmides (Plassembler) et polissage (Medaka) sont implémentés en Nextflow DSL2. Le polissage a été retenu sur mesure : sur la souche de référence SA67, il réduit de 36 % les différences avec le génome publié (section 7.4).

Deux constats sur les données ont orienté l'implémentation : les lectures distribuées par SRA sont des appels de bases préliminaires, de qualité moyenne Q ≈ 9,4 ; et la qualité des assemblages dépend surtout de la profondeur et de la longueur des lectures (section 7). Aucun résultat sur les résistances n'est encore présenté.

---

## 1. Objectif

> Identifier les déterminants génétiques de la résistance aux antibiotiques (gènes acquis, mutations chromosomiques, plasmides) chez *Staphylococcus aureus* à partir de données Nanopore, afin d'**évaluer leur concordance avec les antibiogrammes** et d'**expliquer les discordances**.

La question centrale est donc : **dans quelle mesure le génome permet-il de prédire le phénotype de résistance, et comment expliquer les cas où la prédiction diverge de l'antibiogramme ?**

## 2. État d'avancement

| Phase | Contenu | Livrable | Statut |
| --- | --- | --- | --- |
| 1. Cadrage scientifique | Objectif, revue de la littérature, critères de données | Fiche projet | Terminée |
| 2. Données | Sélection, audit et curation d'un jeu public | Jeu de données justifié | Terminée |
| 3. Stratégie | Schéma d'analyse, règles de QC, choix des outils | Pipeline défendable | Terminée |
| 4. Implémentation | Nextflow DSL2, conteneurs, tests sur un isolat | Pipeline minimal fonctionnel | En cours : profondeur, assemblage et polissage validés sur SA67 |
| 5. Analyse | Concordance génotype / phénotype, discordances | Interprétation critique | En attente |
| 6. Reproductibilité | Tests, documentation, publication | Dépôt GitHub reproductible | En attente |

---

## 3. Cadrage scientifique

### 3.1 Étude de référence

La recherche bibliographique (PubMed) a retenu un article modèle selon deux critères : il combine **analyse génomique et antibiogrammes, avec une étape d'intégration**, et ses **données brutes sont déposées**.

**Kannekens-Jager et al. (2024)** décrivent une épidémie de SARM dans une clinique équine néerlandaise : 16 isolats séquencés en Nanopore (MinION, R9.4.1), CMI mesurées par microdilution (seuils CLSI), détection par ResFinder, comparaison classe d'antibiotiques par classe. L'article a servi de modèle de **méthode**, et ses **limites** ont fixé les critères de données :

| Limite de l'étude de référence | Conséquence pour ce projet |
| --- | --- |
| 16 isolats, tous SARM | Inclure des isolats **sensibles** comme contrôles |
| Deux clones épidémiques (11 ST398, 5 ST612) : observations non indépendantes | Exiger une **diversité génétique** (plusieurs ST) |
| Chimie Nanopore R9.4.1, plus sujette aux erreurs | Privilégier la chimie récente (R10.4.1) |

### 3.2 Règles de comparaison génotype / phénotype

L'analyse de l'étude de référence a fait apparaître quatre règles. L'une vient d'un cas qu'elle présente comme concordant : chez ST398, le gène *dfrK* (résistance au triméthoprime) est présent, alors que l'isolat est sensible à l'association triméthoprime-sulfaméthoxazole.

1. Un gène isolé ne garantit pas la résistance à une **association** de molécules.
2. La résistance ne provient pas uniquement de gènes acquis : les **mutations chromosomiques** doivent être recherchées.
3. La comparaison porte sur **la molécule exacte testée**, pas sur une classe d'antibiotiques.
4. Le génotype indique un **potentiel** ; l'antibiogramme mesure un **résultat**.

### 3.3 Grille d'analyse des discordances

Une discordance entre prédiction et antibiogramme sera analysée à trois niveaux, sans présumer que l'un des deux résultats est exact :

| Niveau | Causes possibles |
| --- | --- |
| Biologique | Gène non exprimé ; gène tronqué ou non fonctionnel ; association de molécules dont une seule est ciblée |
| Bio-informatique | Contamination par une autre espèce porteuse du gène ; seuils de détection inadaptés ; perte d'un plasmide à l'assemblage ; erreur de séquençage, en particulier un indel qui décale le cadre de lecture (section 7.4) |
| Laboratoire | Inoculum inadapté ; résistance hétérogène ; référentiel d'interprétation (CLSI ou EUCAST) |

---

## 4. Données

### 4.1 Stratégie de recherche

Les lectures brutes sont déposées dans SRA ou ENA, mais les antibiogrammes y figurent rarement. La recherche est donc **partie des articles** combinant Nanopore et antibiogrammes, plutôt que des archives de séquences, où la plupart des projets n'ont pas de phénotype associé.

### 4.2 Jeu de données retenu

**Dabernig-Heinz et al. (2025), *Scientific Data*** : jeu de données Nanopore de plusieurs espèces bactériennes (BioProject PRJNA1091452), avec métadonnées et antibiogrammes déposés sur Zenodo.

| Critère | Évaluation |
| --- | --- |
| Lectures Nanopore accessibles | Cellules R10.4.1, chimie V14. Le dépôt SRA contient le signal brut (FAST5) avec des appels de bases préliminaires ; les FASTQ distribués par SRA et ENA en sont extraits. Le modèle de basecalling n'est pas renseigné. Refaire le basecalling demanderait un GPU, indisponible ici (section 7.2) |
| Antibiogramme par isolat | CMI et interprétations S/I/R (VITEK 2) |
| Référentiel | EUCAST 2023 |
| Valeurs de CMI | Permettent de vérifier les interprétations |
| Diversité génétique | Isolats d'origines variées (Allemagne, Nigeria, États-Unis, Royaume-Uni ; 2006 à 2020), à confirmer par MLST |
| Souches de référence | COL, Newman et ATCC 10832 (Wood 46), dont les génomes ont été publiés. Pour Wood 46, il s'agit d'un assemblage en lectures courtes Illumina, en 44 contigs (section 7.4) |

### 4.3 Curation des métadonnées

L'audit des métadonnées et des dépôts a conduit à sept décisions :

| Constat | Décision |
| --- | --- |
| En-tête de colonne fusionné, en contradiction avec la note du fichier sur les accessions « nouvelles » | Vérification sur SRA (noms de librairies) : les trois colonnes contiennent du signal brut nouveau, produit par trois laboratoires (Lab1, Lab2, Lab3) |
| Trois séries d'accessions (Lab1, Lab2, Lab3) ; seule la série Lab2 couvre les 18 isolats | Analyse principale sur la série Lab2, pour éviter un **effet de lot** ; les séries Lab1 et Lab3 servent de **test de reproductibilité** |
| SA70 est un *Staphylococcus simulans*, sans antibiogramme | Exclu. Le pipeline vérifiera l'espèce de chaque assemblage |
| Profondeur hétérogène : de 39x (SA62) à 252x (SA69) pour la série Lab2, d'après les métadonnées ENA | Profondeur mesurée par isolat ; exclusion sous 20x |
| Lectures issues des appels de bases préliminaires ; en-têtes remplacés par SRA, donc modèle de basecalling perdu | Qualité mesurée par isolat ; paramètres d'assemblage et de polissage choisis d'après la qualité mesurée (section 7) |
| Interprétations S/R incompatibles avec les CMI pour 7 antibiotiques (ex. vancomycine « R » avec CMI ≤ 0,5 mg/L) | Antibiotiques exclus (voir ci-dessous) |
| Antibiotiques sans contraste résistant / sensible | Exclus : la concordance ne peut y être évaluée |

**Audit des antibiogrammes.** Chaque interprétation a été confrontée à sa CMI et aux seuils EUCAST. Pour 7 antibiotiques, les étiquettes S/R semblent avoir glissé d'une ligne à l'autre du tableau. Par exemple, les isolats classés « R » au triméthoprime-sulfaméthoxazole sont exactement les isolats résistants à l'érythromycine. Les CMI paraissent restées en place, mais faute de pouvoir l'établir, ces antibiotiques ont été exclus. Une réinterprétation à partir des CMI pourra faire l'objet d'une analyse complémentaire, présentée à part.

**Antibiotiques retenus** (18 isolats) :

| Antibiotique | Résistants / sensibles | Effectif du plus petit groupe | Déterminant principal attendu |
| --- | --- | --- | --- |
| Céfoxitine / oxacilline | 12 / 6 | 6 | *mecA* |
| Benzylpénicilline | 14 / 4 | 4 | *blaZ* |
| Érythromycine | 4 / 14 | 4 | *ermC* |
| Gentamicine | 3 / 15 | 3 | *aac(6')-Ie-aph(2'')-Ia* |

Ces quatre déterminants sont des **gènes acquis**, portés par des éléments mobiles. Selon l'isolat, ils peuvent se trouver sur un plasmide ou intégrés au chromosome (CARD ; Lyon et Skurray, 1987). L'assemblage doit donc capturer à la fois le chromosome et les petits plasmides.

---

## 5. Stratégie d'analyse

### 5.1 Schéma du pipeline

```
FASTQ (accessions SRA, série Lab2)   ← téléchargement ENA (nf-core/fetchngs prévu)
   │
   ▼
1. Profondeur et qualité des lectures   SeqKit        → profondeur totale et ≥ Q10 ; exclusion < 20x
   │
   ▼
2. Assemblage                           Flye          → assemblage brut
   │      └─ QC : plus grand contig ≥ 2,2 Mb ? sinon isolat mis à l'écart (chromosome fragmenté)
   ▼
   ├──► Plasmides                       Plassembler   → plasmides circularisés, plasmides proches dans PLSDB
   └──► Polissage                       Medaka        → assemblage poli
   │
   ▼
3. Contrôle qualité et espèce           CheckM2       → statut QC par isolat
                                        FastANI
   │      └─ Validation : souches de référence vs génomes publiés   dnadiff (MUMmer4)
   ▼
   ├──► 4a. Typage                      mlst          → isolat → ST
   └──► 4b. Résistances                 ResFinder     → phénotype prédit par antibiotique
                    │
                    ▼
5. Comparaison                          R             ← antibiogrammes (4 antibiotiques)
   → tableau 2 × 2 par antibiotique, avec profondeur et ST de chaque isolat
```

Le pipeline est écrit en **Nextflow DSL2**, avec un process et un conteneur à version figée par outil. Il est exécuté dans **GitHub Codespaces** : 4 cœurs, 16 Go de RAM, 32 Go de disque, dans la limite du quota de stockage gratuit de 15 Go.

### 5.2 Règles de contrôle qualité

Les règles sont fixées **avant** l'examen des données, pour ne pas être ajustées aux résultats. Elles sont exhaustives et chiffrées. Chaque isolat reçoit un statut et une raison : aucun n'est écarté sans trace.

| Critère | Conforme | Source |
| --- | --- | --- |
| Profondeur de séquençage | ≥ 20x | FAQ de l'assembleur Flye |
| Taille totale de l'assemblage | 2,2 à 3,4 Mb | NCBI, fourchette attendue pour *S. aureus* (taxid 1280) |
| Taille du plus grand contig | 2,2 à 3,4 Mb (chromosome complet) | NCBI |
| Complétude / contamination | ≥ 99 % / ≤ 5 % | Nagy et al. (2026) |
| Espèce | ANI ≥ 95 % avec NCTC 8325, sur une fraction alignée suffisante | Seuil d'espèce usuel |

Au-dessus de 20x, l'hétérogénéité de profondeur est acceptée et documentée. La profondeur calculée sur les seules lectures ≥ Q10 est rapportée à titre **informatif** : elle n'entre pas dans le statut. On vérifiera si les discordances se concentrent sur les isolats les moins profonds.

La règle du plus grand contig est appliquée **dès la sortie de Flye** : les isolats dont le chromosome est fragmenté ne sont pas transmis à Plassembler ni à Medaka, et sont signalés.

### 5.3 Choix des outils

| Étape | Outil retenu | Justification | Alternatives écartées |
| --- | --- | --- | --- |
| Téléchargement | ENA (manuel), puis nf-core/fetchngs | Récupération par accession, vérification MD5, tableau d'échantillons | Modules écrits à la main |
| Profondeur | SeqKit 2.8.2 | Statistiques de lectures légères, y compris après filtrage de qualité | — |
| Assemblage | **Flye 2.9.7** (`--nano-raw`, `--asm-coverage 100`) | Mode choisi d'après l'erreur mesurée des lectures (≈ 11 %, au-delà des 5 % de `--nano-hq`) ; au-delà de 100x, assemblage initial sur les lectures les plus longues (section 7.2) | **Hybracter** : image Docker de 6,5 Gio compressés, impossible à décompresser sur les 18 Go libres (mesuré). Ses étapes principales sont reproduites module par module. **Autocycler** : environ 146 h-CPU par isolat, soit environ 22 mois de quota de calcul pour 18 isolats |
| Plasmides | **Plassembler 1.8.5** (mode `long`, sur l'assemblage Flye) | Récupère les petits plasmides que Flye manque, or pE194 (*ermC*) fait 3 728 pb ; c'est le composant de Hybracter qui assure la récupération des plasmides (96 % contre 56 % pour Flye seul, Nagy et al., 2026) | **Flye seul** : peine avec les plasmides < 10 kb |
| Polissage | **Medaka 2.3.0**, modèle `r1041_e82_400bps_bacterial_methylation` | Modèle imposé, faute de modèle de basecalling connu ; retenu parce qu'il réduit de 36 % les différences avec le génome de référence (section 7.4) | Pas de polissage : plus d'erreurs, mesuré |
| QC assemblage | CheckM2 | Complétude et contamination ; la longueur moyenne des gènes sert d'indicateur indirect des erreurs d'indel | — |
| Espèce | FastANI | Question binaire, outil léger | **Kraken2** : base réduite de 8 Go, incompatible avec le stockage disponible |
| Typage | mlst | Diversité génétique ; lancé après la vérification de l'espèce | — |
| Résistances | **ResFinder** | Meilleure exactitude équilibrée (0,80, moyenne sur 27 espèces ; Ring et al., 2026) ; prédiction de phénotype par antibiotique ; comparaison de séquences nucléotidiques, a priori moins sensible aux indels résiduels qu'une recherche protéique | **DeepARG** : pas de détection de mutations, spécificité de 0,52. **AMRFinderPlus** : performances inférieures dans ce benchmark |
| Validation | dnadiff (MUMmer4 4.0.1) | Liste SNP, indels et régions manquantes par rapport au génome publié | — |
| Comparaison | Script R | Tableaux 2 × 2 et visualisations | — |

### 5.4 Validation prévue

- **Exactitude de l'assemblage** : les assemblages des trois souches de référence (COL, Newman, ATCC 10832) sont comparés à leurs génomes publiés. Cette comparaison mesure directement les erreurs, en particulier les indels et celles liées à la **méthylation de l'ADN**, signalées en R10.4.1 par l'étude multicentrique d'origine de ces données. Elle a déjà servi à choisir le polissage (section 7.4). Une référence obtenue en lectures courtes permet de mesurer l'exactitude des bases, mais pas la structure (circularité, plasmides).
- **Reproductibilité expérimentale** : la comparaison des prédictions de résistance se fait entre trois laboratoires pour SA62 et SA63, et entre deux pour SA67 (Lab1 et Lab2). Pour SA62, l'assemblage de la série Lab2 est fragmenté (section 7.3) : la comparaison portera sur les laboratoires dont l'assemblage passe le contrôle qualité.
- **Reproductibilité informatique** : versions d'outils figées dans des conteneurs, exécution par Nextflow, rapports d'exécution (`trace`, `report`).

---

## 6. Limites identifiées

- **Effectifs réduits** : le plus petit groupe compte 3 isolats (gentamicine). Les concordances seront rapportées antibiotique par antibiotique, avec leurs effectifs, et considérées comme **indicatives**.
- **Quatre antibiotiques seulement**, tous liés à des gènes acquis : la détection des mutations chromosomiques ne sera pas évaluée sur ce jeu.
- **Qualité des lectures** : appels de bases préliminaires (Q moyen ≈ 9,4 ; environ 11 % d'erreur), de modèle inconnu. Les assemblages polis gardent environ 1,5 différence par kb avec la référence, majoritairement des indels (section 7.4). Les résultats de l'article d'origine reposent sur un nouveau basecalling (Dorado SUP v5), non reproductible ici faute de GPU.
- **Benchmarks multi-espèces** : les performances citées pour ResFinder et pour la récupération des plasmides sont des moyennes sur d'autres espèces ou plusieurs espèces, pas des mesures chez *S. aureus*. Celles de Nagy et al. portent sur Hybracter complet, et non sur sa reproduction module par module.
- **Référence de validation partielle** : le génome publié de Wood 46 est un assemblage Illumina en 44 contigs. Il valide l'exactitude des bases, pas la structure ; une partie des différences mesurées peut venir de la référence elle-même.
- **Contig de 57 kb non résolu chez SA67** : circulaire, 0,83 copie, sans correspondance dans PLSDB. Plasmide ou fragment chromosomique : la question reste ouverte (section 7.3).
- **Métadonnées partiellement incohérentes** : les antibiotiques exclus pourront faire l'objet d'une analyse complémentaire si les auteurs confirment l'origine de l'erreur.
- **Ressources limitées** (16 Go de RAM, 18 Go de disque libre avant les images Docker) : les conteneurs occupent 10,2 Go ; les 18 isolats seront traités par lots.

## 7. Implémentation Nextflow (phase 4, en cours)

### 7.1 Ce qui fonctionne

| Process / étape | Rôle | Outil et conteneur |
| --- | --- | --- |
| `SEQKIT_STATS` | Statistiques des lectures : toutes, puis ≥ Q10 | SeqKit 2.8.2 (BioContainers) |
| `DEPTH_QC` | Profondeur totale et ≥ Q10 (bases / 2,8 Mb), statut « conforme » ou « exclu » | `awk` |
| `FLYE` | Assemblage, et mesure de la longueur du plus grand contig | Flye 2.9.7 (BioContainers) |
| QC du chromosome (`workflow`) | Aiguillage : plus grand contig ≥ 2,2 Mb vers Plassembler et Medaka ; sinon, isolat signalé et mis à l'écart | Opérateur `branch` |
| `PLASSEMBLER` | Récupération et circularisation des plasmides ; comparaison à PLSDB | Plassembler 1.8.5 (StaPH-B, base incluse) |
| `MEDAKA` | Polissage de l'assemblage Flye | Medaka 2.3.0 (BioContainers) |

Tous les seuils sont des paramètres de `nextflow.config`, avec leur source en commentaire : taille de génome, profondeur minimale, seuil de qualité, mode de Flye, couverture d'assemblage, taille minimale du chromosome et modèle Medaka. Les process mesurent ; les décisions (seuils, aiguillage) sont prises dans le `workflow`, de sorte qu'un changement de seuil ne relance pas l'assemblage.

### 7.2 Qualité des lectures

| Indicateur | SA62 | SA67 |
| --- | --- | --- |
| Qualité moyenne (SeqKit) | 9,28 | 9,48 |
| Bases ≥ Q20 | 35,5 % | 36,4 % |
| N50 des lectures | 5,3 kb | 9,8 kb |
| Profondeur totale | 39,1x | 225,4x |
| Profondeur des lectures ≥ Q10 | 15,7x | 103,3x |

- **La qualité des bases est homogène** d'un isolat à l'autre (Q ≈ 9,4). Chez SA62, 70 % des lectures ont une qualité moyenne inférieure à Q10, et 96 % sont au-dessus de Q7.
- **Le taux d'erreur mesuré concorde** : environ 12 % d'après la qualité moyenne, et 10,7 % d'après l'alignement des lectures sur l'assemblage, mesuré par Flye. Cette valeur dépasse le domaine du mode `--nano-hq` de Flye (moins de 5 % d'erreur) : le mode `--nano-raw` a été retenu.
- **Ces lectures ne correspondent pas à celles qu'évalue l'article d'origine**, dont les statistiques (qualité moyenne de 15 pour *S. aureus*) portent sur un nouveau basecalling des signaux bruts.

### 7.3 Résultats d'assemblage

| Isolat | Profondeur | N50 des lectures | Plus grand contig | Statut |
| --- | --- | --- | --- | --- |
| SA62 (Newman) | 39,1x | 5,3 kb | 1,21 Mb (chromosome en 3 morceaux) | Mis à l'écart : chromosome fragmenté |
| SA67 (ATCC 10832) | 225,4x | 9,8 kb | 2,76 Mb, circularisé par Plassembler | Conforme |

- **SA62** : le chromosome (2,81 Mb au total) est coupé au niveau de répétitions d'environ 5 kb, de la taille des lectures. D'après les métadonnées ENA, SA62 a la profondeur (39x, contre 130 à 252x) et la longueur moyenne de lectures (2,2 kb, contre 2,7 à 5,8 kb) les plus faibles des 18 isolats de la série Lab2. Il s'agit d'un cas isolé, et non d'une limite générale du pipeline.
- **SA67** : chromosome de 2 761 409 pb, circulaire. Plassembler identifie un second élément circulaire de 57 387 pb, à 0,83 copie par cellule et sans correspondance dans PLSDB. Sa nature (plasmide ou fragment chromosomique) n'est pas établie. Les petits plasmides recherchés (moins de 10 kb) sont absents chez cet isolat.
- **Facteur déterminant** : à qualité de bases égale, la profondeur et la longueur des lectures expliquent la différence entre les deux assemblages.

### 7.4 Validation sur souche de référence : SA67 face à Wood 46

L'assemblage de SA67 est comparé par dnadiff au génome publié de Wood 46 (ATCC 10832 ; Balachandran et al., 2017 ; assemblage Illumina en 44 contigs, accession MTFQ01).

| Mesure | Flye seul | Flye + Medaka |
| --- | --- | --- |
| Bases de la référence couvertes | 98,41 % | 98,41 % |
| Bases de l'assemblage alignées sur la référence | 99,99 % | 99,99 % |
| Identité moyenne | 99,68 % | **99,79 %** |
| SNP | 2 066 | **523** (−75 %) |
| Indels | 4 767 | **3 834** (−20 %) |
| Total des différences | 6 833 | **4 357** (−36 %) |

- **Medaka est conservé** : faute de modèle de basecalling connu, le modèle bactérien a été imposé, puis validé par cette mesure.
- **Les indels représentent 88 % des différences restantes**, un profil typique des lectures Nanopore. Un indel dans un gène décale le cadre de lecture : ce risque sera pris en compte dans l'interprétation des discordances (section 3.3).

### 7.5 Ressources mesurées

| Étape | Mesure |
| --- | --- |
| SeqKit (un isolat) | ≈ 10 s, moins de 60 Mo de mémoire |
| Flye, SA62 (39x) | 3 min 36 s, 8,5 Go de mémoire maximale |
| Flye, SA62 et SA67 (`--asm-coverage 100`) | ≈ 20 min pour les deux isolats |
| Plassembler + Medaka, SA67 | ≈ 14 min (exécution du pipeline) |
| Images Docker (Flye, Plassembler, Medaka) | 10,2 Go une fois décompressées ; il reste 8,2 Go de disque |

### 7.6 Écarts par rapport à la stratégie prévue

- **Hybracter remplacé par Flye, Plassembler et Medaka**, chacun dans son conteneur : l'image Hybracter ne tient pas sur le disque disponible.
- **Isolat test : SA67 au lieu de SA62.** SA62 est le cas le plus défavorable de la série ; SA67 est une souche de référence à forte profondeur.
- **Paramètres d'assemblage et de polissage fixés d'après des mesures** (taux d'erreur des lectures, dnadiff), et non d'après la chimie annoncée.
- **Téléchargement manuel depuis ENA** pour les isolats test ; nf-core/fetchngs reste prévu pour la suite.
- **Machine de 4 cœurs et 16 Go** pour l'assemblage ; 2 cœurs suffisent pour la mesure de profondeur.

### 7.7 Lancer le pipeline

Prérequis : Nextflow, Docker, et une machine de 4 cœurs et 16 Go.

```bash
mkdir -p data
wget -O data/SRR32250919.fastq.gz "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR322/019/SRR32250919/SRR32250919_1.fastq.gz"   # SA62
wget -O data/SRR32250915.fastq.gz "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR322/015/SRR32250915/SRR32250915_1.fastq.gz"   # SA67
nextflow run main.nf
cat results/profondeur.tsv
```

Validation sur la souche de référence (hors pipeline pour l'instant) :

```bash
mkdir -p ref results/dnadiff
wget -O ref/Wood46_MTFQ01.fasta.gz "https://www.ebi.ac.uk/ena/browser/api/fasta/MTFQ01?download=true"
gunzip -k ref/Wood46_MTFQ01.fasta.gz
docker run --rm -v "$PWD":/data -w /data quay.io/biocontainers/mummer4:4.0.1--pl5321hc52dbad_1 \
  dnadiff -p results/dnadiff/SA67_medaka ref/Wood46_MTFQ01.fasta results/medaka/SA67_medaka.fasta
```

| Fichier ou dossier | Contenu |
| --- | --- |
| `main.nf` | Pipeline Nextflow (DSL2) |
| `nextflow.config` | Paramètres sourcés, Docker, ressources, rapports d'exécution |
| `assets/samplesheet.csv` | Feuille d'échantillons : isolat et chemin du FASTQ |
| `results/profondeur.tsv` | Profondeur totale et ≥ Q10, statut, par isolat |
| `results/flye/`, `results/plassembler/`, `results/medaka/` | Assemblages bruts, plasmides, assemblages polis |
| `results/pipeline_info/` | Rapport d'exécution et ressources consommées (`trace.txt`) |

## 8. Prochaines étapes

1. **Fait** : environnement (GitHub Codespaces, Nextflow, Docker) et téléchargement des isolats test.
2. **Fait** : mesure de la profondeur et de la qualité des lectures.
3. **Fait** : assemblage, récupération des plasmides et polissage, validés sur la souche de référence SA67.
4. **À venir** : contrôle qualité de l'assemblage et vérification de l'espèce (CheckM2, FastANI), avec un tableau de statut par isolat.
5. Typage (mlst) et détection des résistances (ResFinder) ; intégration de dnadiff au pipeline pour les trois souches de référence.
6. Passage à l'échelle des 18 isolats, par lots, avec suppression des lectures traitées.
7. Analyse de concordance en R et interprétation des discordances ; test de reproductibilité entre laboratoires.
8. Tests automatisés, documentation utilisateur et publication du dépôt.

---

## Références

**Étude de référence et données**

- Kannekens-Jager M.M. et al. (2024). Methicillin-resistant *Staphylococcus aureus* outbreak in a Dutch equine referral clinic. *Journal of Medical Microbiology*, 73(8):001873. [doi:10.1099/jmm.0.001873](https://doi.org/10.1099/jmm.0.001873)
- Dabernig-Heinz J., Galeone V., Sedaghatjoo S., Steinmetz I., Kohler C., Hölzer M., Wagner G.E. (2025). A whole-genome sequencing dataset of nanopore raw signals for bacterial genotyping and methylation analysis. *Scientific Data*, 12:1905. [doi:10.1038/s41597-025-06319-4](https://doi.org/10.1038/s41597-025-06319-4)
- Balachandran M., Riley M.C., Bemis D.A., Kania S.A. (2017). Complete genome sequence of *Staphylococcus aureus* strain Wood 46. *Genome Announcements*, 5(13):e00087-17. [doi:10.1128/genomeA.00087-17](https://doi.org/10.1128/genomeA.00087-17). Données : MTFQ00000000.

**Benchmarks**

- Nagy D. et al. (2026). Nanopore long-read-only genome assembly of clinical Enterobacterales isolates is complete and accurate. *Microbial Genomics*, 12(2):001631. [doi:10.1099/mgen.0.001631](https://doi.org/10.1099/mgen.0.001631)
- Ring N. et al. (2026). Benchmarking nanopore-based strategies for antimicrobial resistance prediction. *Microbial Genomics*, 12(11):001885. [doi:10.1099/mgen.0.001885](https://doi.org/10.1099/mgen.0.001885)

**Déterminants de résistance**

- Lyon B.R., Skurray R. (1987). Antimicrobial resistance of *Staphylococcus aureus*: genetic basis. *Microbiological Reviews*, 51(1):88–134.
- Horinouchi S., Weisblum B. (1982). Nucleotide sequence and functional map of pE194. *Journal of Bacteriology*, 150(2):804–814. [doi:10.1128/jb.150.2.804-814.1982](https://doi.org/10.1128/jb.150.2.804-814.1982)
- Khan S.A., Novick R.P. (1983). Complete nucleotide sequence of pT181, a tetracycline-resistance plasmid from *Staphylococcus aureus*. *Plasmid*. [doi:10.1016/0147-619X(83)90039-2](https://doi.org/10.1016/0147-619X(83)90039-2)
- [CARD](https://card.mcmaster.ca), Comprehensive Antibiotic Resistance Database.

**Ressources et outils**

- [NCBI, Genome Size Check](https://ncbi.nlm.nih.gov/assembly/help/genome-size-check) ; [FAQ de Flye](https://github.com/mikolmogorov/Flye/blob/flye/docs/FAQ.md) ; [Flye, usage](https://github.com/mikolmogorov/Flye/blob/flye/docs/USAGE.md)
- Documentation : [Plassembler](https://github.com/gbouras13/plassembler), [Medaka](https://github.com/nanoporetech/medaka), [Hybracter](https://github.com/gbouras13/hybracter), [nf-core/fetchngs](https://nf-co.re/fetchngs/latest/docs/usage/), [FastANI](https://github.com/ParBLiSS/FastANI), [MUMmer4](https://github.com/mummer4/mummer), [ResFinder](https://github.com/genomicepidemiology/resfinder)