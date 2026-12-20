# Apprendre à concevoir une analyse bio-informatique : un cas d'étude sur les résistances de *Staphylococcus aureus*

Ce tutoriel retrace, étape par étape, la façon dont j'ai construit un projet de bio-informatique **sans qu'on me donne les étapes à suivre** : partir d'une question biologique, trouver la littérature et les données, puis concevoir et défendre un pipeline d'analyse.

Le sujet : identifier les déterminants génétiques de la résistance aux antibiotiques chez *Staphylococcus aureus* à partir de données de séquençage Oxford Nanopore, puis confronter ces prédictions aux antibiogrammes réalisés en laboratoire.

**À qui s'adresse ce tutoriel ?** À des étudiants ou de jeunes diplômés en bio-informatique qui maîtrisent déjà les bases (Linux, R, un gestionnaire de workflow comme Snakemake ou Nextflow), mais qui abordent un domaine biologique nouveau et doivent organiser seuls leur démarche.

**Comment le lire ?** Chaque étape suit le même schéma : la question à se poser, le raisonnement suivi, ce que j'en ai tiré, et les pièges à éviter. Le plus utile est d'essayer de répondre vous-même à chaque question, appliquée à votre propre sujet, avant de lire mon raisonnement.

> **État d'avancement :** les phases 1 (cadrage scientifique), 2 (choix des données) et 3 (conception de la stratégie) sont terminées. La phase 4 (implémentation) est en cours : le pipeline tourne de bout en bout sur un isolat, de la lecture brute au phénotype prédit. Le tutoriel est complété au fil des phases.

---

## Sommaire

- [0. Le projet en bref](#0-le-projet-en-bref)
- [1. La méthode : réfléchir avant d'exécuter](#1-la-méthode--réfléchir-avant-dexécuter)
- [2. Phase 1 : cadrage scientifique](#2-phase-1--cadrage-scientifique)
  - [Étape 1. Transformer la mission en question scientifique](#étape-1-transformer-la-mission-en-question-scientifique)
  - [Étape 2. Savoir où se trouvent les données](#étape-2-savoir-où-se-trouvent-les-données)
  - [Étape 3. Trouver un article modèle](#étape-3-trouver-un-article-modèle)
  - [Étape 4. Exploiter l'article modèle](#étape-4-exploiter-larticle-modèle)
  - [Étape 5. Formaliser les règles de comparaison génotype / phénotype](#étape-5-formaliser-les-règles-de-comparaison-génotype--phénotype)
  - [Étape 6. Construire les critères de sélection des données](#étape-6-construire-les-critères-de-sélection-des-données)
  - [Étape 7. Rédiger la fiche projet](#étape-7-rédiger-la-fiche-projet)
  - [Bilan de la phase 1 : pièges et checklist](#bilan-de-la-phase-1--pièges-et-checklist)
- [3. Phase 2 : choix des données](#3-phase-2--choix-des-données)
  - [Étape 1. Choisir une stratégie de recherche](#étape-1-choisir-une-stratégie-de-recherche)
  - [Étape 2. Le jeu de données candidat](#étape-2-le-jeu-de-données-candidat)
  - [Étape 3. Lire les accessions et lever les ambiguïtés](#étape-3-lire-les-accessions-et-lever-les-ambiguïtés)
  - [Étape 4. Curer la liste des isolats](#étape-4-curer-la-liste-des-isolats)
  - [Étape 5. Vérifier la cohérence des antibiogrammes](#étape-5-vérifier-la-cohérence-des-antibiogrammes)
  - [Étape 6. Fixer N](#étape-6-fixer-n)
  - [Bilan de la phase 2](#bilan-de-la-phase-2)
- [4. Phase 3 : conception de la stratégie](#4-phase-3--conception-de-la-stratégie)
  - [Étape 1. Dessiner le squelette du pipeline](#étape-1-dessiner-le-squelette-du-pipeline)
  - [Étape 2. Fixer les règles de contrôle qualité avant de voir les données](#étape-2-fixer-les-règles-de-contrôle-qualité-avant-de-voir-les-données)
  - [Étape 3. Choisir l'assembleur](#étape-3-choisir-lassembleur)
  - [Étape 4. Choisir l'outil de détection des résistances](#étape-4-choisir-loutil-de-détection-des-résistances)
  - [Étape 5. Choisir les autres outils](#étape-5-choisir-les-autres-outils)
  - [Bilan de la phase 3](#bilan-de-la-phase-3)
- [5. Phase 4 : implémentation Nextflow](#5-phase-4--implémentation-nextflow)
  - [Étape 1. Comprendre ce que fait Nextflow avant d'écrire du code](#étape-1-comprendre-ce-que-fait-nextflow-avant-décrire-du-code)
  - [Étape 2. Mesurer la qualité réelle des données](#étape-2-mesurer-la-qualité-réelle-des-données)
  - [Étape 3. Faire évoluer un module](#étape-3-faire-évoluer-un-module)
  - [Étape 4. Vérifier qu'un outil tient dans ses ressources](#étape-4-vérifier-quun-outil-tient-dans-ses-ressources)
  - [Étape 5. Régler les outils d'après les données](#étape-5-régler-les-outils-daprès-les-données)
  - [Étape 6. Choisir un isolat test représentatif](#étape-6-choisir-un-isolat-test-représentatif)
  - [Étape 7. Mesurer dans le process, décider dans le workflow](#étape-7-mesurer-dans-le-process-décider-dans-le-workflow)
  - [Étape 8. Valider sur une souche de référence](#étape-8-valider-sur-une-souche-de-référence)
  - [Étape 9. Tester une règle dans les deux sens](#étape-9-tester-une-règle-dans-les-deux-sens)
  - [Étape 10. Quand un critère de qualité ne mesure plus ce qu'on croit](#étape-10-quand-un-critère-de-qualité-ne-mesure-plus-ce-quon-croit)
  - [Étape 11. Chercher un seuil sourcé sur sa propre espèce](#étape-11-chercher-un-seuil-sourcé-sur-sa-propre-espèce)
  - [Étape 12. Reconnaître une cause déjà identifiée](#étape-12-reconnaître-une-cause-déjà-identifiée)
  - [Étape 13. Se méfier d'un premier résultat parfait](#étape-13-se-méfier-dun-premier-résultat-parfait)
  - [Bilan de la phase 4](#bilan-de-la-phase-4)
- [Glossaire](#glossaire)
- [Références](#références)

---

## 0. Le projet en bref

### La mission de départ

Le projet part d'une mission formulée comme le ferait un laboratoire :

> *Nous disposons de données de séquençage de plusieurs isolats de* Staphylococcus aureus. *Nous souhaitons étudier les déterminants génétiques de leur résistance aux antibiotiques et comparer, lorsque cela est possible, les prédictions génomiques aux résultats expérimentaux.*

Différence importante avec une vraie mission de laboratoire : ici, personne ne fournit les données. Il faut les trouver soi-même dans des bases publiques, ce qui ajoute une étape entière de recherche et de sélection.

### Pourquoi *Staphylococcus aureus*

- C'est une espèce **très documentée**, idéale pour une première immersion en génomique bactérienne.
- Son génome est **petit** (environ 2,8 Mb), donc léger à assembler.
- Le lien entre gènes et résistances y est **lisible** : *mecA* pour la méthicilline (SARM), *blaZ* pour la pénicilline, *erm* pour les macrolides, *tetM* pour les tétracyclines.

### Pourquoi des données Nanopore

C'est un choix personnel : acquérir une expérience pratique en analyse de lectures longues. Ce choix a des conséquences (données plus rares, sensibilité aux erreurs de séquençage) qui sont discutées tout au long du tutoriel.

### Les contraintes matérielles

Un projet personnel se conçoit aussi en fonction des moyens disponibles. Les miens :

| Ressource | Situation | Conséquence |
| --- | --- | --- |
| Ordinateur | Mac Apple M3, 8 Go de RAM | Trop juste pour faire tourner Docker et un assembleur en même temps. De plus, la plupart des conteneurs bio-informatiques sont compilés pour les processeurs x86, pas ARM. |
| Cluster | Aucun accès | Le calcul se fait dans le cloud. |
| Environnement retenu | GitHub Codespaces (machine Linux avec Docker, utilisable depuis le navigateur) | Quota gratuit : 120 heures-cœur et 15 Go de stockage par mois. |
| Stockage | 15 Go, conteneurs et bases de données compris | Une dizaine d'isolats à la fois au maximum, donc un traitement par lots. |

### La feuille de route

Le projet avance par phases, chacune validée par un livrable, et non selon un calendrier fixe.

| Phase | Contenu | Livrable de validation | Statut |
| --- | --- | --- | --- |
| 1. Cadrage scientifique | Question, objectifs, limites | Fiche projet argumentée | ✅ Terminée |
| 2. Compréhension des données | Lectures Nanopore, métadonnées, antibiogrammes | Choix justifié d'un jeu de données public | ✅ Terminée |
| 3. Conception de la stratégie | Schéma d'analyse, contrôles qualité, choix des outils | Défense des étapes du pipeline | ✅ Terminée |
| 4. Implémentation Nextflow | DSL2, conteneurs, tests sur petites données | Pipeline minimal exécuté et expliqué | 🔄 En cours |
| 5. Analyse et interprétation | Assemblages, résistances prédites, concordance | Interprétation critique des résultats | ⏳ |
| 6. Reproductibilité | Documentation, tests, publication | Analyse reproductible par un tiers | ⏳ |

---

## 1. La méthode : réfléchir avant d'exécuter

Une bio-informaticienne autonome ne commence pas par choisir un logiciel. Elle commence par comprendre le problème. J'ai utilisé tout au long du projet la grille suivante, dont les réponses s'affinent à chaque phase :

| Dimension | Question à se poser |
| --- | --- |
| Problématique | Quel problème biologique est-ce que je veux résoudre ? |
| Données | De quelles données ai-je besoin ? Sont-elles adaptées ? |
| Méthodologie | Quelles analyses permettent de répondre à la question ? |
| Outils | Pourquoi cet outil plutôt qu'un autre ? |
| Validation | Comment vérifier que mes résultats sont fiables ? |
| Interprétation | Que puis-je conclure, et avec quelles limites ? |
| Reproductibilité | Quelqu'un d'autre peut-il refaire mon analyse ? |

Trois habitudes de travail m'ont été utiles :

1. **Une question à la fois.** Aller au bout d'un raisonnement avant d'en ouvrir un autre.
2. **Écrire ses règles.** Chaque fois qu'un cas particulier enseigne quelque chose, le formuler en règle générale réutilisable.
3. **Utiliser l'IA pour explorer, pas pour conclure.** Des outils comme NotebookLM permettent de parcourir vite un article, mais leurs résumés peuvent se tromper. Les affirmations clés (numéros d'accession, résultats, conclusions) se vérifient toujours dans l'article lui-même.

---

## 2. Phase 1 : cadrage scientifique

La phase 1 répond à une seule question : **que cherche-t-on à savoir, et de quelles données a-t-on besoin pour le savoir ?** Elle se termine sans avoir écrit une seule ligne de code, et c'est voulu : un mauvais choix de données coûte bien plus cher qu'un mauvais choix d'outil.

### Étape 1. Transformer la mission en question scientifique

**La question à se poser :** quel est l'objectif scientifique exact du projet ?

**Mon raisonnement.** La mission comporte deux volets : une détection *in silico* des déterminants de résistance, puis une confrontation aux résultats du laboratoire. Mais dire « trouver les gènes de résistance, puis comparer avec le labo » décrit ce que je vais **faire**, pas ce que je cherche à **savoir**. Deux points m'ont obligée à préciser.

- **« Gène » n'est pas synonyme de « déterminant ».** Une bactérie peut devenir résistante sans acquérir de nouveau gène, par une simple mutation d'un gène qu'elle possède déjà (par exemple *gyrA* pour les fluoroquinolones). Le pipeline devra donc rechercher trois types de déterminants : les gènes acquis, les mutations chromosomiques et les éléments portés par des plasmides.
- **La comparaison a un but.** Elle sert à évaluer si le génome permet de **prédire** correctement le phénotype, et à comprendre pourquoi la prédiction échoue quand elle échoue.

**Ce qu'il faut savoir avant de commencer.** Concrètement :

- côté séquençage : la technologie, le format des fichiers, la quantité de données (profondeur de séquençage) ;
- côté laboratoire : quel antibiotique a été testé, avec quelle méthode, sous quelle forme est donné le résultat.

**À retenir.** Reformulez la mission en question. Chaque mot vague (« gènes », « données », « comparer ») cache une décision que vous devrez prendre plus tard.

### Étape 2. Savoir où se trouvent les données

**La question à se poser :** dans quelle base chercher ?

**Mon raisonnement.** Le domaine étant nouveau pour moi, je ne savais pas quels critères de recherche utiliser. Plutôt que de chercher au hasard, j'ai décidé de **lire d'abord un article ayant fait une étude similaire**, pour voir comment les auteurs avaient procédé et où ils avaient déposé leurs données.

Il faut aussi vérifier que la base choisie contient bien le bon *type* de données :

| Base | Ce qu'elle contient | Utile ici ? |
| --- | --- | --- |
| GEO (NCBI) | Surtout des données d'expression (transcriptomique, puces) | Non |
| SRA (NCBI, États-Unis) | Lectures brutes de séquençage | Oui |
| ENA (EMBL-EBI, Europe) | Lectures brutes de séquençage, synchronisées avec SRA | Oui |

Les lectures brutes et les antibiogrammes sont rarement stockés au même endroit : il faudra relier les deux.

**À retenir.** Face à un domaine inconnu, donnez-vous un moyen d'apprendre (lire comment d'autres ont fait) au lieu de bloquer.

### Étape 3. Trouver un article modèle

**La question à se poser :** qu'est-ce qui ferait d'un article un bon modèle pour mon projet ?

**Les critères.** Il vaut mieux les écrire *avant* la première recherche, pour ne pas lire d'articles inutiles. Les miens :

1. L'étude combine des **tests phénotypiques** (antibiogrammes) et une **analyse génomique**, avec une **étape d'intégration** des deux.
2. Les **données brutes sont déposées** et accessibles. Sinon, l'article ne peut servir que de modèle de méthode, pas de source de données.

**Une première recherche trop large.** Ma requête PubMed initiale, `staphylococcus aureus antibiotic resistance`, a donné des articles qui ne couvraient chacun qu'un seul volet :

| Article | Génomique (WGS) | Antibiogramme | Comparaison des deux | Données déposées | Verdict |
| --- | --- | --- | --- | --- | --- |
| Étude de Huai'an, hôpital et aliments (Chine) | Oui (Illumina NovaSeq, 98 isolats) | Non | Non | Oui (PRJNA1233917) | Écarté : pas de phénotype |
| Jia et al. 2020, méta-analyse (Chine) | Non | Oui (compilé depuis 70 articles) | Non | Non | Écarté : pas de génomes |
| Boost et al. 2013, viandes (Hong Kong) | Non (PCR ciblée) | Oui (normes CLSI) | Non | Non | Écarté : pas de génomes |

Ces lectures n'ont pas été inutiles : elles m'ont montré que le mot-clé décisif était la **comparaison** entre les deux approches.

**Une recherche affinée.** J'ai donc construit une requête qui combine trois blocs : l'espèce, le test phénotypique, l'approche génomique, plus une notion de concordance :

```
("Staphylococcus aureus"[Mesh] OR "Staphylococcus aureus"[tiab] OR "S. aureus"[tiab])
AND ("Microbial Sensitivity Tests"[Mesh] OR "antibiotic susceptibility testing"[tiab]
     OR "antimicrobial resistance"[tiab] OR "AST"[tiab] OR "phenotypic resistance"[tiab])
AND ("Computational Biology"[Mesh] OR "in silico"[tiab] OR "whole genome sequencing"[tiab]
     OR "WGS"[tiab] OR "genotypic prediction"[tiab] OR "genotypic resistance"[tiab])
AND (concordance[tiab] OR correlation[tiab] OR comparison[tiab])
```

Cette requête m'a menée à l'article retenu :

> **Kannekens-Jager M.M. et al. (2024).** *Methicillin-resistant* Staphylococcus aureus *outbreak in a Dutch equine referral clinic.* Journal of Medical Microbiology, 73(8):001873. [doi:10.1099/jmm.0.001873](https://doi.org/10.1099/jmm.0.001873)

**Pourquoi cet article.** Il remplit mes deux critères, et en plus il utilise des données Nanopore, ce qui correspond à mon choix technique :

| Élément | Ce que fait l'article |
| --- | --- |
| Question | Étudier la parenté génétique et la transmission de SARM lors de deux épidémies d'infections du site opératoire (2020 et 2022) dans une clinique vétérinaire équine |
| Isolats | 16 SARM : 9 de chevaux, 4 du personnel soignant, 3 de l'environnement |
| Séquençage | Oxford Nanopore, MinION, cellules R9.4.1, basecalling « super accurate » |
| Données | ENA, projet PRJEB75271 (accessions individuelles dans le tableau supplémentaire S1) |
| Antibiogramme | CMI par microdilution en bouillon (système MICRONAUT), interprétées selon les seuils CLSI |
| Détection des résistances | ResFinder, identité > 80 % et couverture > 80 % ; typage par MLSTFinder et SCCmecFinder |
| Comparaison | Confrontation classe d'antibiotiques par classe d'antibiotiques entre gènes ou mutations détectés et résistance mesurée |

**À retenir.**

- Écrivez vos critères avant de chercher.
- Une première recherche ratée vous apprend quels mots-clés manquent.
- Notez pour chaque article : la question, les données (base, accession, technologie), la mesure au laboratoire, les outils, la méthode de comparaison.

### Étape 4. Exploiter l'article modèle

**La question à se poser :** qu'est-ce que je reprends de cet article, et qu'est-ce qui ne convient pas à mon projet ?

Un réflexe naturel est de se dire : « tant que je n'ai pas mes données, je ne peux pas réfléchir à mes choix ». C'est l'inverse : **c'est en analysant les limites d'un article qu'on sait quelles données chercher.**

#### Ce que je reprends : la méthode

- mesurer le phénotype par des **CMI**, interprétées selon un **référentiel explicite** (CLSI ou EUCAST) ;
- détecter **les gènes et les mutations chromosomiques**, avec des **seuils d'identité et de couverture** déclarés ;
- comparer **antibiotique par antibiotique**, pas globalement.

#### Un cas instructif : *dfrK* et le triméthoprime-sulfaméthoxazole

Les auteurs parlent d'une « stricte concordance » entre génotype et phénotype. Pourtant, chez les isolats ST398, le gène *dfrK* (résistance au triméthoprime) est présent, alors que la résistance à l'association **triméthoprime-sulfaméthoxazole** n'est pas confirmée au laboratoire.

Il n'y a pas de contradiction. Les deux molécules bloquent deux étapes successives d'une même voie métabolique (la synthèse des folates). Un déterminant contre une seule des deux ne suffit pas à rendre la bactérie résistante à l'association. Les auteurs l'attribuent d'ailleurs probablement à l'absence de gènes de résistance aux sulfamides.

Leçon : **on compare un profil génétique à la molécule exacte qui a été testée**, pas à une classe d'antibiotiques en général.

#### Ce qui ne convient pas : les limites, transformées en critères

| Limite de l'article | Pourquoi c'est un problème | Ce que j'en tire pour mon projet |
| --- | --- | --- |
| Les 16 isolats sont tous des SARM | Si tous les isolats sont résistants, un pipeline défectueux qui répondrait toujours « *mecA* présent » obtiendrait 100 % de concordance. On ne peut pas vérifier que la méthode distingue résistant et sensible. | Il me faut aussi des isolats **sensibles**, comme contrôles. |
| Les 16 isolats viennent de deux clones épidémiques (11 ST398, 5 ST612) | Des génomes quasi identiques ne sont pas des observations indépendantes. La méthode est testée environ deux fois, pas seize. | Il me faut des isolats **génétiquement divers**. |
| Cellules Nanopore R9.4.1 | Une ancienne chimie, au taux d'erreur plus élevé que la chimie actuelle (R10.4.1). Les erreurs pèsent surtout sur la détection des mutations ponctuelles. | Je préférerai des données récentes, et j'évaluerai la fiabilité de la détection des mutations en phase 3. |

**Une analogie pour comprendre l'indépendance des isolats.** Pour vérifier un thermomètre, mesurer neuf fois le même verre d'eau donne neuf chiffres, mais ne dit pas si le thermomètre fonctionne à d'autres températures. Seuls neuf verres à des températures différentes le testent vraiment. Ici, le thermomètre est le pipeline, et les verres sont les isolats.

### Étape 5. Formaliser les règles de comparaison génotype / phénotype

**La question à se poser :** quelles règles générales tirer de ces cas particuliers ?

#### Les quatre règles

1. **Un gène isolé ne garantit pas la résistance à une association de molécules.** Il faut des déterminants contre chacune de ses composantes.
2. **La résistance ne vient pas seulement de gènes acquis.** La recherche de mutations chromosomiques (*gyrA* pour les fluoroquinolones, *rpoB* pour la rifampicine, *folP* pour les sulfamides…) est indispensable.
3. **On compare avec la molécule exacte testée.** Beaucoup de « discordances » apparentes viennent d'une comparaison entre un gène et un test portant sur une autre molécule ou sur une association.
4. **Le génotype indique un potentiel, l'antibiogramme mesure un résultat.** Un déterminant peut être présent sans s'exprimer.

#### Vérifier qu'une règle est comprise : le test de transfert

Une règle n'est acquise que si l'on sait l'appliquer à un cas nouveau. Essayez sans regarder la suite :

> Un isolat porte le gène *mecA*, mais l'antibiogramme le classe **sensible** à la céfoxitine. Proposez une explication biologique et une explication technique.

Attention à un piège : la règle 1 (association de molécules) ne s'applique pas ici, car la céfoxitine est une molécule seule. **Avant d'appliquer une règle, vérifiez que ses conditions sont réunies.**

#### La grille d'analyse des discordances

Face à un désaccord entre prédiction et antibiogramme, il ne faut pas supposer que les deux résultats sont exacts. L'erreur peut se trouver à trois niveaux :

| Niveau | Explications possibles |
| --- | --- |
| Biologique | Gène silencieux (non exprimé) ; gène muté ou tronqué, donc non fonctionnel ; association de molécules dont une seule composante est ciblée |
| Bio-informatique | Contamination par une autre espèce porteuse du gène (d'autres staphylocoques portent *mecA*) ; seuils d'identité ou de couverture trop permissifs (faux positifs) ou trop stricts (faux négatifs) ; erreur d'assemblage |
| Laboratoire | Inoculum trop faible (l'antibiotique inhibe facilement les bactéries, l'isolat paraît sensible) ; résistance hétérogène mal détectée, fréquente chez les SARM ; référentiel d'interprétation différent (CLSI ou EUCAST) |

Cette grille servira en phase 5 pour interpréter les discordances réelles. La ligne « contamination » impose aussi une étape de contrôle dans le pipeline (phase 3).

### Étape 6. Construire les critères de sélection des données

**La question à se poser :** à quoi doit ressembler un bon jeu de données pour mon projet ?

Chaque limite relevée à l'étape 4 devient un critère. Un bon critère doit pouvoir **se vérifier dans les métadonnées** : « génétiquement différents » est une intention ; « plusieurs ST, sans ST dominant » est un critère.

#### Mesurer la diversité génétique : le MLST

Le **MLST** (*Multilocus Sequence Typing*) classe les isolats en lignées. Chez *S. aureus*, il examine 7 gènes de ménage, présents chez tous les isolats et qui évoluent lentement : *arcC*, *aroE*, *glpF*, *gmk*, *pta*, *tpi*, *yqiL*.

1. Chaque variante de séquence d'un gène porte un numéro d'**allèle**.
2. La combinaison des 7 numéros forme le profil de l'isolat.
3. Chaque profil correspond à un **Sequence Type** (ST), répertorié dans la base PubMLST (par exemple ST398).

Deux ST différents correspondent à deux lignées distinctes. Le MLST reste un typage grossier : pour savoir si deux isolats sont vraiment des clones, on compte les SNP sur tout le génome. Pour juger rapidement de la diversité d'un jeu de données, le ST suffit.

> **Exercice.** Jeu A : 18 isolats ST398 et 2 isolats ST8. Jeu B : 20 isolats répartis sur 9 ST. Lequel choisir pour tester un pipeline ?
> Le jeu B : il teste la méthode sur des génomes variés.

#### Prévoir des contrôles phénotypiques

Pour démasquer un pipeline qui détecterait des gènes partout, il faut des isolats **sensibles**, par exemple des SASM (*S. aureus* sensibles à la méthicilline). Trois précisions :

- **plusieurs isolats, pas un seul** : une erreur isolée passerait pour un accident ;
- **une sélection par le phénotype, jamais par le génotype** : le génotype est ce que le pipeline doit trouver, il ne peut pas guider le choix des isolats ;
- **pour chaque antibiotique comparé**, pas seulement pour la méthicilline.

#### Fixer N, le nombre minimal d'isolats par groupe

Deux contraintes s'opposent :

- **N trop petit** rend le pourcentage de concordance instable. Avec 2 isolats sensibles, chaque isolat pèse 50 % : le résultat saute de 100 % à 50 % ou 0 % au moindre écart. Un « 100 % » obtenu sur 2 isolats ne prouve presque rien.
- **N trop grand** fait déborder le stockage (environ quelques centaines de Mo à 1 Go de lectures Nanopore par isolat, sur un quota de 15 Go), et risque d'éliminer tous les jeux de données existants, car les données Nanopore accompagnées d'antibiogrammes sont rares.

Ma décision : **le Nanopore est impératif, c'est N qui sera assoupli si nécessaire.** Sa valeur sera fixée en phase 2, au vu des jeux réellement disponibles.

### Étape 7. Rédiger la fiche projet

La fiche projet condense la phase 1. C'est le livrable qui la valide.

#### Objectif

> Identifier les déterminants génétiques de la résistance aux antibiotiques (gènes acquis, mutations chromosomiques, plasmides) chez *Staphylococcus aureus* à partir de données Nanopore, afin d'**évaluer leur concordance avec les antibiogrammes** et d'**expliquer les discordances**.

#### Critères de sélection des données

| Critère | Comment le vérifier |
| --- | --- |
| Lectures Nanopore brutes et accessibles | Plateforme `OXFORD_NANOPORE` dans SRA ou ENA, fichiers téléchargeables |
| Antibiogramme disponible pour chaque isolat | Un résultat par isolat et par antibiotique, relié à son numéro d'accession |
| Molécule exacte testée | Nom de la molécule ou de l'association, pas seulement de la classe |
| Référentiel indiqué | CLSI ou EUCAST, mentionné dans les métadonnées ou l'article |
| Valeurs de CMI (si possible) | CMI chiffrées en plus de la classification R/S, pour pouvoir réinterpréter |
| Diversité génétique | Plusieurs ST, sans ST dominant |
| Contrôles phénotypiques | Pour chaque antibiotique comparé, au moins N isolats résistants et N sensibles, définis par l'antibiogramme seul |

#### Limites assumées

- **N sera petit** : les pourcentages de concordance seront indicatifs, pas définitifs.
- **Le stockage limite le volume** : traitement par lots d'une dizaine d'isolats.
- **La fiabilité du Nanopore pour les mutations ponctuelles** reste à évaluer en phase 3.

### Bilan de la phase 1 : pièges et checklist

#### Les pièges les plus courants

| Piège | Exemple | Réflexe à adopter |
| --- | --- | --- |
| Décrire l'action au lieu de la question | « Trouver des gènes de résistance » | Se demander ce que l'on veut *savoir* à la fin |
| Utiliser un mot trop étroit | « Gènes » au lieu de « déterminants » | Vérifier que le mot n'exclut pas des cas (mutations, plasmides) |
| Chercher dans la mauvaise base | GEO pour des lectures de génomes bactériens | Vérifier le type de données hébergé |
| Chercher sans critères | Une requête trop large qui ramène des articles inutilisables | Écrire ses critères avant la première requête |
| Attendre les données pour réfléchir | « Sans données, je ne peux pas choisir » | Tirer ses critères des limites d'un article |
| Croire un résumé sans le vérifier | Se tromper sur la molécule réellement testée | Revenir à la source pour les faits clés |
| Compter des clones comme des observations | « 16 observations indépendantes » pour deux clones | Compter les génomes *différents* |
| Appliquer une règle hors de son cadre | Invoquer l'association de molécules pour la céfoxitine | Vérifier les conditions de la règle |
| Supposer les deux résultats exacts | Chercher la cause d'une discordance uniquement dans la biologie | Envisager une erreur au labo ou dans le pipeline |
| Formuler un critère invérifiable | « Un ensemble d'isolats » | Exprimer le critère en nombre ou en champ de métadonnées |

#### Checklist pour votre propre projet

Cette démarche ne dépend ni de l'espèce ni du type de données. Elle s'applique telle quelle à *E. coli*, à un projet de transcriptomique ou de métagénomique.

- [ ] J'ai reformulé la mission en question : ce que je veux savoir, pas ce que je vais faire.
- [ ] J'ai écrit mes critères d'article modèle avant la première requête.
- [ ] J'ai trouvé au moins un article qui fait ce que je veux faire, avec des données déposées.
- [ ] J'ai noté, pour cet article, la question, les données, la mesure expérimentale, les outils et la méthode de comparaison.
- [ ] J'ai vérifié dans l'article les affirmations clés.
- [ ] J'ai relevé au moins trois limites de l'article, et j'en ai tiré des critères.
- [ ] J'ai vérifié si les observations sont indépendantes et s'il existe des contrôles négatifs.
- [ ] J'ai écrit les règles générales tirées des cas particuliers, et je les ai testées sur un cas nouveau.
- [ ] J'ai une grille pour expliquer les désaccords entre mes résultats et la référence.
- [ ] Ma fiche projet contient un objectif en une phrase, des critères vérifiables, des contraintes chiffrées et des limites assumées.

---

## 3. Phase 2 : choix des données

La phase 2 transforme la grille de critères en un jeu de données concret. Elle se conclut par **18 isolats de *S. aureus* séquencés en Nanopore R10.4.1, comparés sur 4 antibiotiques**. Elle montre surtout qu'**un fichier de données publié peut contenir des erreurs**, et qu'il faut le vérifier avant toute analyse.

### Étape 1. Choisir une stratégie de recherche

**La question à se poser :** par où commencer, par les données ou par les articles ?

Les lectures brutes sont dans SRA ou ENA. Les antibiogrammes, eux, se trouvent le plus souvent dans les tableaux supplémentaires des articles ou dans des dépôts comme Zenodo, rattachés à une étude précise. Deux points d'entrée sont donc possibles :

| Option | Principe | Avantage | Inconvénient |
| --- | --- | --- | --- |
| A. Partir des lectures | Chercher toutes les données Nanopore de *S. aureus*, puis retrouver les antibiogrammes | Exhaustif | Des centaines de projets, la plupart sans antibiogramme |
| B. Partir des articles | Chercher des études qui combinent Nanopore et antibiogrammes, puis récupérer leurs données | Peu de résultats, antibiogramme presque garanti | Dépend de ce qui a été publié |

J'ai retenu l'**option B**.

**À retenir.** Un article jugé bon *modèle* n'est pas forcément une bonne *source de données* : il doit repasser la grille de la fiche projet, plus exigeante.

### Étape 2. Le jeu de données candidat

> **Dabernig-Heinz J. et al. (2025).** *A whole-genome sequencing dataset of nanopore raw signals for bacterial genotyping and methylation analysis.* Scientific Data. [Lien vers l'article](https://www.nature.com/articles/s41597-025-06319-4)

Ce jeu de données porte sur quatre espèces bactériennes, dont *S. aureus*. Les lectures sont déposées dans le BioProject PRJNA1091452. Deux fichiers sont fournis sur Zenodo : les métadonnées des échantillons et les antibiogrammes.

Pour l'exploiter, il faut connaître quelques notions.

**Les formats de données Nanopore.** Le séquenceur ne lit pas directement des lettres : il mesure un courant électrique pendant que l'ADN traverse un pore.

| Format | Contenu | Étape |
| --- | --- | --- |
| FAST5 / POD5 | Signal électrique brut (POD5 est le format récent) | Sortie du séquenceur |
| FASTQ | Séquences lues, avec un score de qualité par base | Après le *basecalling* |
| FASTA | Séquences seules, par exemple un génome assemblé | Après l'assemblage |

Le **basecalling** traduit le signal en bases (outil Dorado d'Oxford Nanopore). Il demande normalement une carte graphique (GPU), dont GitHub Codespaces ne dispose pas.

**R10.4.1 et V14.** R10.4.1 est la version du pore de la cellule de séquençage ; V14 est la chimie du kit de préparation associé. Ensemble, ils améliorent nettement la précision par rapport à l'ancienne génération R9.4.1, utilisée dans l'article modèle de la phase 1. C'est un argument en faveur de ce jeu de données.

### Étape 3. Lire les accessions et lever les ambiguïtés

**La question à se poser :** les données sont-elles disponibles sous une forme que je peux traiter ?

**Une métadonnée ambiguë.** Dans le fichier des métadonnées, le titre « novel Accessions for raw data » est une cellule fusionnée qui s'étale sur trois colonnes. Pourtant, la note du fichier précise que seules certaines accessions sont nouvelles, et que les autres proviennent de publications précédentes. Les deux informations se contredisent.

Une première hypothèse vient de l'ordre des numéros SRA, attribués chronologiquement : ceux de la première colonne (SRR3225…) existent pour tous les isolats, ceux des colonnes suivantes (SRR3199…) sont un peu plus anciens et ne concernent que quelques isolats. Ils pourraient donc venir d'une étude antérieure. Mais l'ordre des numéros n'est qu'un indice : la vérification décisive est le **nom de librairie** de chaque accession, sur SRA, et le tableau des fichiers de l'article. Ils montrent que les trois colonnes contiennent du signal brut nouveau, produit par trois laboratoires : Lab1, Lab2 et Lab3. Seule la série Lab2 couvre les 18 isolats.

**Le bon réflexe face à des métadonnées ambiguës :** le noter, formuler une hypothèse, puis la vérifier à la source. Jamais deviner.

**Faut-il faire le basecalling ?** Non. Sur SRA, les accessions affichent un nombre de **bases**, et pas seulement un signal : les lectures sont donc téléchargeables directement en FASTQ. La phase 4 montrera que ce raccourci a un coût : ces lectures sont des appels de bases préliminaires, de qualité moyenne (phase 4, étape 2).

**La profondeur de séquençage est-elle suffisante ?**

```
profondeur ≈ nombre de bases séquencées ÷ taille du génome
```

| Isolat SA62 | Accession | Laboratoire | Bases | Profondeur (génome de 2,8 Mb) |
| --- | --- | --- | --- | --- |
| Série Lab1 | SRR31990255 | Lab1 | 384,3 M | ≈ 137x |
| Série Lab2 | SRR32250919 | Lab2 | 109,4 M | ≈ 39x |

Il n'existe pas de seuil universel : on se fie aux recommandations des développeurs d'assembleurs. La [FAQ de l'assembleur Flye](https://github.com/mikolmogorov/Flye/blob/flye/docs/FAQ.md) déconseille d'assembler en dessous de 10x. Elle indique que 20 à 30x de lectures longues peuvent suffire, et qu'une profondeur plus élevée améliore la qualité du consensus. Au-delà de 100x, elle conseille de ne garder que les lectures les plus longues. Les deux accessions sont donc suffisantes.

Une nuance importante : la profondeur corrige les erreurs **aléatoires** par un vote majoritaire entre lectures. Elle ne corrige pas les erreurs **systématiques**, qui se répètent au même endroit sur toutes les lectures.

**Quelle accession choisir ?** Pour SA62 pris isolément, 137x semble meilleur. Mais seuls quelques isolats ont été séquencés par Lab1 ou Lab3, alors que la série Lab2 couvre les 18. Mélanger les deux sources créerait un **effet de lot** (*batch effect*) : une différence entre deux isolats pourrait venir du laboratoire ou du protocole, et non de la biologie, sans qu'on puisse séparer les deux causes.

> **Règle :** la comparaison des isolats se fait entre isolats provenant d'un même laboratoire, d'un même protocole, avec une profondeur comparable, pour éviter les effets de lot.

L'analyse principale utilise donc la série Lab2. Les autres ne sont pas perdues : elles serviront à un **test de reproductibilité**, en vérifiant que le pipeline trouve les mêmes résistances avec les données de plusieurs laboratoires (trois pour SA62 et SA63, deux pour SA67).

### Étape 4. Curer la liste des isolats

**La question à se poser :** tous les échantillons sont-ils ce qu'ils prétendent être ?

- **SA70 est retiré.** Malgré son nom, c'est un *Staphylococcus simulans*, et il n'a pas d'antibiogramme. Le nom d'un échantillon ne garantit pas son contenu : le pipeline devra donc **vérifier l'espèce de chaque assemblage**, au lieu de faire confiance aux métadonnées. Il reste **18 isolats**.
- **Trois souches de référence** figurent dans le jeu : SA61 (COL, SARM), SA62 (Newman, SASM) et SA67 (ATCC 10832, aussi appelée Wood 46, SASM). Leur génome complet a déjà été publié. Elles fournissent une **vérité terrain** : on pourra comparer nos assemblages aux génomes publiés pour mesurer les erreurs, et vérifier que les gènes de résistance détectés sont bien ceux attendus.

Un contrôle phénotypique vérifie la *conclusion* du pipeline ; un génome de référence vérifie le *chemin* qui y mène.

### Étape 5. Vérifier la cohérence des antibiogrammes

**La question à se poser :** les résultats de laboratoire publiés sont-ils fiables ?

Le fichier d'antibiogrammes donne, pour chaque isolat et chaque antibiotique, une interprétation (S, I ou R) et une CMI, selon EUCAST 2023. L'interprétation n'est qu'une **déduction** : on compare la CMI au seuil EUCAST. J'ai donc vérifié, ligne par ligne, que chaque interprétation correspondait bien à sa CMI.

Exemple pour la vancomycine : 9 isolats sur 18 sont classés « R », alors que leur CMI vaut 0,5 à 1 mg/L, bien en dessous du seuil de résistance EUCAST (2 mg/L). Une résistance à la vancomycine est d'ailleurs extrêmement rare chez *S. aureus* : 50 % de résistants dans un jeu clinique aurait dû alerter, même sans regarder les CMI.

Bilan de la vérification (seuils à confirmer dans la table EUCAST en vigueur) :

| Antibiotique | R / S | Décision |
| --- | --- | --- |
| Céfoxitine (dépistage) / oxacilline | 12 / 6 | Cohérent : retenu |
| Benzylpénicilline | 14 / 4 | Cohérent : retenu |
| Gentamicine | 3 / 15 | Cohérent : retenu |
| Érythromycine | 4 / 14 | Cohérent : retenu |
| Lignes « + » (ampicilline, céfalexine…) | - | Sans CMI, interprétation déduite d'un autre antibiotique : exclues |
| Fluoroquinolones, linézolide, tigécycline, fosfomycine, acide fusidique, mupirocine | Tous I ou tous S | Aucun contraste résistant / sensible : exclus |
| Vancomycine, rifampicine, triméthoprime/sulfaméthoxazole, clindamycine, tétracycline, teicoplanine, daptomycine | - | Interprétations incompatibles avec les CMI : exclus |

**Le diagnostic.** Les étiquettes R/S semblent avoir glissé d'une ligne à l'autre. Par exemple, les isolats classés « R » au triméthoprime/sulfaméthoxazole sont exactement les isolats résistants à l'érythromycine. Il s'agit d'une erreur de manipulation du fichier, pas d'une contamination : une contamination modifierait les **mesures** (les CMI), alors qu'une erreur de fichier modifie les **étiquettes**.

**L'alternative écartée.** On pourrait recalculer les interprétations à partir des CMI et des seuils EUCAST. Certains indices suggèrent que les CMI sont restées à leur place : chaque ligne présente la gamme de concentrations propre à son antibiotique, et les CMI élevées en clindamycine concernent exactement les isolats résistants à l'érythromycine, ce qui est biologiquement attendu. Mais on ne sait pas expliquer comment les interprétations auraient pu glisser sans que les CMI de la même ligne bougent. J'ai donc choisi de ne pas prendre ce risque. La réinterprétation pourra faire l'objet d'une analyse complémentaire, présentée à part.

**Un piège à éviter.** Utiliser les génomes pour « corriger » un phénotype douteux serait un raisonnement circulaire : on mesurerait ensuite la concordance entre deux données qu'on aurait rendues identiques.

### Étape 6. Fixer N

**La question à se poser :** combien d'isolats compte chaque groupe de comparaison ?

N se calcule **par antibiotique** : c'est le plus petit des deux groupes, résistants ou sensibles. Additionner les résistants de plusieurs antibiotiques compterait plusieurs fois le même isolat.

| Antibiotique | Résistants / sensibles | N (plus petit groupe) |
| --- | --- | --- |
| Gentamicine | 3 / 15 | 3 |
| Benzylpénicilline | 14 / 4 | 4 |
| Érythromycine | 4 / 14 | 4 |
| Céfoxitine / oxacilline | 12 / 6 | 6 |

Avec N = 3, chaque isolat pèse environ un tiers du groupe. Les résultats seront donc présentés **antibiotique par antibiotique, avec leurs effectifs** (par exemple « 3 R / 15 S »), et considérés comme indicatifs, conformément à la limite assumée en phase 1.

### Bilan de la phase 2

**Le jeu de données retenu.**

| Critère de la fiche projet | Statut |
| --- | --- |
| Lectures Nanopore brutes et accessibles | ✅ R10.4.1, chimie V14 ; FASTQ disponibles sur SRA |
| Antibiogramme pour chaque isolat | ✅ 18 isolats |
| Molécule exacte testée | ✅ |
| Référentiel | ✅ EUCAST 2023 |
| Valeurs de CMI | ✅ |
| Diversité génétique | ⏳ À mesurer par MLST en phase 3 (isolats d'Allemagne, du Nigeria, des États-Unis et du Royaume-Uni, collectés de 2006 à 2020) |
| Contrôles phénotypiques | ✅ Pour 4 antibiotiques, N de 3 à 6 |
| Source homogène | ✅ Accessions nouvelles, un seul laboratoire |

**Les pièges de cette phase.**

| Piège | Réflexe à adopter |
| --- | --- |
| Faire confiance à la colonne d'interprétation | Recouper interprétation, CMI et seuils |
| Additionner des effectifs entre antibiotiques | Calculer N antibiotique par antibiotique |
| Choisir la meilleure donnée pour un isolat isolé | Privilégier une source homogène pour tous les isolats |
| Changer de méthode pour obtenir un N plus grand | Ne changer de méthode que sur une nouvelle preuve |
| Croire le nom d'un échantillon | Vérifier l'espèce dans les métadonnées, puis dans le génome |
| Deviner face à une métadonnée ambiguë | Formuler une hypothèse et la vérifier à la source |

**Questions transmises à la phase 3.**

- L'étude multicentrique d'origine a observé, même en R10.4.1, des erreurs systématiques liées à la **méthylation** de l'ADN, qui faussent le typage de certaines souches. Quelles conséquences pour la détection des mutations ponctuelles ?
- Quelle étape pour vérifier l'espèce et détecter une contamination ?
- Quels seuils d'identité et de couverture pour la détection des gènes ?
- Comment comparer les assemblages des souches de référence à leurs génomes publiés ?
- Comment organiser le test de reproductibilité entre les laboratoires ?

---

## 4. Phase 3 : conception de la stratégie

La phase 3 transforme la question et les données en un pipeline complet, dont chaque étape et chaque outil sont justifiés par une source ou une contrainte. Le principe : **on dessine les étapes avant de choisir les outils**, et on choisit chaque outil avec la même méthode que pour les articles en phase 1 (critères, puis *benchmark* publié, puis tableau de décision).

### Étape 1. Dessiner le squelette du pipeline

**La question à se poser :** quelles étapes mènent des lectures brutes au tableau de concordance, et qu'est-ce qui entre et sort de chacune ?

Un premier squelette vient naturellement : contrôle qualité des lectures, assemblage, vérification de l'espèce, recherche des gènes de résistance, comparaison. Il faut ensuite le **confronter aux décisions des phases précédentes**, qui imposent des étapes supplémentaires :

- le critère de **diversité génétique** impose un typage MLST ;
- la règle « la résistance ne vient pas que des gènes acquis » impose de détecter aussi les **mutations** ;
- un assemblage peut être raté : il faut un **contrôle qualité de l'assemblage** ;
- les **souches de référence** et les **deux laboratoires** permettent des analyses de validation.

Quatre principes de conception à retenir :

1. **Une sortie peut être un tableau.** Le MLST ne modifie pas le génome : il produit un tableau isolat → ST.
2. **Un pipeline est souvent un arbre, pas une ligne droite.** Le MLST et la détection des résistances lisent tous deux l'assemblage et partent en parallèle.
3. **On analyse chaque isolat, même si plusieurs partagent un ST.** Un même ST ne signifie pas un clone (le MLST ne regarde que 7 gènes) ; les gènes de résistance sont souvent sur des plasmides, gagnés ou perdus indépendamment du ST ; et chaque isolat a son propre antibiogramme. L'indépendance des isolats (phase 1) intervient à **l'interprétation**, pas à l'analyse.
4. **« Reproductibilité » a deux sens.** La reproductibilité *informatique* (relancer l'analyse et obtenir les mêmes résultats) est assurée par Nextflow et les conteneurs. La reproductibilité *expérimentale* (le même isolat séquencé par deux laboratoires donne-t-il les mêmes résistances ?) se teste avec les données des trois laboratoires pour SA62 et SA63, et de deux pour SA67.

```
FASTQ bruts (accessions novel, 18 isolats)
   │
   ▼
1. Mesure de la profondeur ──► tableau de profondeurs ; exclusion sous 20x
   │
   ▼
2. Filtrage + assemblage + polissage ──► génome FASTA
   │
   ▼
3. Contrôle qualité de l'assemblage + vérification de l'espèce ──► tableau de statuts QC
   │      └─ 3bis. Validation : 3 souches de référence vs génomes publiés ──► tableau d'écarts
   ▼
   ├──► 4a. Typage MLST ──► tableau isolat → ST
   │
   └──► 4b. Détection des résistances ──► prédictions par antibiotique
                    │
                    ▼
5. Comparaison ◄── antibiogrammes (4 antibiotiques)
   ──► tableau 2 × 2 par antibiotique + profondeur et ST de chaque isolat
```

### Étape 2. Fixer les règles de contrôle qualité avant de voir les données

**La question à se poser :** qu'est-ce qu'un « bon » assemblage de *S. aureus*, en chiffres ?

Contrôler un assemblage en le comparant à un génome de référence d'une **autre lignée** est trompeur : chaque lignée possède des gènes, des prophages et des plasmides propres, et des régions « manqueraient » sans que l'assemblage soit en cause. On utilise plutôt des **critères attendus pour l'espèce**.

**Trouver des seuils sourcés.** NCBI publie, pour chaque espèce, une fourchette de taille de génome qu'il utilise lui-même pour signaler les assemblages anormaux ([règle](https://ncbi.nlm.nih.gov/assembly/help/genome-size-check) ; fichier [species_genome_size.txt.gz](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/species_genome_size.txt.gz)). Pour *S. aureus* (identifiant taxonomique 1280) :

```bash
zcat species_genome_size.txt.gz | head -1                  # noms des colonnes (gzcat sur Mac)
zcat species_genome_size.txt.gz | awk -F'\t' '$1==1280'    # ligne de S. aureus
# 1280  2200000  3400000  2800000  138223  manually-set
```

Soit une taille minimale de 2,2 Mb, une taille maximale de 3,4 Mb et une taille attendue de 2,8 Mb, calculées sur 138 223 génomes.

**Une règle de classement doit être :**
- **exhaustive** : toute valeur tombe dans une case ;
- **sans chevauchement** : une valeur ne tombe que dans une case ;
- **mesurable** : « quelques petits contigs » ne se calcule pas.

Attention à la traduction en code : « supérieur à 2,2 Mb **ou** inférieur à 3,4 Mb » laisse tout passer (un génome de 4,5 Mb est bien supérieur à 2,2 Mb). Il faut « **et** ».

**Le nombre de contigs est un critère fragile.** *S. aureus* possède un seul chromosome circulaire, plus zéro ou plusieurs plasmides. Un isolat portant quatre plasmides aurait cinq contigs pour un assemblage parfait. La bonne question est : **le chromosome est-il en un seul morceau ?** Elle se mesure par la taille du plus grand contig.

| Critère | Conforme | Mis à l'écart | Source |
| --- | --- | --- | --- |
| Profondeur | ≥ 20x | < 20x | FAQ de Flye |
| Taille totale | 2,2 à 3,4 Mb | En dehors | NCBI |
| Plus grand contig | 2,2 à 3,4 Mb | En dehors (chromosome fragmenté ou anormal) | NCBI |
| Complétude / contamination | ≥ 99 % / ≤ 5 % | En dehors | Nagy et al. |
| Espèce | ANI ≥ 95 % avec *S. aureus*, sur une fraction alignée suffisante | Autre espèce : exclu | Seuil d'espèce usuel |

**Le pipeline signale, l'humain décide.** Chaque isolat reçoit un statut (conforme, mis à l'écart, exclu) et une raison. Aucun ne disparaît en silence : un lecteur doit pouvoir savoir combien d'isolats ont été écartés, et pourquoi.

**Fixer les règles avant de voir les données.** Sinon, on risque de les ajuster selon que les résultats arrangent ou non.

**Le cas de la profondeur hétérogène.** Sous-échantillonner, c'est retirer des lectures au hasard jusqu'à une profondeur cible : on peut **plafonner** les isolats trop profonds, jamais **relever** ceux qui ne le sont pas assez. Trois options s'offraient :

| Option | Avantage | Risque |
| --- | --- | --- |
| Tout ramener à la profondeur la plus basse | Homogénéité parfaite | Dégrade tous les isolats au niveau du plus faible |
| Accepter l'écart et le documenter | Chaque isolat garde sa meilleure qualité | Une discordance pourrait venir de la profondeur |
| Seuil minimal | Écarte les assemblages peu fiables | Réduit N, déjà très petit |

J'ai combiné les deux dernières : **exclusion sous 20x** (borne basse de la FAQ de Flye), puis **écart accepté et documenté** au-dessus. La profondeur de chaque isolat figure dans le tableau final, et l'on vérifie si les discordances se concentrent sur les isolats les moins profonds.

### Étape 3. Choisir l'assembleur

**Les critères :** accepter des FASTQ de lectures longues Nanopore ; être adapté à la profondeur des données ; fonctionner sans GPU ; rester sobre en mémoire ; **circulariser** le chromosome et les plasmides ; **récupérer les petits plasmides**, qui portent souvent des gènes de résistance ; être reconnu, maintenu et disponible en conteneur.

**Le benchmark retenu :** Nagy et al. (2026, *Microbial Genomics*), sur 92 isolats cliniques d'entérobactéries séquencés en Nanopore seul, chimie R10. Il est préféré à une étude portant sur une seule souche de laboratoire (*E. coli* DH5α), moins représentative.

| Critère | Flye | Hybracter (mode long) | Autocycler |
| --- | --- | --- | --- |
| Circularisation du chromosome | 85 % | 87 % | 95 % |
| Récupération des plasmides | 56 % | 96 % | 96 % |
| Coût de calcul | Faible | Modéré | Très élevé |

**Deux calculs pour trancher.**

1. **Le coût d'Autocycler.** Nagy et al. rapportent 13 428 heures-CPU pour 92 isolats, soit environ 146 heures par isolat. Pour 18 isolats : environ 2 600 heures, c'est-à-dire près de **22 mois** de quota gratuit Codespaces (120 heures-cœur par mois). Autocycler est exclu.
2. **La taille des plasmides de *S. aureus*.** Nagy et al. indiquent que Flye peine surtout avec les plasmides de **moins de 10 kb**. Or pE194, qui porte *ermC* (érythromycine), fait **3 728 pb** ; pT181, qui porte *tetK* (tétracycline), **4 437 pb**. Un isolat portant *ermC* sur un petit plasmide perdu à l'assemblage serait prédit sensible à tort : un faux négatif, de cause bio-informatique, sur l'un des quatre antibiotiques étudiés. Flye seul est exclu.

**Choix : Hybracter (mode long).** Ce n'est pas un concurrent de Flye mais un pipeline qui l'utilise pour le chromosome, puis ajoute Plassembler pour récupérer les petits plasmides, et une étape de polissage. Sa documentation prévoit 32 Go de mémoire pour les grosses tâches, mais ce sont des valeurs par défaut configurables, et l'outil est conçu pour tourner sur un ordinateur portable à 4 cœurs, sans GPU. **Condition de validation :** un premier test sur un seul isolat (SA62), mémoire limitée à 14 Go, en relevant la consommation réelle dans le rapport `trace` de Nextflow.

**À retenir.** Un outil qui tourne bien sur sa machine mais perd les gènes que l'on cherche ne répond pas à la question scientifique. Il faut confronter chaque faiblesse documentée d'un outil à ses propres cibles.

### Étape 4. Choisir l'outil de détection des résistances

**Les critères :** détecter les gènes acquis **et** les mutations chromosomiques ; appliquer des seuils d'identité et de couverture explicites ; s'appuyer sur une base de données identifiée ; fournir une **prédiction par antibiotique**.

**Le benchmark retenu :** Ring et al. (2026), qui compare 8 outils sur 201 jeux de données Nanopore couvrant 27 espèces, avec des antibiogrammes comme référence.

| Critère | ResFinder | AMRFinderPlus | DeepARG |
| --- | --- | --- | --- |
| Gènes acquis | Oui | Oui | Oui |
| Mutations | Oui (PointFinder) | Oui (`--organism Staphylococcus_aureus`) | Non |
| Identité minimale | 80 % | Seuils curés NCBI | 50 % |
| Résultats (moyenne sur 27 espèces) | Exactitude équilibrée 0,80 ; sensibilité 0,57 ; spécificité 0,88 | Sensibilité 0,43 → 0,56 en mode espèce ; spécificité 0,85 → 0,82 | Sensibilité 0,65 ; spécificité 0,52 |

**Ajuster le poids d'un critère à sa question.** Avant de trancher, j'ai vérifié dans la base [CARD](https://card.mcmaster.ca) l'origine des déterminants des quatre antibiotiques retenus :

| Antibiotique | Déterminant principal chez *S. aureus* (ancien nom) | Localisation (Lyon et Skurray, 1987, tableau 1) | Origine |
| --- | --- | --- | --- |
| Céfoxitine / oxacilline | *mecA* (*mec*) | C::Tn | Gène acquis. On sait aujourd'hui qu'il est porté par la cassette SCC*mec*, un élément mobile intégré au chromosome |
| Benzylpénicilline | *blaZ* (*penP*) | P, C::P, P::Tn, C::Tn | Gène acquis (bêta-lactamase), sur plasmide ou élément mobile intégré |
| Gentamicine | *aac(6')-Ie-aph(2'')-Ia* (*aacA-aphD*) | P, P::Tn, C::Tn | Gène acquis (enzyme bifonctionnelle d'acétylation et de phosphorylation) |
| Érythromycine | *ermC* | P | Gène acquis, porté par de petits plasmides (pE194 : 3 728 pb) |

*Légende : C = chromosome ; P = plasmide ; Tn = transposon ; C::P = plasmide intégré au chromosome ; P::Tn = transposon intégré à un plasmide ; C::Tn = transposon intégré au chromosome.*

**Localisation et origine sont deux questions différentes.** La localisation dit où se trouve le gène ; l'origine dit comment la bactérie l'a obtenu. Un gène peut être chromosomique et pourtant acquis, lorsqu'un élément mobile s'est intégré au chromosome (codes C::P et C::Tn).
Conséquence pour le pipeline : selon l'isolat, un même gène peut se trouver sur le chromosome ou sur un petit plasmide. L'assemblage doit capturer les deux, ce qui conforte le choix de Hybracter (Flye pour le chromosome, Plassembler pour les petits plasmides).

Une précaution sur les sources : la revue de 1987 décrit *mec* comme un transposon intégré au chromosome ; son support exact, la cassette SCC*mec*, a été caractérisé plus tard. Les noms de gènes ont aussi changé. Elle est donc citée en complément des fiches CARD, qui sont à jour.

Les quatre sont des gènes acquis. Pour **cette** comparaison, la détection des mutations n'est donc pas décisive. Elle le redeviendrait si l'on élargissait l'étude aux fluoroquinolones ou à la rifampicine.

**Lire une fiche CARD :** la *définition* indique souvent l'origine (« acquired by lateral gene transfer », « encoded by plasmids ») ; le *mécanisme de résistance* et le *type de modèle* la confirment (*protein homolog model* : la présence du gène suffit ; *protein variant model* : il s'agit d'une mutation). Astuce : un nom de gène plein d'apostrophes se cherche mieux par un fragment ou un synonyme (*aacA-aphD*).

**Choix : ResFinder.** Meilleure exactitude équilibrée du benchmark, et une prédiction de phénotype par antibiotique, directement utilisable pour le tableau 2 × 2. Prudence de formulation : ces chiffres sont des **moyennes sur 27 espèces**, pas des performances mesurées chez *S. aureus*.

### Étape 5. Choisir les autres outils

**La question à se poser :** les outils utilisés dans un article de référence conviennent-ils à **mes** contraintes et à **ma** question ?

Le point de départ est la liste des outils de Nagy et al. Ce qui convient à un laboratoire travaillant sur un serveur cloud ne convient pas forcément à 16 Go de mémoire et 15 Go de stockage.

| Étape | Outil | Décision | Raison |
| --- | --- | --- | --- |
| Téléchargement des lectures | nf-core/fetchngs | Garder | Récupère les FASTQ par accession SRA via ENA, vérifie les sommes MD5 et produit le tableau d'échantillons. Pipeline séparé, lancé avant le pipeline principal |
| Mesure de la profondeur | SeqKit | Garder | Pour **mesurer** la profondeur de chaque isolat ; le filtrage est déjà fait par Hybracter |
| Contrôle qualité de l'assemblage | CheckM2 | Garder | Complétude et contamination. La **longueur moyenne des gènes** sert d'indicateur indirect des erreurs d'insertion ou de délétion, qui tronquent les protéines : un moyen de surveiller les erreurs liées à la méthylation |
| Vérification de l'espèce | FastANI, contre NCTC 8325 | Garder | La question est binaire (*S. aureus* ou non). Référence reconnue par NCBI, génome complet, accession versionnée |
| Vérification de l'espèce | Kraken2 | Écarter | Même la base réduite (8 Go) occupe plus de la moitié du quota de stockage |
| Typage | mlst | Garder | Mesure la diversité. Lancé **après** la vérification de l'espèce : appliqué à une autre espèce, un schéma MLST ne trouve aucun allèle, en trouve une partie, ou attribue un ST trompeur. Le MLST ne prouve pas l'espèce |
| Validation sur les souches de référence | dnadiff (MUMmer4) | Garder | Aligne l'assemblage sur le génome publié de la même souche et liste les SNP, indels et régions manquantes |
| Sous-échantillonnage à 60x | scripts d'Autocycler | Écarter | Une partie des isolats est sous 60x ; Hybracter plafonne déjà les plus profonds |
| Annotation | Bakta | Écarter | Annote tous les gènes ; ne répond pas à la question de la résistance |
| Comparaison | Script R | Garder | Tableau 2 × 2 par antibiotique, avec la profondeur et le ST de chaque isolat |

**Quand la documentation ne dit rien, on mesure.** Les tailles des conteneurs et des bases de données ne sont pas toutes documentées (la base CheckM2 pèse 1,7 Go compressée ; le conteneur Hybracter inclut sa propre base). Leur taille réelle sera mesurée en phase 4 (`docker images`, `du -sh`).

### Bilan de la phase 3

| Piège | Réflexe à adopter |
| --- | --- |
| Choisir des outils avant d'avoir dessiné les étapes | Squelette d'abord, avec entrées et sorties |
| Analyser un représentant par ST | Analyser chaque isolat ; traiter l'indépendance à l'interprétation |
| Contrôler un assemblage contre une référence d'une autre lignée | Critères attendus pour l'espèce ; comparaison à un génome publié seulement pour la même souche |
| Écrire des règles de QC floues ou incomplètes | Règles exhaustives, sans chevauchement, chiffrées et sourcées |
| Écrire « ou » au lieu de « et » | Tester la règle sur quelques cas avant de la coder |
| Choisir l'outil qui tourne sur sa machine sans vérifier qu'il répond à la question | Confronter les faiblesses documentées à ses propres cibles |
| Recopier les outils d'un article | Vérifier stockage, mémoire et utilité pour sa question |
| Appliquer un critère avec le même poids partout | Ajuster son poids à la question réelle |
| Croire les appréciations d'un tableau généré par une IA | Ne garder que les chiffres sourcés |

**Questions transmises à la phase 4.**

- Mesurer la taille réelle des conteneurs et des bases de données, et vérifier qu'elle tient dans 15 Go.
- Tester Hybracter sur SA62 avec 14 Go de mémoire.
- Noter l'accession RefSeq exacte du génome NCTC 8325.
- Vérifier si PointFinder couvre *S. aureus* dans la version en ligne de commande utilisée (utile si l'étude s'élargit à des résistances par mutation).

---

## 5. Phase 4 : implémentation Nextflow

La phase 4 transforme la stratégie en pipeline Nextflow DSL2, **un module à la fois** : chaque module est testé sur un isolat, puis validé, avant d'ajouter le suivant. Elle montre surtout que **les données réelles obligent à revoir des décisions prises sur le papier**, et qu'une décision ne se change que sur une mesure.

> **État d'avancement :** les neuf étapes du pipeline fonctionnent et s'enchaînent sur un isolat test, de la lecture brute au phénotype prédit par antibiotique. Le passage à l'échelle est engagé.

### Étape 1. Comprendre ce que fait Nextflow avant d'écrire du code

**La question à se poser :** si je relance le pipeline après avoir changé un paramètre, quelles étapes seront refaites ?

Nextflow calcule pour chaque tâche une **empreinte** (*hash*) à partir de :

- le nom du process ;
- **le texte du script, une fois les variables remplacées par leur valeur** ;
- les fichiers et valeurs d'entrée ;
- le conteneur.

Avec l'option `-resume`, une tâche dont l'empreinte n'a pas changé est reprise du cache ; les autres sont relancées. Un paramètre comme `--min_depth 40` ne relance donc **que les process dont le script l'utilise**.

Trois endroits permettent de vérifier ce que Nextflow a réellement fait :

| Où regarder | Ce qu'on y trouve |
| --- | --- |
| `work/<xx>/<…>/.command.sh` | La commande exacte lancée, variables remplacées |
| `work/<xx>/<…>/.command.err` | Les messages d'erreur de la tâche |
| `nextflow log <nom_du_lancement> -f name,status,realtime,peak_rss` | Durée et mémoire **réellement** consommées par chaque tâche |

**À retenir.** La mémoire réservée à une tâche n'est pas la mémoire consommée : SeqKit a utilisé 24 Mo sur les 4 Go réservés. Seul le rapport `trace` (ou `nextflow log`) le dit. Dans une commande de documentation, `<…>` désigne une valeur à remplacer : en Bash, `<` est une redirection.

### Étape 2. Mesurer la qualité réelle des données

**La question à se poser :** mes données ont-elles la qualité que leur étiquette (« R10.4.1 ») laisse supposer ?

Les statistiques de SeqKit pour le premier isolat montraient une qualité moyenne de 9,3 et seulement 35 % des bases au-dessus de Q20. Le retour à l'article d'origine explique l'écart :

- les auteurs ont déposé sur SRA le **signal brut** (FAST5), qui contient aussi des **appels de bases préliminaires** faits pendant le séquençage ;
- les FASTQ distribués par SRA et ENA sont extraits de ces appels préliminaires ;
- les bons résultats de l'article viennent d'un **nouveau basecalling** (Dorado SUP v5), qui n'a pas été déposé et qui demande un GPU.

Une image : les auteurs ont enregistré une conférence. Ils ont déposé l'enregistrement audio et les sous-titres automatiques, puis ont publié des résultats fondés sur une transcription soignée, qu'ils n'ont pas déposée. On n'a que les sous-titres.

Deux vérifications ont permis de l'établir :

1. **À la source.** Sur la page SRA d'une accession, l'onglet *Data access* liste les fichiers réellement déposés : ici, un seul fichier FAST5. « L'article n'en parle pas » ne veut pas dire « ça n'existe pas » : on vérifie.
2. **Dans les fichiers.** L'en-tête des lectures (`zcat fichier.fastq.gz | head -1`) contient normalement le modèle de basecalling. SRA l'a remplacé par un simple identifiant : **le modèle est perdu**.

**Calculer un taux d'erreur à partir d'une qualité.** erreur = 10^(−Q/10). Q10 correspond à 10 % d'erreur, Q15 à 3,2 %, Q20 à 1 %. Ce calcul a permis de repérer une erreur dans la légende d'un tableau de l'article, qui associait Q15 à 0,05 % d'erreur.

**Un piège de raisonnement : la variable confondue.** Pour mesurer l'effet de la qualité, on pourrait comparer un assemblage fait avec toutes les lectures et un autre fait avec les lectures ≥ Q10. Mais ce filtre change **deux choses à la fois** : la qualité augmente et la profondeur baisse (de 39x à 16x ici). Si le résultat change, impossible de savoir pourquoi. Pour isoler l'effet de la qualité, il faudrait un troisième jeu, tiré au hasard, à la même profondeur que le jeu filtré.

Décision prise ici : la profondeur des lectures ≥ Q10 est calculée **à titre d'information**. La règle de profondeur, fixée avant de voir les données, ne change pas.

**À retenir.** On mesure ses données avant de faire confiance à leur étiquette. Une comparaison n'isole un effet que si une seule variable change.

### Étape 3. Faire évoluer un module

**La question à se poser :** comment ajouter un calcul à un module existant sans introduire d'erreur silencieuse ?

Ajouter la profondeur ≥ Q10 a demandé de modifier deux process. Quatre points techniques en sont ressortis :

| Point | Explication |
| --- | --- |
| Un tuple peut contenir plusieurs fichiers | `tuple val(sample), path("a.tsv"), path("b.tsv")` : un `path()` par fichier |
| Un outil lit le pipe seulement sans fichier en argument | Dans `seqkit seq -Q 10 lectures.fq.gz \| seqkit stats`, ajouter un fichier après `seqkit stats` lui ferait ignorer le pipe |
| Un pipe ne s'arrête pas quand la première commande échoue | La commande suivante reçoit une entrée vide et produit un résultat vide, sans erreur. On ajoute `process.shell = ['/bin/bash', '-euo', 'pipefail']` dans `nextflow.config` |
| Un outil conteneurisé n'existe pas dans le terminal | Pour le lancer à la main, on utilise le même conteneur : `docker run --rm -v "$PWD":/data -w /data <image> <commande>` |

**Lire deux fichiers avec awk.** awk lit ses fichiers l'un après l'autre, avec deux compteurs : `NR` compte les lignes depuis le début, `FNR` repart à 1 à chaque fichier. La condition `NR==FNR` n'est donc vraie que dans le premier fichier. Cette méthode dépend de **l'ordre** des fichiers : inversés, les valeurs le seraient aussi, sans aucun message d'erreur. Il est plus sûr de distinguer les fichiers par leur **nom** :

```awk
FNR==1                 { repérer la colonne ; next }
FILENAME ~ /stats_all/ { all = $c }
FILENAME ~ /stats_Q10/ { q10 = $c }
```

**À retenir.** Quand un code distingue ses entrées par leur position, une erreur d'ordre ne plante pas : elle donne un résultat faux mais plausible.

### Étape 4. Vérifier qu'un outil tient dans ses ressources

**La question à se poser :** l'outil choisi en phase 3 tient-il réellement sur ma machine ?

La phase 3 avait prévu de mesurer la taille des conteneurs. La mesure a changé le plan :

| Image | Taille compressée (registre) | Résultat |
| --- | --- | --- |
| Hybracter 0.14.1 | ≈ 6,5 Gio | Téléchargement impossible : `no space left on device` avec 18 Go libres |
| Flye + Plassembler + Medaka | ≈ 2,5 Go au total | 10,2 Go une fois décompressées |

Hybracter est un pipeline qui enchaîne lui-même plusieurs outils. Ses étapes principales ont été reproduites dans Nextflow, avec **un conteneur par outil** : Flye pour l'assemblage, Plassembler pour les petits plasmides, Medaka pour le polissage.

**Lire une page de registre (quay.io, Docker Hub).** Deux versions qui ont le même identifiant de manifeste sont la même image (par exemple `latest` et la dernière version numérotée). On fige toujours une version numérotée. La taille affichée est **compressée** : sur le disque, il faut compter environ 4 fois plus ici.

**Deux limites à ne pas confondre** sur GitHub Codespaces : l'espace disque (32 Go, dont 13 Go déjà pris par le système), qui fait échouer un téléchargement, et le quota gratuit de 15 Go, facturé selon l'espace occupé et la durée, même quand le Codespace est arrêté.

**À retenir.** Une décision de conception se change sur une preuve. Ici, la preuve est une mesure. Les performances publiées d'un outil (ici, Hybracter dans Nagy et al.) ne s'appliquent pas automatiquement à une version reconstruite : elles deviennent une hypothèse à vérifier.

### Étape 5. Régler les outils d'après les données

**La question à se poser :** sur quoi fonder la valeur d'un paramètre ?

| Paramètre | Valeur | Justification |
| --- | --- | --- |
| Mode de Flye | `--nano-raw` | La documentation de Flye définit ses modes par taux d'erreur : `--nano-hq` pour moins de 5 %, `--nano-raw` pour moins de 20 %. Lectures à Q 9,3, soit environ 12 % d'erreur ; Flye a mesuré 10,7 % pendant l'assemblage |
| Couverture d'assemblage | `--asm-coverage 100` avec `--genome-size` | Au-delà de 100x, Flye fait son assemblage initial sur les lectures les plus longues, comme le conseille sa FAQ |
| Taille minimale du chromosome (Plassembler) | 2 200 000 pb | Borne basse NCBI pour *S. aureus*, la même que la règle de QC. Trop haute, le chromosome ne serait pas reconnu et les plasmides ne seraient pas cherchés |

**À retenir.** On paramètre un outil d'après les propriétés **mesurées** des données, pas d'après leur étiquette. La meilleure source pour un paramètre est souvent la documentation de l'outil lui-même.

### Étape 6. Choisir un isolat test représentatif

**La question à se poser :** l'isolat sur lequel je teste mon pipeline est-il typique de mes données ?

Le premier isolat test, SA62, a donné un chromosome en 3 morceaux. La règle de QC (plus grand contig ≥ 2,2 Mb) l'a mis à l'écart, ce pour quoi elle avait été écrite. Le fichier `assembly_info.txt` de Flye donne la cause : un contig de 5 kb présent environ 6 fois (couverture 6 fois plus élevée, `mult. = 6`), de la taille d'un opéron ribosomique. Pour traverser une répétition, il faut des lectures plus longues qu'elle ; or la moitié des bases de SA62 sont dans des lectures de moins de 5,3 kb.

Avant de conclure à un échec du pipeline, les métadonnées d'ENA ont permis de situer SA62 parmi les 18 isolats, **sans rien télécharger** :

```bash
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1091452&result=read_run&fields=run_accession,library_name,read_count,base_count&format=tsv"
```

| | SA62 | 17 autres isolats |
| --- | --- | --- |
| Profondeur | 39x | 130 à 252x |
| Longueur moyenne des lectures | 2,2 kb | 2,7 à 5,8 kb |

SA62 était le pire cas de la série. Le test a repris sur **SA67**, une autre souche de référence, à 225x : chromosome de 2,76 Mb, ensuite circularisé par Plassembler. Les deux isolats ont la même qualité de bases : c'est la **profondeur** et la **longueur des lectures** qui font la différence.

**À retenir.** On ne juge pas un pipeline sur un seul isolat sans savoir où il se situe dans la distribution des données. Et on regarde toutes les sorties d'un lancement, pas seulement celle de l'étape qu'on vient d'ajouter.

### Étape 7. Mesurer dans le process, décider dans le workflow

**La question à se poser :** où placer un contrôle qualité qui doit arrêter un isolat ?

Plassembler s'arrête avec une erreur quand il ne trouve pas de chromosome, et Nextflow arrête alors **tout** le pipeline, y compris les isolats qui allaient bien. Plusieurs solutions sont possibles :

| Solution | Problème |
| --- | --- |
| Ignorer les erreurs (`errorStrategy 'ignore'`) | Masque aussi les vraies pannes : un isolat disparaît sans trace |
| Mettre le test et le seuil dans le script de Flye | Changer le seuil relancerait tous les assemblages (règle de l'empreinte, étape 1) |
| Mettre le test dans le script de Plassembler | Il laisserait passer un résultat vide, que chaque étape suivante devrait tester |
| **Mesurer dans Flye, décider dans le workflow** | La solution retenue |

```groovy
// Dans le process FLYE : la mesure
output:
tuple val(sample), path("${sample}_flye"), env('MAX_LEN')

// Dans le workflow : la décision et l'aiguillage
flye_qc = FLYE.out.branch { sample, dir, max_len ->
    complet:   max_len.toLong() >= params.chromosome_min
    fragmente: true
}
flye_qc.fragmente.view { sample, dir, max_len -> "${sample} : chromosome fragmenté, mis à l'écart" }
```

Le même principe a ensuite servi pour la profondeur : `DEPTH_QC` renvoie le statut qu'il écrit dans le tableau, et le workflow s'en sert pour n'envoyer à Flye que les isolats conformes. La règle est écrite à un seul endroit : le tableau et l'aiguillage ne peuvent pas se contredire.

Trois réflexes Nextflow appris en route :

- un `WARN: Access to undefined parameter` annonce presque toujours l'erreur qui suit : le paramètre manque dans `nextflow.config`, et Nextflow le remplace par `null` ;
- un process ne peut être appelé qu'**une fois** par workflow ;
- `join` associe deux canaux par leur premier élément (le nom de l'isolat) : les lectures d'un isolat ne peuvent pas être associées à l'assemblage d'un autre.

**À retenir.** Dans un process, on mesure. Dans le workflow, on décide et on aiguille. Chaque process ne reçoit que ce qu'il peut traiter.

### Étape 8. Valider sur une souche de référence

**La question à se poser :** comment savoir si un réglage améliore réellement le résultat ?

**Le problème.** Medaka, l'outil de polissage, choisit son modèle d'après le basecalling. Ici, le modèle de basecalling est perdu (étape 2). Medaka ne peut pas le **deviner**, mais on peut lui **imposer** un modèle avec `-m`. Il l'utilise alors sans vérifier qu'il convient : il peut corriger l'assemblage, ou le dégrader.

**La méthode.** On compare l'assemblage, avant et après Medaka, au génome publié de la même souche, avec `dnadiff` (MUMmer4). Chaque différence est une erreur probable.

| Mesure, SA67 face à Wood 46 | Flye seul | Flye + Medaka |
| --- | --- | --- |
| Identité moyenne | 99,68 % | 99,79 % |
| SNP | 2 066 | 523 |
| Indels | 4 767 | 3 834 |
| Total des différences | 6 833 | 4 357 (−36 %) |

Le modèle bactérien de Medaka est donc gardé. Les indels restants (88 % des différences) sont typiques des lectures Nanopore. Dans un gène, un indel décale le cadre de lecture et tronque la protéine : c'est une cause possible de faux négatif, à garder en tête pour interpréter les discordances.

**Vérifier ce qu'est vraiment une référence.** Le génome de Wood 46 est publié comme « complet ». Une fois téléchargé, il compte 44 séquences : c'est un assemblage en lectures courtes Illumina. Il permet de vérifier l'exactitude des bases, mais pas la structure (chromosome circulaire ou non, plasmides). Deux réflexes au téléchargement : vérifier si le fichier est compressé (le serveur peut renvoyer un `.fasta.gz`), puis compter les séquences avec `grep -c ">"`.

**À retenir.** Quand un réglage ne peut pas être justifié par la documentation, on le justifie par une mesure sur un cas dont on connaît la réponse. C'est le rôle des souches de référence.

### Étape 9. Tester une règle dans les deux sens

**La question à se poser :** comment savoir qu'une règle d'exclusion fonctionne, si aucun de mes isolats ne la déclenche ?

Avec le seuil de 20x, tous les isolats testés passent : le chemin « exclu » n'est jamais emprunté. On provoque donc le cas en déplaçant le seuil :

```bash
nextflow run main.nf -resume --min_depth 50
```

Résultat attendu et obtenu : SA62 (39x) est exclu et n'est pas assemblé, SA67 (225x) poursuit, et SA62 reste dans le tableau des profondeurs avec le statut « exclu ». On relance ensuite avec le seuil normal.

C'est d'ailleurs en dessinant le schéma d'ensemble du projet qu'est apparu un écart : l'exclusion sous 20x figurait dans le schéma, mais pas encore dans le code. Un schéma sert aussi à relire son code.

**À retenir.** Une règle de filtrage se teste dans les deux sens : elle laisse passer ce qui doit passer, et elle bloque ce qui doit être bloqué. Si aucun vrai cas ne déclenche un chemin, on en provoque un.

### Étape 10. Quand un critère de qualité ne mesure plus ce qu'on croit

**La question à se poser :** mon assemblage est-il mauvais, ou mon critère est-il inadapté à ces données ?

CheckM2 estime la **complétude** d'un génome (quelle proportion des gènes marqueurs attendus est présente) et sa **contamination** (gènes marqueurs présents en double). Sur l'assemblage test, il rend un verdict sévère : 76 % de complétude et 6,5 % de contamination, loin des seuils fixés en phase 3.

Pourtant, la comparaison au génome de référence montrait 98,4 % du génome couvert, en un chromosome circulaire. Les deux constats sont contradictoires. Deux hypothèses :

1. l'assemblage perd réellement de la séquence ;
2. le critère ne mesure pas ce qu'on croit sur ces données.

**Le témoin positif tranche.** On applique le même outil, la même base et la même commande à un génome dont on connaît la qualité : la référence publiée de la même souche, obtenue en lectures courtes très exactes.

| Mesure | Référence (témoin) | Notre assemblage |
| --- | --- | --- |
| Complétude | **100 %** | 76,1 % |
| Contamination | **0,04 %** | 6,5 % |
| Gènes prédits | 2 652 | **4 085** |
| Longueur moyenne des gènes | 298 aa | **184 aa** |

Le témoin obtient un score parfait : l'outil fonctionne. Les deux dernières lignes donnent le mécanisme : **50 % de gènes en plus, et deux fois plus courts**. Les indels résiduels décalent le cadre de lecture, chaque gène touché est prédit en plusieurs morceaux, et les gènes marqueurs ne sont plus reconnus entiers. CheckM2 mesure ici la densité de gènes fragmentés, pas un manque d'ADN.

**Que faire d'un critère invalidé ?** Trois options, et une seule est acceptable :

| Option | Verdict |
| --- | --- |
| Garder le seuil tel quel | Tous les isolats seraient écartés, le projet s'arrête |
| Abaisser le seuil, par exemple à 70 % | Un chiffre choisi après avoir vu les données, sans source : c'est exactement ce que la règle « fixer avant de voir » interdit |
| **Requalifier le critère en indicateur** | La complétude est jugée autrement (taille de l'assemblage, taille du plus grand contig, couverture mesurée face à une référence) ; les valeurs de CheckM2 restent dans le tableau comme mesure de la qualité du consensus |

**À retenir.** Un seuil n'est valable que si l'on sait ce qu'il mesure sur **ses** données. Un témoin positif distingue un défaut de l'objet d'un défaut de l'instrument, et il coûte une seule exécution. Et quand un critère tombe, on documente ce que l'on perd : ici, la contamination par une souche de la même espèce n'est plus détectée.

### Étape 11. Chercher un seuil sourcé sur sa propre espèce

**La question à se poser :** le seuil que je reprends a-t-il été établi sur mon espèce, ou transposé depuis une autre ?

La vérification d'espèce repose sur l'**ANI** (identité nucléotidique moyenne) entre l'assemblage et un génome de référence de l'espèce. La règle de phase 3 disait : « ANI ≥ 95 %, sur une fraction alignée suffisante ». Pour coder cette règle, il faut un chiffre pour la fraction alignée.

**Un premier seuil, sourcé mais transposé.** Un laboratoire de référence n'examine que les comparaisons dépassant 70 % de bases alignées, pour deux raisons énoncées : calculer l'ANI sur une portion significative du génome, et éviter des identités élevées mais fallacieuses, obtenues sur des régions répétées. L'étude porte cependant sur des entérobactéries, et ne mentionne pas notre genre.

**Un second regard, sur l'espèce cible.** La question utile n'est pas « quel seuil de fraction alignée ? » mais « de combien mon espèce est-elle séparée de ses voisines ? ». La littérature taxonomique y répond :

| Comparaison | ANI |
| --- | --- |
| Entre isolats de l'espèce | ≈ 98,8 % |
| Espèce voisine la plus proche | 87 à 91 % |

La marge est de 6 points sous le seuil de 95 %. L'ANI seule discrimine donc largement, et la fraction alignée n'ajoute rien à la décision. Son rôle résiduel, écarter une identité élevée calculée sur un fragment minuscule, est déjà couvert en amont par les critères de taille d'assemblage.

**Décision :** décider sur l'ANI seule, avec un seuil sourcé sur l'espèce, et conserver la fraction alignée comme information.

**À retenir.** Quand un seuil n'existe pas pour votre espèce, dites-le, et cherchez la **marge réelle** entre votre espèce et ses voisines. Un critère dont on ne sait pas justifier la valeur vaut souvent moins qu'un critère plus simple dont on connaît la portée.

### Étape 12. Reconnaître une cause déjà identifiée

**La question à se poser :** ce nouveau résultat anormal est-il un problème nouveau, ou la même cause qui se manifeste ailleurs ?

Le typage MLST compare 7 gènes de ménage à une base d'allèles et attribue un *Sequence Type*. Sur l'assemblage test, aucun ST n'est attribué.

Le même témoin que précédemment donne la réponse en une exécution :

| Allèle | Référence (témoin) | Notre assemblage |
| --- | --- | --- |
| arcC | 3 | 1045 ? |
| aroE | 1 | 1081 |
| 5 autres gènes | exacts | identiques au témoin |
| **ST** | **97** | **aucun** |

Cinq allèles sur sept sont identiques ; les deux autres sont marqués comme imparfaits par l'outil lui-même. Un calcul d'ordre de grandeur confirme : le schéma couvre environ 3 150 pb, et l'assemblage porte environ 1,5 différence par kb, soit 4 à 5 erreurs attendues sur l'ensemble. **Une seule suffit à empêcher l'attribution d'un ST.**

Deux précisions utiles :

- les numéros d'allèles imparfaits (1045, 1081) ne sont pas interprétables : quand un indel rompt l'alignement, l'outil rapporte le meilleur allèle restant, qui n'a aucun rapport avec le vrai ;
- changer d'outil de typage n'aiderait pas. Un schéma à cœur de génome, qui compare un millier de gènes au lieu de sept, serait encore plus sensible aux mêmes erreurs.

**Conséquence sur un critère du projet.** La fiche projet exigeait « plusieurs ST, sans ST dominant ». Ce critère n'est plus vérifiable sous cette forme. La partie exploitable reste les **allèles appelés exactement** : deux lignées différentes diffèrent sur plusieurs des sept gènes, bien au-delà des deux erreurs observées. Le critère est donc conservé sous une forme dégradée, et la dégradation est documentée.

**À retenir.** Quand un deuxième résultat anormal apparaît, cherchez d'abord s'il découle d'une cause déjà identifiée. Une cause unique qui explique plusieurs symptômes est plus probable, et plus facile à documenter, que plusieurs causes indépendantes.

### Étape 13. Se méfier d'un premier résultat parfait

**La question à se poser :** mon premier résultat de concordance prouve-t-il que le pipeline fonctionne ?

L'outil de détection des résistances ne trouve, sur l'isolat test, aucun gène acquis ni mutation : il prédit une sensibilité à tout. L'antibiogramme indique également « sensible » pour les quatre antibiotiques retenus. **Quatre accords sur quatre.**

Ce résultat ne prouve pourtant presque rien, et c'est le même raisonnement que celui appliqué à l'article modèle en phase 1. Un pipeline incapable de détecter quoi que ce soit, par exemple à cause d'un chemin de base de données erroné, obtiendrait exactement le même score sur un isolat sensible. **Un test n'a de valeur que s'il pouvait échouer.**

Conséquence immédiate sur l'ordre de travail : il faut traiter en priorité les isolats **résistants**, et de préférence ceux des groupes les plus petits, qui sont les plus contraignants. Les métadonnées d'antibiogramme permettent de choisir ce lot avant tout téléchargement.

**Un point de méthode préalable : la nomenclature.** Les deux sources ne nomment pas les molécules de la même façon. L'outil de prédiction peut employer un nom générique là où l'antibiogramme nomme une molécule précise. Avant toute comparaison, on établit une table de correspondance explicite, molécule par molécule, et on vérifie qu'il s'agit bien de la **molécule exacte testée** (règle 3 de la phase 1).

**À retenir.** Un contrôle négatif (un isolat sensible) vérifie que le pipeline ne produit pas de faux positifs. Il ne dit rien de sa capacité à détecter. Les deux contrôles sont nécessaires, et c'est le second qui coûte le plus cher à obtenir.

### Bilan de la phase 4

| Piège | Réflexe à adopter |
| --- | --- |
| Faire confiance à l'étiquette des données | Mesurer la qualité réelle, et le taux d'erreur |
| Confondre « non mentionné » et « absent » | Vérifier à la source |
| Comparer deux situations qui diffèrent sur deux variables | N'en changer qu'une, ou nommer la variable confondue |
| Faire confiance à un pipe | `pipefail`, et vérifier que la première commande produit quelque chose |
| Distinguer des fichiers par leur position | Les distinguer par leur nom |
| Lire la taille compressée d'une image comme sa taille sur disque | Mesurer après décompression (`docker system df`, `df -h`) |
| Juger le pipeline sur un seul isolat test | Situer l'isolat dans la distribution des données |
| Mettre un seuil dans le script d'un process long | Mesurer dans le process, décider dans le workflow |
| Ignorer un avertissement | Lire les `WARN` avant le message d'erreur |
| Croire le titre « génome complet » | Compter les séquences de la référence |
| Garder un réglage qu'on ne sait pas justifier | Le justifier par une mesure sur une souche de référence |
| Tester une règle seulement sur des cas qui passent | Provoquer le cas d'exclusion |
| Conclure qu'un assemblage est mauvais parce qu'un outil le dit | Passer un témoin positif dans le même outil |
| Abaisser un seuil pour que les données passent | Requalifier le critère et documenter ce que l'on perd |
| Reprendre un seuil établi sur une autre espèce sans le dire | Chercher la marge réelle entre son espèce et ses voisines |
| Chercher une cause nouvelle à chaque anomalie | Vérifier d'abord si une cause déjà identifiée l'explique |
| Se réjouir d'une concordance de 100 % | Vérifier que le test pouvait échouer |
| Comparer deux sources sans vérifier leurs nomenclatures | Établir une table de correspondance molécule par molécule |

**Le livrable de la phase 4 : un tableau, une ligne par isolat.** Les quatre tableaux produits par les étapes de contrôle sont fusionnés en un seul, où chaque isolat figure avec son statut final et la raison chiffrée de ce statut. Un isolat écarté n'y disparaît pas : il garde sa ligne, ses mesures disponibles, et `NA` pour les étapes qu'il n'a pas atteintes. C'est la traduction concrète du principe posé en phase 3 : le pipeline signale, l'humain décide, et personne ne disparaît en silence.

**Questions transmises à la suite de la phase 4.**

- Passage à l'échelle par lots, en commençant par les isolats résistants, dans la limite de l'espace disque.
- Nature d'un élément circulaire de 57 kb trouvé sur l'isolat test, sans correspondance dans la base de plasmides : plasmide, ou morceau du chromosome ?
- Construction du tableau 2 x 2 par antibiotique, et interprétation des discordances selon la grille de la phase 1.

---

## Glossaire


| Notion | Définition |
| --- | --- |
| Antibiogramme (AST) | Test qui mesure la sensibilité d'un isolat à des antibiotiques. Résultat : une CMI et/ou une classification sensible (S), intermédiaire (I) ou résistant (R). |
| CMI | Concentration minimale inhibitrice : plus faible concentration d'antibiotique qui empêche la croissance visible de la bactérie. |
| Seuil (*breakpoint*) | Valeur de CMI qui sépare « sensible » et « résistant ». Fixé par un référentiel, il peut varier de l'un à l'autre. |
| CLSI / EUCAST | Les deux grands référentiels d'interprétation des antibiogrammes, américain (CLSI) et européen (EUCAST). |
| Inoculum | Quantité de bactéries déposée pour le test. |
| Déterminant de résistance | Tout élément génétique conférant une résistance : gène acquis, mutation chromosomique, élément porté par un plasmide. |
| Gène acquis | Gène de résistance obtenu par transfert horizontal (*mecA*, *tetM*, *ermC*…). |
| Mutation chromosomique | Modification d'un gène déjà présent qui altère la cible de l'antibiotique (*gyrA*, *rpoB*…). |
| Éléments génétiques mobiles | Plasmides, transposons, séquences d'insertion, phages : supports du transfert horizontal. |
| *mecA* / SCC*mec* | Gène de résistance à la méthicilline et à la plupart des bêta-lactamines, porté par la cassette SCC*mec*. |
| SARM / SASM | *S. aureus* résistant / sensible à la méthicilline. La céfoxitine sert de molécule de dépistage. |
| Résistance hétérogène | Seule une fraction des cellules exprime fortement la résistance ; un test mal calibré peut la manquer. |
| MLST / ST | Typage par 7 gènes de ménage ; la combinaison des allèles définit un *Sequence Type*. |
| Clone | Isolats aux génomes quasi identiques, issus d'un ancêtre commun récent. |
| SNP | Différence d'une seule base entre deux génomes. |
| WGS | *Whole Genome Sequencing*, séquençage du génome entier. |
| Illumina / Nanopore | Lectures courtes et très exactes (Illumina) ; lectures longues, plus faciles à assembler, au taux d'erreur historiquement plus élevé (Oxford Nanopore). |
| SRA / ENA / GEO | Archives de lectures brutes américaine (SRA) et européenne (ENA) ; GEO héberge surtout des données d'expression. |
| BioProject | Identifiant qui regroupe toutes les données d'une étude. |
| Concordance | Proportion de cas où la prédiction génomique et l'antibiogramme concordent, calculée antibiotique par antibiotique. |
| FAST5 / POD5 / FASTQ / FASTA | Signal Nanopore brut (FAST5, POD5) ; lectures avec qualités (FASTQ) ; séquences seules (FASTA). |
| Basecalling | Traduction du signal électrique Nanopore en bases. |
| R10.4.1 / V14 | Version récente du pore Nanopore / chimie du kit associé. |
| Profondeur de séquençage | Nombre moyen de lectures couvrant chaque base du génome (bases séquencées ÷ taille du génome). |
| Effet de lot (*batch effect*) | Différence due aux conditions de production des données (laboratoire, protocole) et non à la biologie. |
| Vérité terrain | Résultat connu à l'avance (par exemple le génome publié d'une souche de référence), qui sert à évaluer une méthode. |
| Empreinte (*hash*) | Identifiant calculé par Nextflow pour chaque tâche (script, entrées, conteneur) ; s'il n'a pas changé, `-resume` reprend la tâche du cache. |
| Qualité (Q) | Score de confiance d'une base : erreur = 10^(−Q/10). Q10 = 10 % d'erreur, Q20 = 1 %. |
| N50 | Longueur telle que la moitié des bases se trouve dans des lectures (ou contigs) au moins aussi longues. |
| Contig | Séquence continue produite par l'assemblage. Un chromosome bien assemblé forme un seul contig, circulaire. |
| Indel | Insertion ou délétion d'une ou plusieurs bases ; dans un gène, elle peut décaler le cadre de lecture. |
| Polissage | Correction des erreurs d'un assemblage en réalignant les lectures dessus (ici avec Medaka). |
| Appels de bases préliminaires | Basecalling fait pendant le séquençage, souvent avec un modèle rapide ; moins exact qu'un basecalling refait ensuite. |
| Variable confondue | Facteur qui change en même temps que celui qu'on étudie, et empêche d'attribuer un effet à l'un ou à l'autre. |
| Témoin positif | Échantillon dont on connaît le résultat attendu, passé dans la même procédure pour vérifier que l'instrument fonctionne. |
| ANI | *Average Nucleotide Identity* : identité nucléotidique moyenne entre deux génomes ; au-dessus de 95 %, ils appartiennent à la même espèce. |
| Complétude / contamination | Proportion des gènes marqueurs attendus qui sont présents / présents en double, estimée par un outil comme CheckM2. |
| Cadre de lecture | Découpage de la séquence en triplets ; une insertion ou délétion non multiple de trois le décale et tronque la protéine. |
| Contrôle négatif | Cas où la réponse attendue est « rien » ; il détecte les faux positifs, mais pas l'incapacité à détecter. |

---

## Références

**Article modèle**

- Kannekens-Jager M.M., Duim B., van der Graaf-van Bloois L., Zomer A.L., Broekhuizen-Stins M.J., Boswinkel M., Wagenaar J.A., Broens E.M. (2024). Methicillin-resistant *Staphylococcus aureus* outbreak in a Dutch equine referral clinic. *Journal of Medical Microbiology*, 73(8):001873. [doi:10.1099/jmm.0.001873](https://doi.org/10.1099/jmm.0.001873). Données : ENA, PRJEB75271.

**Jeu de données retenu**

- Dabernig-Heinz J., Galeone V., Sedaghatjoo S., Steinmetz I., Kohler C., Hölzer M., Wagner G.E. (2025). A whole-genome sequencing dataset of nanopore raw signals for bacterial genotyping and methylation analysis. *Scientific Data*. [Lien vers l'article](https://www.nature.com/articles/s41597-025-06319-4). Données : BioProject PRJNA1091452 ; antibiogrammes et métadonnées sur Zenodo.

**Benchmarks utilisés pour choisir les outils (phase 3)**

- Nagy D., Pennetta V., Rodger G., …, Stoesser N., Lipworth S. (2026). Nanopore long-read-only genome assembly of clinical Enterobacterales isolates is complete and accurate. *Microbial Genomics*, 12(2):001631. [doi:10.1099/mgen.0.001631](https://doi.org/10.1099/mgen.0.001631) (prépublication : [bioRxiv](https://doi.org/10.1101/2025.09.15.676237))
- Ring N., Low A.S., Evans R., Keith M., Paterson G.K., Gally D., Nuttall T., Clements D.N., Fitzgerald J.R. (2026). Benchmarking nanopore-based strategies for antimicrobial resistance prediction. *Microbial Genomics*, 12(11):001885. [Article (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13730460)
- Horinouchi S., Weisblum B. (1982). Nucleotide sequence and functional map of pE194. *Journal of Bacteriology*, 150(2):804–814. [doi:10.1128/jb.150.2.804-814.1982](https://doi.org/10.1128/jb.150.2.804-814.1982)
- Khan S.A., Novick R.P. (1983). Complete nucleotide sequence of pT181, a tetracycline-resistance plasmid from *Staphylococcus aureus*. *Plasmid*. [doi:10.1016/0147-619X(83)90039-2](https://doi.org/10.1016/0147-619X(83)90039-2)

- Lyon B.R., Skurray R. (1987). Antimicrobial resistance of *Staphylococcus aureus*: genetic basis. *Microbiological Reviews*, 51(1):88–134 (tableau 1, p. 91).

**Souche de référence utilisée pour la validation (phase 4)**

- Balachandran M., Riley M.C., Bemis D.A., Kania S.A. (2017). Complete genome sequence of *Staphylococcus aureus* strain Wood 46. *Genome Announcements*, 5(13):e00087-17. [doi:10.1128/genomeA.00087-17](https://doi.org/10.1128/genomeA.00087-17). Données : MTFQ00000000.

**Articles consultés et écartés**

- Boost M.V., Wong A., Ho J., O'Donoghue M.M. (2013). Isolation of methicillin-resistant *Staphylococcus aureus* (MRSA) from retail meats in Hong Kong. *Foodborne Pathogens and Disease*, 10(8):705–710. [doi:10.1089/fpd.2012.1415](https://doi.org/10.1089/fpd.2012.1415)
- Jia et al. (2020). Antibiotic resistance patterns of *Staphylococcus aureus* isolates from retail foods in mainland China: a meta-analysis. *Foodborne Pathogens and Disease*. [doi:10.1089/fpd.2019.2686](https://doi.org/10.1089/fpd.2019.2686)
- Molecular epidemiological analysis of *Staphylococcus aureus* from hospital and food in Huai'an, Jiangsu, China, based on whole genome sequencing. Données : NCBI, BioProject PRJNA1233917.

**Ressources**

- [PubMLST](https://pubmlst.org/) : base de référence du typage MLST.
- [Flye, FAQ](https://github.com/mikolmogorov/Flye/blob/flye/docs/FAQ.md) : recommandations de profondeur pour l'assemblage ; [Flye, usage](https://github.com/mikolmogorov/Flye/blob/flye/docs/USAGE.md) : modes de lecture définis par taux d'erreur.
- [Plassembler](https://github.com/gbouras13/plassembler) et [Medaka](https://github.com/nanoporetech/medaka) : récupération des plasmides et polissage (phase 4).
- [NCBI, Genome Size Check](https://ncbi.nlm.nih.gov/assembly/help/genome-size-check) : fourchettes de taille de génome attendues par espèce.
- [CARD](https://card.mcmaster.ca) : base de données des déterminants de résistance.
- Documentation des outils retenus : [Hybracter](https://hybracter.readthedocs.io/en/latest/), [nf-core/fetchngs](https://nf-co.re/fetchngs/latest/docs/usage/), [FastANI](https://github.com/ParBLiSS/FastANI), [MUMmer4](https://github.com/mummer4/mummer), [ResFinder](https://github.com/genomicepidemiology/resfinder), [AMRFinderPlus](https://github.com/ncbi/amr/wiki/Running-AMRFinderPlus).
- [European Nucleotide Archive (ENA)](https://www.ebi.ac.uk/ena) et [Sequence Read Archive (SRA)](https://www.ncbi.nlm.nih.gov/sra) : archives des lectures brutes.
- [Documentation GitHub Codespaces : facturation et quota gratuit](https://docs.github.com/en/billing/concepts/product-billing/github-codespaces)

---

## Auteure

Aïnata Zida, bio-informaticienne (Master Bioinformatique-Biostatistique, Nantes Université).

Ce tutoriel est un travail en cours. Les remarques et corrections sont bienvenues via les *issues* du dépôt.
