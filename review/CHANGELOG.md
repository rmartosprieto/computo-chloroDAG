# Modifications du 21 décembre 2026

Point de départ : le manuscrit tel qu'il se trouvait dans l'arbre de travail le
**27 novembre 2026**, c'est-à-dire la réécriture de l'imputation, des étapes
d'inférence causale et de la section robustesse, qui n'avait pas été commitée.
Cette version de référence est livrée ici sous le nom
`review/baseline-2026-11-27.qmd`, de sorte que chaque modification ci-dessous
peut être vérifiée par

    diff review/baseline-2026-11-27.qmd submission-chloroDAG.qmd

`submission-chloroDAG-review.pdf` montre la même chose, rendue, avec les
passages nouveaux ou modifiés **en rouge**.

Rien du travail du 27 novembre n'a été retiré. Les modifications sont soit des
corrections de ce travail, soit des ajouts ailleurs.

---

## 1. Corrections dans le texte du 27 novembre

| Quoi | Où |
|---|---|
| « the the proportion » | algorithme d'imputation, test de convergence |
| La liste d'arêtes de chaque itération n'était jamais définie ; le critère d'arrêt compare maintenant $E^{(t)}$ et $E_{\text{prev}}$ | algorithme d'imputation |
| « Section [@sec-Robustness_EF] » s'affichait « Section Section 4.4.2.1 » (Quarto insère déjà le mot) | note de bas de page de la section 4.2.2 |
| « relations that has been submitted » | note de bas de page du tableau 3 |
| Point final manquant après le réfutateur placebo | section 4.4.2.1, point c) |
| Le tableau 3 débordait de la marge droite ; en-têtes raccourcis et détail « médiane / maximum » déplacé dans la légende | tableau 3 |

## 2. Un chiffre faux

Le manuscrit annonçait que l'élagage fait passer la couverture moyenne **de 0,65
à 0,42**. Les résultats commités donnent **0,45**. Le 0,42 est antérieur à la
correction de la chronologie NOTEARS/*ndhD* (3 arêtes → 4) et avait survécu dans
le texte. Corrigé dans `submission-chloroDAG.qmd` et dans
`comparisons/ablation/SYNTHESE.md`.

Les autres chiffres de l'ablation ont été vérifiés contre les CSV et sont exacts :
accord préservé ou amélioré dans 11 cas sur 12, BIC meilleur pour l'étape 1 dans
8 cas sur 12.

## 3. Le résumé ne contredit plus les résultats

`_quarto.yml` et `README.md` portaient encore l'affirmation initiale selon
laquelle les modèles causaux *« consistently outperform reference chronologies in
terms of both reliability and model fit »*. Depuis la correction du scoring,
c'est faux pour *ndhB*. Les deux fichiers reprennent maintenant la formulation
déjà employée dans le corps du texte : meilleur ajustement pour *ndhD*, la
référence restant compétitive pour *ndhB*.

**Le résumé actuellement affiché sur OpenReview est encore l'ancien.**

## 4. Nouveau : réponses au second rapporteur (HRqB)

- **Section 5.3, « Tolerance on the estimated effects »** — nouvelle annexe, avec
  le tableau 5. Elle remplace le critère de positivité par un seuil τ calibré sur
  l'effet placebo absolu maximal de chaque gène (0,0048 pour *ndhB*, 0,0020 pour
  *ndhD*). À ce seuil, 10 des 12 chronologies sont inchangées ; la seule
  modification est le retrait de `ndhB_97016 → ndhB_96439` de la chronologie
  NOTEARS de *ndhB* (effet estimé 0,0012), dans les deux variantes du gène.
  Calculée par `comparisons/ablation/run_tolerance.py`.
  À τ = 0, le script reproduit exactement les douze chronologies, ce qui vaut
  aussi comme contrôle de la réimplémentation de l'étape 2.
- **Fin de la section 5, « Towards experimental validation »** — nouveau
  paragraphe répondant à la question du rapporteur sur la validation biologique :
  les mutants des facteurs d'édition spécifiques d'un site comme approximations
  d'un do(A = 0), et les données résolues dans le temps pour tester la lecture
  temporelle du DAG. Aucune référence n'est encore citée pour les protéines PPR :
  **il faut en ajouter une avant la soumission.**
- **Fin de la section 4.4.1** — une phrase précisant que l'accord avec la
  chronologie de référence est une comparaison statistique et n'établit pas la
  validité biologique.
- **Section 4.2.2, étape 4** — renvoi vers la nouvelle section 5.3.

## 5. Nouveau : réponse au premier rapporteur (266o) sur les barres d'erreur

La **figure 12** ne montre plus des diagrammes en barres d'une valeur unique,
mais des **violons de distributions bootstrap** : les lectures sont
rééchantillonnées avec remise (500 rééchantillonnages), structures et jeu de
données imputé restant fixés, et chaque modèle est rescoré sur chaque
rééchantillon. Calcul par `comparisons/ablation/run_bootstrap_scores.py` ; les
BIC sur l'échantillon complet reproduisent exactement `Tables_Scoring/*`.

Ce qui est tracé est la **différence appariée** entre chaque modèle et la
référence sur le même rééchantillon, et non les deux distributions de scores.
C'est un choix délibéré : les distributions de scores bruts sont environ 2,5 fois
plus larges que celles de leurs différences et se recouvrent largement, de sorte
que les montrer séparément suggérerait que les modèles sont indiscernables. Sur
la différence appariée, les conclusions sont sans ambiguïté : pour *ndhD* chaque
modèle causal bat la référence sur les 500 rééchantillonnages, et pour *ndhB*
chacun d'eux perd sur les 500.

La **remarque 4.6** en énonce la limite : cela quantifie la seule variabilité
d'échantillonnage, et ne propage pas l'incertitude de la découverte causale ni
celle de l'imputation.

## 6. Typographie

Le gras n'est plus employé qu'en tête de paragraphe ou d'élément de liste. À
l'intérieur des phrases, il a été remplacé par de l'italique pour les termes
définis, les étapes du pipeline et les noms de gènes (`***ndhB***` → `*ndhB*`),
et par du texte normal pour les noms d'algorithmes et les simples insistances.
30 occurrences.

## 7. Dépôt

- `review/` — les deux rapports au format Markdown, la réponse aux deux
  rapporteurs, ce changelog, et la version de référence du 27 novembre.
- `comparisons/ablation/` — deux nouveaux scripts (`run_bootstrap_scores.py`,
  `run_tolerance.py`), bibliothèque standard uniquement, et aucun des deux ne
  relance la découverte causale. Documentés dans `README.md` ;
  `README_reprod.txt` mis à jour.
- `.gitignore` — ajout de `__pycache__/`.

---

## Points que je n'ai pas pu trancher

1. **Pourquoi le tableau 3 ne couvre qu'une partie des relations** (65/96 pour
   *ndhB*, 18/34 pour *ndhD*). En vérifiant les résultats stockés, le motif est
   exact sur les 239 relations de l'étude : les résultats de réfutation sont
   présents pour toutes les relations qui **ont un médiateur**, et absents pour
   toutes celles qui n'en ont pas, sans exception. La raison est dans le code, pas
   dans les CSV — peux-tu confirmer avant qu'on mette une phrase là-dessus dans le
   manuscrit ?

2. **Les tests de falsification n'utilisent que 20 permutations**
   (`Tables_Falsification/*.csv`, colonne « No. perm. in MEC »), ce qui limite
   leur résolution à 5 %. Les résultats rapportés ne sont pas près de cette
   limite, donc les conclusions semblent sûres, mais un rapporteur peut le
   remarquer. Cela vaudrait la peine de relancer avec davantage de permutations si
   ce n'est pas coûteux.

3. **Deux copies des résultats de l'ablation.** Le manuscrit lit le tableau
   d'ablation dans `Ablation/` et les nouveaux tableaux dans
   `comparisons/ablation/results/`, qui contiennent les mêmes fichiers. Il faudrait
   supprimer l'une des deux.

4. **`bootstrap_scores.csv` pèse 416 Ko** (7500 lignes, B = 500). Descendre à
   B = 200 le diviserait par 2,5 sans rien changer aux conclusions ; à toi de voir.

5. **Le PDF rouge contient 53 citations non résolues** (`[@clef]` affiché tel
   quel). C'est un défaut connu de `tools/make_review_versions.py`, qui entoure le
   texte modifié de balises de couleur ; le paquet de septembre avait le même (42).
   Le PDF normal n'est pas touché.
