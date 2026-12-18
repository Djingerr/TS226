# TS226 - TP de codage canal (codes convolutifs, Viterbi)

| Fichier | Rôle |
|---|---|
| `cc_encode.m` | Encodeur convolutif, treillis fermé (codes récursifs acceptés) |
| `viterbi_decode.m` | Décodeur de Viterbi à décisions souples, treillis fermé |
| `main.m` | Simulation Monte-Carlo d'un code (paramètres en tête), sauve `res_<code>_K<K>.mat` |
| `plot_results.m` | Charge tous les `res_*.mat`, trace `figures/*.pdf` et affiche les tableaux |

Pour chaque code à simuler, modifier `nom`, `trellis`, `K` (et `g_crc` pour la partie 3.2)
en tête de `main.m` puis le lancer. Cas du sujet :

| Partie | nom | trellis | K | g_crc |
|---|---|---|---|---|
| 2.4 | `(2,3)` `(5,7)` `(13,15)` `(133,171)` | `poly2trellis(2,[2 3])`, `(3,[5 7])`, `(4,[13 15])`, `(7,[133 171])` | 1024 | `[]` |
| 2.5 | `(1,5/7)` `(1,15/13)` | `poly2trellis(3,[7 5],7)`, `(4,[13 15],13)` | 1024 | `[]` |
| 3.1 | les 4 codes de 2.4 | idem | 64 | `[]` |
| 3.2 | `(13,17)` | `poly2trellis(4,[13 17])` | 64 | `[]` |
| 3.2 | `CRC+(13,17)` | `poly2trellis(4,[13 17])` | 64 | `[1 1 1 1 1]` |

Puis lancer `plot_results`.
