# Released results of the fixed split (2026-12-23)

Files behind the tables of the paper. All tables are tab-separated. Nothing here was trained again: the score files were written from the existing prediction files of the server, and the candidate files were written by running the pocket step of `tools/f1_pocket_fixed_split.py` and `tools/f1_pocket_external.py` as they are (`tools/r12_release_candidates.py`).

| File | Content |
|---|---|
| `scores_test_kinases.tsv.gz` | Score of every scored residue of the 7 test kinases (2,829 residues, 133 positive) for ESM2+MLP, ESM2+MCNN, ESM2+S+MCNN, ESM2+G+MCNN, ESM2+Q+MCNN, DeepCoF-MCNN (= ESM2+S+G+Q+MCNN) and LBS-pLM trained on the split, seeds 2026 to 2030. Columns: model, seed, uniprot, position, label, score. |
| `scores_external_kinases.tsv.gz` | The same for the 6 external kinases (2,069 scored residues, 83 positive; UniProt positions) and the models ESM2+Q+MCNN, DeepCoF-MCNN and LBS-pLM trained on the split. |
| `candidates_test_kinases.tsv`, `candidates_external_kinases.tsv` | Every candidate pocket returned by the pocket step (mean-shift, sigma 4 A, tau 0.3, at most 10 candidates) for DeepCoF-MCNN, the other ESM2 models and the probe-only controls. Columns: method, seed, uniprot, rank, rank_raw, n_res, residues (positions), score, jaccard, matched_ref. Rows with rank `ATP` give the ATP core pocket of the kinase. `matched_ref` is the reference pocket that the candidate matches at Jaccard 0.25 or more; it is empty when there is none. |
| `candidates_test_p2rank_retrained.tsv`, `candidates_external_p2rank_retrained.tsv` | The same for P2Rank trained again on the split. |
| `hits_test_kinases*.tsv`, `hits_external_kinases*.tsv` | Per-kinase hit tables (hit1, hit3, hit5, hit10: reference pockets of strata T1 to T3 found among the first k candidates) for each method and seed. The files with `_more` hold the additional ESM2 models. `P2Rank (published)` is the P2Rank model as released by its authors; its candidates are not in the candidate files. |
| `requirements_esm_env.txt`, `requirements_boltz_venv.txt` | `pip freeze` of the environment that trained and scored the models (torch 2.5.1+cu121, transformers 4.48.1, numpy 2.3.4, scikit-learn 1.7.2) and of the Boltz-2 environment (boltz 2.2.1, numpy 1.26.4, torch 2.5.1+cu121). |

Checks made when the files were written: the counts of residues and of positives above, and the micro AUPR 0.2552 and AUROC 0.8181 of DeepCoF-MCNN on the test kinases (mean over the five seeds) are recomputed from `scores_test_kinases.tsv` by `tools/r12_release_scores.py` and must agree to 6e-5. For the six external kinases the number of reference pockets found in the first k candidates equals the hit tables for every method, seed and k. For the seven test kinases it is equal or larger, because `matched_ref` also names reference pockets outside the strata T1 to T3, which the hit tables do not count.

Not released: the scores of the validation kinases and of the control and ablation arms of the supplement, the stored Boltz-2 features, and the PDB structure files (public, can be downloaded again).
