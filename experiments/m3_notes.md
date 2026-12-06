# M3 pilot notes (Boltz-2 on the server, 2026-11-24)

Setup: venv C:/Users/b1607/boltz_venv (python 3.11.7, torch 2.5.1+cu121, boltz 2.2.1, numpy 1.26.4), weights in C:/jupyter/Luck/ATPbinding-botlz/boltz2_weights
(boltz2_conf.ckpt 2286561469 bytes and mols.tar 1855662080 bytes downloaded with curl from huggingface.co/boltz-community/boltz-2, sizes equal to the Hugging Face tree;
boltz2_aff.ckpt is an EMPTY placeholder file so that the command line does not download the 2 GB affinity checkpoint; the CLI extracted mols/ by itself).
GPU: RTX 4060 Ti 16 GB, 194 MiB in use before the runs. Flags: --accelerator gpu --devices 1 --no_kernels --output_format mmcif --override; msa: empty (single sequence).
Script: tools/m3_pilot.py (on the server in boltz_e0/tools/); outputs in boltz_e0/experiments/m3/.

## Step S0: shapes (apo run of CDK2, P24941, 298 residues) - verified
embeddings_P24941_apo.npz: s (1, 298, 384) float32, z (1, 298, 298, 128) float32, all finite -> c_s = 384 and c_z = 128 are now verified for Boltz-2 (they were UNVERIFIED before);
the number of tokens equals the number of residues (298) for this standard-residue protein. pLDDT mean 0.911, complex pTM 0.943.

## Step S1: time and GPU memory (CDK2, 298 residues, msa: empty)
| condition | diffusion samples | wall seconds | peak GPU MiB (baseline 194) | return code |
|---|---|---|---|---|
| apo (protein only, --write_embeddings) | 1 | 115.0 | 3766 | 0 |
| protein + ADP + indole (illustrative fragment), 10 samples | 10 | 164.0 | 4710 | 0 |
The wall time includes starting boltz, loading the model and (for the first run) extracting mols; the split between start-up and sampling is NOT measured yet.
The frag run wrote 10 mmCIF files and one confidence JSON per sample (iptm 0.92 and 0.89 for the first two samples, protein_iptm 0.0, ligand_iptm = iptm).
Not measured: proteins longer than 298 residues, a real (deep) MSA, the chosen fragments. A call with deeper MSA costs more.
Rough arithmetic (not a measurement): 234 x M calls at about 164 s each would be about 10.6 hours per unit of M for a protein of 298 residues; longer proteins take longer.

Side note: the pilot script raised UnicodeDecodeError in two reader threads (Windows console output not UTF-8) so the first two run logs are almost empty; the runs themselves returned 0.
The script was patched on the server (encoding utf-8, errors replace) before the next proteins.

## Update 2026-11-24 (later): SRC and P07333 finished, A9VBW0 still running
All runs msa: empty, --no_kernels, RTX 4060 Ti 16 GB (194 MiB in use before). Peak GPU is nvidia-smi sampled every second (reserved memory, not necessarily the minimum needed).
| protein | residues | apo, 1 sample: seconds / peak MiB | ADP + indole, 10 samples: seconds / peak MiB | return codes |
|---|---|---|---|---|
| P24941 (CDK2) | 298 | 115.0 / 3766 | 164.0 / 4710 | 0, 0 |
| P12931 (SRC) | 536 | 153.6 / 5766 | 400.0 / 9248 | 0, 0 |
| P07333 | 972 | 433.6 / 12874 | 1318.4 / 16018 | 0, 0 |
| A9VBW0 | 1911 | running since 11:35 server time | not started | pending |
The 10-sample call at 972 residues used 16018 of 16380 MiB: a longer protein is likely to run out of GPU memory in that condition (not yet shown).

Extrapolation (NOT measured; piecewise power law through the three points, last slope extended above 972 residues; msa: empty; the condition without ADP was not measured and is taken as equal):
- 10-sample ADP + fragment call, one fragment: about 13.5 h for the 94 proteins of at most 1000 residues (mean 519 s per protein); about 37 h more for the 23 proteins above 1000 (N = 1911: about 5100 s).
- apo pass (1 sample): about 5.3 h for the 94 short proteins; about 8.9 h more for the 23 long ones.
- If both conditions (with and without ADP) cost the same, one fragment costs about 27 h for the 94 short proteins; M = 5 would be about 135 h (about 5.6 days) of GPU time, before any deeper MSA.
Consequences to decide (user): fewer diffusion samples than 10, fewer fragments M, a cap on length with the missing-3D flag m = 1 for long proteins, or cropping the sequence given to Boltz-2 to the kinase domain (the full-length input was chosen on 2026-11-24 for the ESM-2 side and is not forced on Boltz-2).

## Kinase-domain crop (checked 2026-11-24; no crop applied yet)
Source: UniProt feature "DOMAIN ... Protein kinase" for the 117 accessions (public REST lookup of accessions only; raw reply dataset_v2/uniprot_domains_raw_2026-11-24.tsv, ranges dataset_v2/kinase_domain_ranges_2026-11-24.tsv).
116 of 117 proteins have a kinase-domain annotation (A9UJZ9 is the empty UniProt entry: none). The span (first to last kinase-domain annotation, so two-domain proteins such as the JAK type include the linker): median 272 residues, minimum 203, maximum 639; sum 34435 of 90181 residues (38%).
Positives inside the span: 2311 of 2589 (89.3%); 49 proteins have positives outside it (largest: PRKG1 30 of 30 outside, RNASEL 18 of 18, BUD32 38 of 42, NTRK1 13 of 37, MAPK1 12 of 109, PRKACA 10 of 130, AKT1 10 of 33, MAPK14 8 of 119).
Padding the span by 0, 30, 50, 100 residues on each side keeps 89.3, 95.0, 95.8, 97.5% of the positives; median crop 272, 328, 358, 408 residues; extrapolated GPU hours for one 10-sample ADP + fragment condition over the 116 proteins: 5.4, 6.9, 7.7, 9.4 (extrapolation from the three measured lengths, not measured; the full-length equivalent is about 50 hours and partly may not fit in memory).

## Decision (user, 2026-11-24): full-length sequence for Boltz-2 too; no kinase-domain crop
Proteins that do not fit the 16 GB GPU get the per-protein flag 'Boltz features missing'. Length limit not fixed (proposal: 1000 residues, 23 proteins above it, pending the A9VBW0 1911-residue result). M, the number of diffusion samples and the MSA choice stay open; at full length M = 5 with 10 samples is about 135 GPU hours (extrapolated).

## A9VBW0 (1911 residues): stopped by the assistant (2026-11-24, 20:12 server time)
The apo run (1 sample, msa: empty, --write_embeddings) had been running since 19:35 (about 37 minutes) with the GPU at 16031 of 16380 MiB and 100% utilization and had not finished
(the extrapolation said about 23 minutes). The pilot process and its boltz.exe child were stopped with taskkill to free the GPU for the sample-count test; the condition with ADP and fragment was never started.
Reading: beyond 972 residues the cost grows faster than the power law fitted on the three shorter proteins (pair-representation attention grows roughly with the cube of the length), the memory is at its limit,
and the extrapolated hours for proteins above 1000 residues (37 h for one fragment condition) are therefore probably too low. Full-length Boltz-2 for those 23 proteins is not realistic on this 16 GB GPU; they get the per-protein flag 'Boltz features missing'.

## M3b: time of one call against the number of diffusion samples (2026-11-24; SRC P12931, 536 residues, protein + ADP + indole, msa: empty, --no_kernels, GPU free)
Tool: tools/m3_samples.py (server boltz_e0/tools/), run order randomized (seed 2026): 5, 10, 3, 1. All return codes 0; the number of cif files equals the number of samples.
| diffusion samples | run order | seconds | peak GPU MiB (baseline about 190) |
|---|---|---|---|
| 1 | 4 | 163.7 | 6163 |
| 3 | 3 | 214.5 | 6483 |
| 5 | 1 | 267.6 | 7203 |
| 10 | 2 | 400.3 | 9243 |
Least squares line through the four points: seconds = 136.4 + 26.35 x samples (every point within 1 second of the line). The 10-sample call repeated the earlier measurement (400.0 s, 9248 MiB) to within 0.3 s, so the timing is reproducible on this machine.
Reading: for a protein of 536 residues about 136 s per call are fixed (process start, loading the model, the trunk with recycling) and each extra sample costs about 26 s and about 0.34 GB. Going from 10 to 3 samples saves 46% of the time (400 to 215 s), to 1 sample 59% (164 s). The fixed part is not split yet between start-up and trunk; whether several inputs in one boltz process (a folder of YAML files) share the start-up is NOT tested.
Not measured: other lengths for the sample dependence (the fixed and the per-sample part both grow with length), the condition without ADP, a real MSA, whether fewer samples change the contact frequencies.

## Decision (user, 2026-11-24): 3 diffusion samples per call
Chosen after M3b (3 samples 214.5 s against 400.3 s for 10 on SRC). With 3 samples each per-residue contact frequency f(i, m, c) takes only the values 0, 1/3, 2/3, 1; its effect on the contact features has not been checked.
Extrapolated cost with 3 samples (NOT measured; ratio 214.5 / 400.3 = 0.54 taken from SRC and applied to every length, the condition without ADP taken as equal to the one with ADP, msa: empty, 94 proteins of at most 1000 residues): about 14.5 GPU hours per fragment, so M = 1, 2, 3, 5, 10 is about 14.5, 29, 43, 72, 145 hours. M and the MSA choice remain open.

## M3c: one boltz process over a folder of 4 YAML files (2026-11-24; SRC, 536 residues, ADP + 4 illustrative small fragments, 3 samples, msa: empty, GPU free)
Tool: tools/m3_batch.py (server boltz_e0/tools/). The fragments (indole, pyridine, phenol, quinoline) are NOT chosen fragments; timing only.
Result: 4 inputs in one process: 655.6 s in total, peak GPU 7931 MiB, return code 0, 12 cif files (4 x 3). Times at which each input's output appeared (server clock, UTC): 12:40:53, 12:43:18, 12:45:43, 12:48:11, i.e. 145, 145 and 148 s between inputs.
Reading: the first input took about 213 s (the same as a single call, 214.5 s in M3b); each further input about 146 s. So about 68 s per call is shared start-up (process start and model loading) and about 68 s per input is not shared (preprocessing, trunk with recycling). The earlier 136 s fixed part therefore splits roughly in half.
Per input in a batch of 4: 163.9 s (24% below 214.5); for a long batch the limit is about 146 s (32% below).
Extrapolation (NOT measured): applying 146 / 214.5 = 0.68 to the 14.5 GPU hours per fragment of the 3-sample estimate gives about 9.9 hours per fragment for the 94 proteins of at most 1000 residues, so M = 1, 2, 3, 5, 10 is about 9.9, 20, 30, 49, 99 hours (4.1 days for M = 10). The saving is probably smaller for long proteins (the shared start-up is a smaller share of their time); the condition without ADP, the real MSA and the apo pass are not included.

## Decision 2026-11-24: no length limit
User: run all 117 proteins ("probably all can run"); this is an assumption, not measured beyond 1911 residues. The 1000-residue proposal is dropped. Plan: run from short to long, record per-call outcome and cause, flag 'Boltz features missing' afterwards for failed proteins. Calls: 117 x M x 2 = 234 x M (M = 3: 702). Rough lower bound for the 23 long proteins at M = 3: about 120 GPU h (37 h x 0.54 x 2 conditions x 3 fragments, not batched; earlier note says 37 h is probably too low); the longest (TWITCHIN 7158 residues, z alone about 13 GB fp16) may run out of memory on the 16 GB GPU. Not measured.

## Runner test 2026-11-24 (tools/q_run.py on the server, protein P24941 CDK2, 298 residues, the shortest of the 117)
6 inputs (F1, F2, F3 x c0, c1), msa: empty, 3 samples, seed 2026, ONE boltz call on a folder: 360.8 s, peak GPU 4,799 MiB (includes anything else on the GPU), returncode 0, all 6 outputs parsed by tools/frag_contacts.py and the structures deleted (work folder empty). 6 contact tables of 298 rows each in experiments/q/contacts/, QC in experiments/q/q_qc.tsv. Frequencies take only 0, 0.333, 0.667 (and 1.0 for ADP) as expected with 3 samples.
ADP QC (c1, minimum fragment-ADP distance per sample, A): F1 26.86, 27.38, 3.61; F2 26.61, 27.07, 26.97; F3 3.34, 4.34, 28.55. So the fragment sits next to ADP in 3 of 9 samples and far from it in 6 of 9. F1 c1: ADP touches 19 residues (D145, the DFG Asp, has f_adp = 1.0, as expected for the ATP site); fragment touches 12 residues in at least one sample.
This is one protein, one run each: no comparison of conditions, no claim that the fragments avoid the ATP site. Extrapolation to 117 proteins from this one point is NOT made here (time grows with length).
