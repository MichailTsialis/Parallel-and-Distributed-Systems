# STATE (read first)

Done: stages 1-5 sequential (P, attraction, quadtree m=16, BH walk, direct sum, gradient,
driver with timing/CSV/checks/.mat output). Checks pass on k49 and com-Amazon
(results/checks/seq_*.txt). Outputs saved for k49, com-Amazon (results/outputs/*.mat).
coPapersDBLP NOT run yet (CLAUDE.md section 6: only after the prediction is committed).
Next: stage 6, parallel versions (OpenMP, Pthreads, OpenCilk).
Open: push blocked (403, codespace token); see OPEN_QUESTIONS.md.
