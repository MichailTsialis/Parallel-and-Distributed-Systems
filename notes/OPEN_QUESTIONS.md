# Open questions for the user

1. The repository has no git remote (it is a local copy of the AUTh-CSAL template).
   Commits are local only. To push: create your repo ("Use this template" or an empty repo)
   and give the URL; then `git remote add origin <url> && git push -u origin main`.
2. This codespace has 1 physical core (2 hyperthreads). Final scaling measurements need a
   bigger machine (Codespaces "Change machine type" to 8 or 16 cores), then run
   `scripts/run_all.sh`.
3. Crossover experiment (direct vs Barnes-Hut): the README does not say how to vary n.
   Chosen: random subsets (fixed seed) of the k49 Y0 points, n' from 500 to 38,547.
   Confirm or change.
