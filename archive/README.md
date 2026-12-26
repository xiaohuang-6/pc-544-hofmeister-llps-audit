# PC-544. Predicting Hofmeister effects in aqueous protein solutions

Generic scalar lattice free energy. Compare saturating linear and quadratic corrections to solvent quality with a local salt binding term. The lower convex envelope supplies the widest tie line versus reduced salt activity for each sampled coefficient pair. Width of one grid cell indicates no resolved gap. The fourth output column is unused here. Tests ranking reversal in an effective model with no protein-specific input.

Dimensions and model parameters are recorded with the independent replicas. The small-grid execution check is available in continuation/glass/544.json. Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve -L$CRAY_LIBSCI_PREFIX_DIR/lib -Wl,-rpath,$CRAY_LIBSCI_PREFIX_DIR/lib -lsci_gnu.

See run.sbatch for all parameters. Each task writes results_<index>.json with separate Slurm logs. Check convergence and run length before using any estimates. These are exploratory calculations.
