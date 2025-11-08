This document describes the dataset accompanying the manuscript titled "Variational determination of penalty parameters in quantum annealing". The data is made publicly available to ensure the reproducibility and transparency of our findings.

The file "n_x_y" represents the data obtained when the number of qubits n = x, using method y from our work. Here, y = M1 corresponds to Method 1 (the frozen method), y = M2 corresponds to Method 2 (the time-transfer method), and y = M3 corresponds to Method 3 (the full-transfer method). For example, the file "n_8_M1" represents the data obtained when the number of qubits n = 8, using Method 1. 
Result_energy_fix (Result_energy_opt) represents the residual energy obtained based on fixed (optimized) penalty parameters.
Result_fidelity_fix (Result_fidelity_opt) represents the fidelity obtained based on fixed (optimized) penalty parameters.
Result_p_opt (Result_p_fix) represents the failure probability during the training phase based on optimized penalty parameters or run the QA with fixed parameters on the matched settings.
Result_p_fix_tol (Result_p_opt_tol) represents the total failure probability, which combines the training phase (or the matched settings for standard QA) and the final evolution stage, based on fixed (optimized) penalty parameters.
Result_ta represents the annealing time.


The file "n_10_2_energy_level_gap_M1" ("n_10_2_energy_level_gap_M3") represents the data obtained when the number of qubits n=10, based on Graph 2, using Method 1 (Method 3) from our work.
pfix (popt) represents the energy gap between the instantaneous ground state and the lowest bad state based on fixed (optimized) penalty parameters.
Result_Efix represents the energy spectrum of H(A,B,t).
Result_t represents the annealing time.





