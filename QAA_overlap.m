function [F] = QAA_overlap(H, psi_f, k, kd)

[V, D] = eig(full(H)); 
eigenvalues = diag(D);

[~, sort_indices] = sort(eigenvalues);
sorted_eigenvectors = V(:, sort_indices);
F = zeros(k + kd, 1);
for level_index = 1:k+kd
    eigen_state = sorted_eigenvectors(:, level_index);
    F(level_index,1) = abs(eigen_state' * psi_f)^2;
end

end