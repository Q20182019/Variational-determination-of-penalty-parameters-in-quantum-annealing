function [H_C,ground_energy,degeneracy_ground_state] = costH(edges,paraAB,Zv)
[~,n]=size(Zv);
[n_E1,~] = size(edges);
H_C = zeros(2^n,2^n);
A = paraAB(1);
B = paraAB(2);
for v = 1:1:n
    zz = Zv{v};
    H_C = H_C+B/2*(eye(2^n)+zz);
end
for d = 1:1:n_E1
    u = edges(d,1);
    v = edges(d,2);
    zu = Zv{u};
    zv = Zv{v};
    H_C = H_C+A/4*(eye(2^n)-zu-zv+zu*zv);
end
D_H_C = diag(H_C);
ground_energy=min(D_H_C);
ind = find(D_H_C == ground_energy);
[degeneracy_ground_state,~] = size(ind);
end