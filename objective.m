function [fidelity,residual_energy] = objective(psi_0,edges,ParaEvolve,fixedAB,optAB,Xv,Zv)

[~,n] = size(Zv);
[~,p] = size(ParaEvolve);
p = p/2;

psit = QAA_evolve(psi_0,edges,ParaEvolve,optAB,Xv,Zv);

psi_f = psit(:,p+1);

[HC_fix,ground_energy,~]=costH(edges,fixedAB,Zv);

energy = real(psi_f'*HC_fix*psi_f);

residual_energy=energy-ground_energy;

D_HC_fix = diag(HC_fix);
ind = find(D_HC_fix == min(D_HC_fix));
[ind_num,~] = size(ind);
psi_ans = zeros(2^n,1);
fidelity = 0;
for ni = 1:1:ind_num
    psi_ans(ind(ni)) = 1;
    fidelity = fidelity+abs(psi_ans'*psi_f)^2;
    psi_ans(ind(ni)) = 0;
end


end

