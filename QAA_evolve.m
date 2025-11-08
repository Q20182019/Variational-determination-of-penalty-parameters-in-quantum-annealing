function [psi_f] = QAA_evolve(psi_0,edges,ParaEvolve,ParaAB,Xv,Zv)

[~,n] = size(Zv);
[~,p] = size(ParaEvolve);
p = p/2;

[HC,~,~] = costH(edges,ParaAB,Zv);

D_HC = diag(HC);

evolution_HC_opt = zeros(2^n,1);


psi_f = zeros(2^n,p+1);

psi_f(:,1)=psi_0;

for k = 1:1:p
    beta_k = ParaEvolve(k);
    gamma_k = ParaEvolve(p+k);

    % H_C
    for q = 1:1:2^n
        evolution_HC_opt(q) = exp(-1i*gamma_k*D_HC(q)); 
    end
    psi_f(:,k+1) = evolution_HC_opt.*psi_f(:,k);
    % H_0
    for j = 1:1:n
        xj = Xv{j};
        psi_f(:,k+1) = cos(beta_k)*psi_f(:,k+1)+1i*sin(beta_k)*(xj*psi_f(:,k+1));
    end
end

end

