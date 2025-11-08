function [E,F,optAB,iteration] = optimization(initialAB,eta,psi_0,edges,ParaEvolve,fixedAB,Xv,Zv)
max_iters = 10;
threshold = 1e-3;
[~,LAB] = size(fixedAB);

optAB = zeros(max_iters,LAB);
optAB(1,:) = initialAB;

E = zeros(1,max_iters);
F = zeros(max_iters,LAB+1);

beta1 = 0.9;  
beta2 = 0.999;  
epsilon = 1e-8;  
m_para = zeros(1,LAB);
v_para = zeros(1,LAB);
for i = 1:max_iters-1
    [grad,E(i),F(i,:)] = finite_diff_grad(psi_0,edges,ParaEvolve,fixedAB,optAB(i,:),Xv,Zv);
    m_para = beta1 * m_para + (1 - beta1) * grad;
    v_para = beta2 * v_para + (1 - beta2) * grad.^ 2;
    m_hat = m_para./ (1 - beta1 ^ (i));
    v_hat = v_para./ (1 - beta2 ^ (i));
    iteration = i;
    if i>1 && abs(E(i)-E(i-1))<threshold
        E = E(1:i);
        F = F(1:i,:);
        optAB = optAB(1:i,:);
        break
    end
    optAB(i+1,:) = optAB(i,:)- eta * m_hat ./ (sqrt(v_hat) + epsilon);
end
end

