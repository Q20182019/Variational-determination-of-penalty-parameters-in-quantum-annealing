function [gradient,E0,F] = finite_diff_grad(psi_0,edges,ParaEvolve,fixedAB,optAB,Xv,Zv)
epsilon=1e-2;
[~,L]=size(fixedAB);
gradient=zeros(1,L);
F=zeros(1,L+1);
[F(1),E0]=objective(psi_0,edges,ParaEvolve,fixedAB,optAB,Xv,Zv);
for i=1:L
    optAB(i)=optAB(i)+epsilon;
    [F(i+1),E1]=objective(psi_0,edges,ParaEvolve,fixedAB,optAB,Xv,Zv);
    optAB(i)=optAB(i)-epsilon; 
    gradient(i)=(E1-E0)/epsilon;
end
end

