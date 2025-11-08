function [ParaEvolve] = betagamma(p,delta_t)
ParaEvolve = zeros(1,2*p);
for  k = 1:1:p
    ParaEvolve(1,k) = delta_t*(p-k)/p;
    ParaEvolve(1,p+k) = delta_t*(k)/p;
end
end