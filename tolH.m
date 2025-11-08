function [H] = tolH(H_C,n,Xv,t,ta)
H_0 = zeros(2^n,2^n);
for j = 1:1:n
    xj = Xv{j};
    H_0 = -xj+H_0;
end

H = (1-t/ta)*H_0+t/ta*H_C;
end

