function [Xv,Zv] = tensor(n)
%
X = sparse([0,1;1,0]);
Z = sparse([1,0;0,-1]);
% 算Xv,Zv
Xv = cell(1,n);
Zv = cell(1,n);
for v = 1:1:n
    xx = ntimes(n,v,X);
    zz = ntimes(n,v,Z);
    Xv{v} = xx;
    Zv{v} = zz;
end

end