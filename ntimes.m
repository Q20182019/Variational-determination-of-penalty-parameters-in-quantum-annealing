function [X_j] = ntimes(n,j,X)
I = eye(2);
if j == 1
    U_2 = sparse(I);
    for k = j+1:1:n-1
        U_2 = kron(sparse(I),U_2);
    end
    X_j = kron(X,U_2);

else
    if j < n
        U_1 =sparse(I);
        for k = 2:1:j-1
            U_1 = kron(sparse(I),U_1);
        end
        U_2 = sparse(I);
        for k = j+1:1:n-1
            U_2 = kron(sparse(I),U_2);
        end
        X_j = kron(X,U_2);
        X_j = kron(U_1,X_j);
    else
        U_1 = sparse(I);
        for k = 2:1:j-1
            U_1 = kron(sparse(I),U_1);
        end
        X_j = kron(U_1,X);
    end
end

end