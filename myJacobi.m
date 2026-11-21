function [x, itCount, resJ, timeJ, errorJ] = myJacobi(A, b, x0, itMax, tol, x_true)

% 
% function [x, itCount, resJ, timeJ, errorJ] = myJacobi(A, b, x0, itMax, tol) 
% 
% This code performs the Jacobi method on a linear system Ax = b. 
%
% Inputs: 
% A  is an n x n matrix.
% b is an n x 1 vector. 
% x0 is the initial guess.
% itMax is the maximum number of iterations we choose, after which we 
% consider the method to not have converged.
% tol is our tolerance.
%
% Outputs:
% x is the n x 1 approximated solution vector. 
% itCount is the number of iterations it took for the method to converge.
% resJ is a vector of the residuals b - Ax for each step k. 
% timeJ is a vector of the times it took for each iteration to be calculated.
% errorJ is the vector of error norms

% Initialize variables
n = length ( b ) ;
xOld = x0 ;
itCount = 0;
bnorm = norm ( b ) ;
x = zeros (n ,1) ;
resJ = zeros (itMax+1 ,1) ;
timeJ = zeros (itMax ,1) ;
errorJ = zeros (itMax+1 ,1) ;

% Initial residual and error (iteration k = 0)
resJ(1) = norm(b - A*x0)/bnorm;
errorJ(1) = norm(x_true - x0);

converged = false; 

% Iterate
for k = 1: itMax
    
    tic
    % Calculate x(i) according to Jacobi iteration formula
    for i = 1: n
        % Calculate Sum(A(i,j) xOld (j)) for j~=i
        Sum = 0;
        for j = 1: n
            if j ~= i
                Sum = Sum + A (i , j ) * xOld ( j ) ;
            end
        end
        % Update x(i)
        x ( i ) = ( b ( i ) - Sum ) / A (i , i ) ;
    end
    timeJ(k) = toc;

    itCount = k; % update iteration count

    % Calculate residual norm
    relUpdate = norm(x - xOld)/max(norm(xOld),eps);
    relRes = norm (b - A * x ) / bnorm ;
    resJ(k+1) = relRes;

    % Calculate error norm
    errorJ(k+1) = norm(x_true - x);

    % Check for convergence
    if relRes < tol && relUpdate < tol
        converged = true;
        break
    end
    % No convergence yet , continue iterating
    xOld = x ; % update for next iteration
end

% Trim vectors to actual number of iterations
resJ = resJ(1:itCount+1);
errorJ = errorJ(1:itCount+1);
timeJ = timeJ(1:itCount);

if converged
    fprintf('Jacobi converged in %d iterations\n',itCount);
else
    fprintf('Jacobi did not converge in %d iterations\n',itCount);
end

end