function [x, itCount, resC2, timeC2, errorC2] = myChebyshevJacobi2(A, b, x0, itMax, tol, lambdaMin, lambdaMax, x_true)

% 
% [x, itCount, resC2, timeC2, errorC2] = myChebyshevJacobi2(A, b, x0, itMax, tol, lambdaMin, lambdaMax, x_true)

% This code performs the Jacobi method on a linear system Ax = b, after being accelerated using the 
% 2nd-order Chebyshev method. 
%
% Inputs: 
% A  is an n x n matrix.
% b is an n x 1 vector. 
% x0 is the initial guess.
% itMax is the maximum number of iterations we choose, after which we consider the method to not have converged.
% tol is our tolerance.
% x_true is the true solution to Ax = b. 
% lambdaMin and lambdaMax are the eigenvalue bounds.
%
% Outputs:
% x is the n x 1 approximated solution vector. 
% itCount is the number of iterations it took for the method to converge.
% resC2 is a vector of the residuals b - Ax for each step k. 
% timeC2 is a vector of the times it took for each iteration to be calculated.
% errorC2 is the vector of error norms


% Initialize variables
n = length(b);
itCount = 0;
xPrev = x0;
xCurrent = x0;
x = x0;

% Jacobi preconditioned system
D = diag(diag(A));
Atilde = D \ A;
btilde = D \ b;

bnorm = norm(b);
if bnorm == 0
    bnorm = 1;
end

resC2 = zeros(itMax+1,1);
timeC2 = zeros(itMax,1);
errorC2 = zeros(itMax+1,1);

% Initial residual and error (iteration k = 0)
resC2(1) = norm(b - A*x0)/bnorm;
errorC2(1) = norm(x_true - x0);

% Chebyshev parameters
d = (lambdaMax + lambdaMin)/2;
c = (lambdaMax - lambdaMin)/2;

% Compute the Chebyshev coefficients
alpha = zeros(itMax,1);
beta = zeros(itMax,1);

% Coefficients at k = 1
beta(1) = 4/(lambdaMin + lambdaMax);
alpha(1) = d*beta(1);

converged = false;

% Special first iteration
tic

r_first = btilde - Atilde*xPrev ;
xCurrent = xPrev + (beta(1)/2)*r_first;

timeC2(1) = toc;
itCount = 1;

relUpdate = norm(xCurrent - xPrev)/max(norm(xPrev),eps);
relRes = norm(b - A*xCurrent)/bnorm;

resC2(2) = relRes;
errorC2(2) = norm(x_true - xCurrent);

if relRes < tol && relUpdate < tol
    converged = true;
end

x = xCurrent;

% Iterate the rest
for k = 2:itMax

    if converged
        break
    end

    tic

    % Calculate second-order Chebyshev parameters
    beta(k) = 1/(d - (c^2/4)*beta(k-1));
    alpha(k) = d*beta(k);

    % Calculate preconditioned residual
    rtilde = btilde - Atilde*xCurrent ;

    % Apply second-order Chebyshev recurrence
    x = alpha(k)*xCurrent + (1-alpha(k))*xPrev + beta(k)*rtilde;

    timeC2(k) = toc;
    itCount = k;

    % Calculate residual and update norms
    relUpdate = norm(x - xCurrent)/max(norm(xCurrent),eps);
    relRes = norm(b - A*x)/bnorm;

    resC2(k+1) = relRes;
    errorC2(k+1) = norm(x_true - x);

    % Check for convergence
    if relRes < tol && relUpdate < tol
        converged = true;
        break
    end

    % Update previous iterates
    xPrev = xCurrent;
    xCurrent = x;
end


% Trim vectors to actual number of iterations
resC2 = resC2(1:itCount+1);
errorC2 = errorC2(1:itCount+1);
timeC2 = timeC2(1:itCount);

if converged
    fprintf('2nd-order Chebyshev Jacobi converged in %d iterations\n',itCount);
else
    fprintf('2nd-order Chebyshev Jacobi did not converge in %d iterations\n',itCount);
end

end
