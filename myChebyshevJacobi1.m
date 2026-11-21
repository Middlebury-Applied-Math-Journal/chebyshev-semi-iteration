function [x, itCount, resC1, timeC1, errorC1] = myChebyshevJacobi1(A, b, x0, itMax, tol, lambdaMin, lambdaMax, x_true)

% 
% [x, itCount, resC1, timeC1, errorC1] = myChebyshevJacobi1(A, b, x0, itMax, tol, lambdaMin, lambdaMax, x_true) 
% 
% This code performs the Jacobi method on a linear system Ax = b, after being accelerated using the 
% 1st-order Chebyshev method. 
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
% resC1 is a vector of the residuals b - Ax for each step k. 
% timeC1 is a vector of the times it took for each iteration to be calculated.
% errorC1 is the vector of error norms


% Initialize variables
n = length(b);
xOld = x0;
x = zeros(n,1);
itCount = 0;

bnorm = norm(b);
if bnorm == 0
    bnorm = 1;
end

resC1 = zeros(itMax+1,1);
timeC1 = zeros(itMax,1);
errorC1 = zeros(itMax+1,1);

% Initial residual and error (iteration k = 0)
resC1(1) = norm(b - A*x0)/bnorm;
errorC1(1) = norm(x_true - x0);

% For Chebyshev parameters
d = (lambdaMax + lambdaMin)/2;
c = (lambdaMax - lambdaMin)/2;

converged = false; % different method of checking convergence because this is not really working


% Check spectral radius 

if lambdaMax > 1
    fprintf('The spectral radius is %f\n',lambdaMax); 
end 

tau = zeros(N,1);
for k = 1:N
    tau(k) = 1/(d-c*cos((2*k+1)*pi/(2*N)));
end

% Iterate
for k = 1:itMax
    

    tic

   idx = mod(k-1,N)+1;
    % Calculate ordinary Jacobi update entry by entry
    for i = 1:n
        sum = 0;

        for j = 1:n
            if j ~= i
                sum = sum + A(i,j)*xOld(j);
            end
        end

        x(i) = (b(i) - sum)/A(i,i);
    end

    % Apply Chebyshev weight to the Jacobi correction
    x = xOld + tau(idx)*(x - xOld);

    timeC1(k) = toc;
    itCount = k; % update iteration count

    % Calculate residual and update norms
    relUpdate = norm(x - xOld)/max(norm(xOld),eps);
    relRes = norm(b - A*x)/bnorm;

    resC1(k+1) = relRes;
    errorC1(k+1) = norm(x_true - x);

    % Check for convergence
    if relRes < tol && relUpdate < tol
        converged = true;
        break
    end
    % No convergence yet , continue iterating
    xOld = x ; % update for next iteration
end

% Trim vectors to actual number of iterations
resC1 = resC1(1:itCount+1);
errorC1 = errorC1(1:itCount+1);
timeC1 = timeC1(1:itCount);

if converged
    fprintf('1st-order Chebyshev Jacobi converged in %d iterations\n',itCount);
else
    fprintf('1st-order Chebyshev Jacobi did not converge in %d iterations\n',itCount);
end

end 