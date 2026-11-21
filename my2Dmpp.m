
function [u, itCount, xpts, ypts, res, time, err, tau] = my2Dmpp(N, itMax, tol, u, rho, f, g, method, lambdaMin, lambdaMax, u_true)

% This code solves the 2D MPP using Jacobi, first-order Chebyshev, or second-order Chebyshev. 
% Choose the method you want to use.

% Inputs: 
% N: number of interior points in each coordinate direction
% itMax : maximum number of iterations 
% tol: tolerance
% u : initial guess 
% rho: FOR parameter. rho = 4 for 2D and rho = 6 for 3D
% f : forcing function
% g : boundary condition
% method: desired method (Jacobi, cheb1, or cheb2)
% lambdaMin: lowest eigenvalue
% lambdaMax: largest eigenvalue
% u_true: true solution 

% Outputs: 
% u: approximated solution
% itCount: number of iterations the method took to converge
% xpts: grid points in x axis
% ypts: grid points in y axis
% res: vector of relative residual norms for each iteration
% time: computational time for each vector
% err: vector of error norms for each iteration
% tau: vector of first-order Chebyshev parameters for each iteration

% Initialize variables
h = 1/(N+1); % mesh-width
xpts = (0:h:1); % x mesh-points
ypts = (0:h:1); % y mesh-points

rhoinv = 1/rho;

itCount = 0;

% Input the boundary condition
u(1,:) = g(xpts(1),ypts); % 1 is technically when x = 0 in [0,1]
u(N+2,:) = g(xpts(N+2),ypts);
u(:,1) = g(xpts,ypts(1));
u(:,N+2) = g(xpts,ypts(N+2));
uOld = u;

% Initialize f and r
fVec = zeros(N+2,N+2);
r = zeros(N+2,N+2);

for i = 2:N+1
    for j = 2:N+1
        fVec(i,j) = h^2*f(xpts(i),ypts(j));
        r(i,j) = fVec(i,j) - (-u(i,j+1)-u(i,j-1) + 4*u(i,j)-u(i+1,j)-u(i-1,j));
    end
end

bNorm = norm(r(2:N+1,2:N+1),"fro");

if bNorm == 0
    bNorm = 1;
end

% Initialize time, residuals, and errors
res = zeros(itMax+1,1);
time = zeros(itMax,1);
err = zeros(itMax+1,1);

res(1) = norm(r(2:N+1,2:N+1),"fro")/bNorm;

err(1) = norm(u_true(xpts(2:N+1),ypts(2:N+1)') - u(2:N+1,2:N+1),"fro");

% Second-order Chebyshev parameters
d = (lambdaMax + lambdaMin)/2;
c = (lambdaMax - lambdaMin)/2;
betaPrev = 4/(lambdaMin + lambdaMax); % Beta at k = 1

% Check method
if ~strcmpi(method,'jacobi') && ~strcmpi(method,'cheb1') && ~strcmpi(method,'cheb2')
    error('Unknown method. Use jacobi, cheb1, or cheb2')
end

% First-order Chebyshev parameters or weights
if strcmpi(method,'cheb1')
    tau = zeros(N,1);
    for k = 1:N
        tau(k) = 1/(d-c*cos((2*k+1)*pi/(2*N)));
    end
end

% FOR Iteration
converged = false;

for k = 1:itMax
    tic
    idx = mod(k-1,N)+1;

    % Calculate residual r = b - Au
    for i = 2:N+1
        for j = 2:N+1
            Au = -u(i,j+1)-u(i,j-1)+4*u(i,j) -u(i+1,j)-u(i-1,j);
            r(i,j) = fVec(i,j)-Au;
        end
    end

    % Applying selected method
    if strcmpi(method,'jacobi')
        uNew = u;
        for i = 2:N+1
            for j = 2:N+1
                uNew(i,j) = u(i,j)+rhoinv*r(i,j);
            end
        end

    elseif strcmpi(method,'cheb1')
        uNew = u;
        for i = 2:N+1
            for j = 2:N+1
                uNew(i,j) = u(i,j)+tau(idx)*rhoinv*r(i,j);
            end
        end

    elseif strcmpi(method,'cheb2')
        uNew = u;


 % Special first step for second-order Chebyshev acceleration
        if k == 1
            beta = 4/(lambdaMin + lambdaMax);
            for i = 2:N+1
                for j = 2:N+1
                    uNew(i,j) = u(i,j)+(beta/2)*rhoinv*r(i,j);
                end
            end

        else
            % Second-order Chebyshev: three-term recurrence for k > 1 
                % Second-order Chebyshev parameters
            beta = 1/(d-(c^2/4)*betaPrev); 
            alpha = d*beta;

            for i = 2:N+1
                for j = 2:N+1
                    uNew(i,j) = alpha*u(i,j)+(1-alpha)*uOld(i,j) +beta*rhoinv*r(i,j);
                end
            end
        end
    end

    % Calculate new residual
    rNew = zeros(N+2,N+2);

    for i = 2:N+1
        for j = 2:N+1
            Au = -uNew(i,j+1)-uNew(i,j-1)+4*uNew(i,j) -uNew(i+1,j)-uNew(i-1,j);
            rNew(i,j) = fVec(i,j)-Au;
        end
    end

    % Store residuals, errors, and computational times 

    relRes = norm(rNew(2:N+1,2:N+1),"fro")/bNorm;

    relUpdate = norm(uNew(2:N+1,2:N+1)-u(2:N+1,2:N+1),"fro") /max(norm(u(2:N+1,2:N+1),"fro"),eps);

    res(k+1) = relRes;

    err(k+1) = norm(u_true(xpts(2:N+1),ypts(2:N+1)') -uNew(2:N+1,2:N+1),"fro");

    time(k) = toc;
    itCount = k;

    % Update iterates
    uOld = u;
    u = uNew;

    if strcmpi(method,'cheb2')
        betaPrev = beta; % update Beta parameter for second-order Chebyshev 
    end

    % Check convergence
    if relRes < tol && relUpdate < tol
        converged = true;
        break
    end
end

% Trim storage vectors
res = res(1:itCount+1);
err = err(1:itCount+1);
time = time(1:itCount);

if converged
    fprintf('%s converged in %d iterations\n',method,itCount);
else
    fprintf('%s did not converge in %d iterations\n',method,itCount);
end

end
