function [u, itCount, xpts, ypts, zpts, res, time, err, tau] = my3Dmpp(N, itMax, tol, u, rho, f, g, method, lambdaMin, lambdaMax, u_true)

% This code solves the 3D MPP using Jacobi, first-order Chebyshev, or second-order Chebyshev. 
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
% zpts: grid points in z axis
% res: vector of relative residual norms for each iteration
% time: computational time for each vector
% err: vector of error norms for each iteration
% tau: vector of first-order Chebyshev parameters for each iteration

% Initialize variables
h = 1/(N+1); % mesh-width
xpts = (0:h:1); % x mesh-points
ypts = (0:h:1); % y mesh-points
zpts = (0:h:1); % add z mesh-points

% rho = 2 for 1D MPP, rho = 4 for 2D, and rho = 6 for 3D
rhoinv = 1/rho;

itCount = 0;

% Input the boundary data
u(1,:,:) = g(xpts(1),ypts,zpts); % 1 is technically when x = 0 in [0,1]
u(N+2,:,:) = g(xpts(N+2),ypts,zpts);
u(:,1,:) = g(xpts,ypts(1),zpts);
u(:,N+2,:) = g(xpts,ypts(N+2), zpts);
u(:,:,1) = g(xpts,ypts,zpts(1)); 
u(:,:,N+2) = g(xpts,ypts,zpts(N+2));

uOld = u;

% Initialize f and r
fVec = zeros(N+2,N+2, N+2);
r = zeros(N+2,N+2,N+2);

for i = 2:N+1
    for j = 2:N+1
        for l = 2:N+1
        fVec(i,j,l) = h^2*f(xpts(i),ypts(j),zpts(l));
        r(i,j,l) = fVec(i,j,l) - (-u(i,j+1,l)-u(i,j-1,l) + 6*u(i,j,l)-u(i+1,j,l)-u(i-1,j,l) - u(i,j,l+1) - u(i,j,l-1));
        end 
    end
end

r_int = r(2:N+1,2:N+1,2:N+1);
bNorm = norm(r_int(:));

if bNorm == 0
    bNorm = 1;
end

% Initialize time, residuals, and errors
res = zeros(itMax+1,1);
time = zeros(itMax,1);
err = zeros(itMax+1,1);

res(1) = norm(r_int(:))/bNorm; % residual at k = 0


% Evaluate exact solution on the interior grid
[X,Y,Z] = ndgrid(xpts(2:N+1),ypts(2:N+1),zpts(2:N+1));
u_true_vals = u_true(X,Y,Z);
u_int = u(2:N+1,2:N+1,2:N+1); % only need interior points
err(1) = norm(u_true_vals(:)-u_int(:)); % error at k = 0

% Chebyshev parameters
d = (lambdaMax + lambdaMin)/2;
c = (lambdaMax - lambdaMin)/2;
betaPrev = 4/(lambdaMin + lambdaMax);

% Check method
if ~strcmpi(method,'jacobi') && ~strcmpi(method,'cheb1') && ~strcmpi(method,'cheb2')
    error('Unknown method. Use jacobi, cheb1, or cheb2')
end

% First-order Chebyshev weights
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
            for l = 2:N+1
            Au = -u(i,j+1,l)-u(i,j-1,l)+6*u(i,j,l) -u(i+1,j,l)-u(i-1,j,l) - u(i,j,l+1) - u(i,j,l-1);
            r(i,j,l) = fVec(i,j,l)-Au;
            end 
        end
    end

    % Applying selected method
    if strcmpi(method,'jacobi')
        uNew = u;
        for i = 2:N+1
            for j = 2:N+1
                for l = 2:N+1
                uNew(i,j,l) = u(i,j,l)+rhoinv*r(i,j,l);
                end 
            end
        end

    elseif strcmpi(method,'cheb1')
        uNew = u;
        for i = 2:N+1
            for j = 2:N+1
                for l = 2:N+1
                uNew(i,j,l) = u(i,j,l)+tau(idx)*rhoinv*r(i,j,l);
                end 
            end
        end

    elseif strcmpi(method,'cheb2')
        uNew = u;


        % Special first step 
        if k == 1
            beta = 4/(lambdaMin + lambdaMax);
            for i = 2:N+1
                for j = 2:N+1
                    for l = 2:N+1
                    uNew(i,j,l) = u(i,j,l)+(beta/2)*rhoinv*r(i,j,l);
                    end
                end
            end

        else
            % Second-order Chebyshev: three-term recurrence for k > 1 
                % Second-order Chebyshev parameters
            beta = 1/(d-(c^2/4)*betaPrev);
            alpha = d*beta;

            for i = 2:N+1
                for j = 2:N+1
                    for l = 2:N+1
                    uNew(i,j,l) = alpha*u(i,j,l)+(1-alpha)*uOld(i,j,l) +beta*rhoinv*r(i,j,l);
                    end
                end
            end
        end
    end

    % Calculate new residual
    rNew = zeros(N+2,N+2,N+2);

    for i = 2:N+1
        for j = 2:N+1
            for l = 2:N+1
            Au = -uNew(i,j+1,l)-uNew(i,j-1,l)+6*uNew(i,j,l) -uNew(i+1,j,l)-uNew(i-1,j,l)- uNew(i,j,l+1) - uNew(i,j,l-1);
            rNew(i,j,l) = fVec(i,j,l)-Au;
            end
        end
    end

    % Calculate relative residual and update
    rNew_int = rNew(2:N+1,2:N+1,2:N+1);
    uNew_int = uNew(2:N+1,2:N+1,2:N+1);

    relRes = norm(rNew_int(:))/bNorm;

    uCurrent_int = u(2:N+1,2:N+1,2:N+1);

    relUpdate = norm(uNew_int(:)-uCurrent_int(:)) /max(norm(uCurrent_int(:)),eps);

    res(k+1) = relRes;

    % Calculate error
    err(k+1) = norm(u_true_vals(:)-uNew_int(:));

    time(k) = toc;
    itCount = k;

    % Update iterates
    uOld = u;
    u = uNew;

    if strcmpi(method,'cheb2')
        betaPrev = beta;
    end

    % Check convergence
    if relRes < tol && relUpdate < tol
        converged = true;
        break
    end
end

% Trim vectors
res = res(1:itCount+1);
err = err(1:itCount+1);
time = time(1:itCount);

if converged
    fprintf('%s converged in %d iterations\n',method,itCount);
else
    fprintf('%s did not converge in %d iterations\n',method,itCount);
end

end
