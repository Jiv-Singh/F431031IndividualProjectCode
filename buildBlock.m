
function h = buildBlock(ell, gamma, beta)
    N  = length(beta);
    R2 = rho2Matrix(ell, beta);              % matrix of r^2/a^2

    h = zeros(N, N);                         % empty block to fill
    for n = 1:N
        h(n,n) = beta(n)^2 + 2*gamma*ell;    % diagonal part of (III.9)
    end
    h = h + gamma^2 * R2;                    % add the r^2 term
end