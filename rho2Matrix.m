function R = rho2Matrix(ell, beta)
    ell = abs(ell);                    % J_{-l} = +-J_l, so only |ell| matters
    N   = length(beta);                % number of basis states in this block

    R = zeros(N, N);                   % empty matrix to fill, like H = -1*eye(N) last year

    r = besselj(ell-1, beta) ./ besselj(ell+1, beta);   % ratio for each state

    for n = 1:N
        for m = 1:N
            if n == m
                % diagonal
                R(n,n) = (beta(n)^2 + 2*ell^2 - 2) / (3*beta(n)^2);
            else
                % off-diagonal
                R(n,m) = 8*beta(n)*beta(m) / (beta(m)^2 - beta(n)^2)^2 * r(n)*r(m);
            end
        end
    end
end